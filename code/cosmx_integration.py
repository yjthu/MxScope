#!/usr/bin/env python3
"""多样本整合：逐样本读取与 QC → 合并 → 批次校正 → 联合聚类。

设计要点：
  - 每个样本独立做细胞级 QC，阈值一致，避免某样本主导合并后的分布
  - 合并后按样本做 HVG 选择，再做 Harmony 校正（不可用时退回 PCA / ComBat）
  - 用 batch ASW（样本标签轮廓系数）量化整合前后批次混合程度，越低越好
  - 输出联合 UMAP、样本构成表、簇×样本矩阵与 summary，供平台与报告直接读取

坐标与文件锁：共享存储上 HDF5 文件锁不可用，读写 h5ad 前关闭锁。
"""
from __future__ import annotations

import os

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

import argparse
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

# 预先导入 umap（连同 numba/llvmlite 初始化）：避免流程运行到聚类后段才首次
# 懒加载导致的部分环境卡顿/退出异常；缺失时 _umap_fit 仍会延迟导入并报错，
# 由外层 try 回退到 PCA 投影。
try:
    import umap.umap_ as _umap_umap_  # noqa: F401 - 预导入子模块，提前完成 numba/LLVM 首次编译
    import umap as _UMAP_PREIMPORTED
except Exception:  # noqa: BLE001
    _UMAP_PREIMPORTED = None

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
_setup()


import anndata as ad
import scanpy as sc
from scipy import sparse

# 兼容层：scipy>=1.17 移除 sparse array 的 getnnz，scanpy 1.11 仍在调用
from scipy.sparse import csr_array, csc_array

for _cls in (csr_array, csc_array):
    if not hasattr(_cls, "getnnz"):
        def _getnnz(self, axis=None):
            return self.nnz if axis is None else self._getnnz(axis=axis)
        _cls.getnnz = _getnnz


def _json_sidecar(h5ad_path: Path) -> dict:
    """Read the QC stats stored next to a cached sample h5ad."""
    p = h5ad_path.parent / (h5ad_path.stem + ".json")
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}


# kNN graph construction for Leiden / UMAP.
# Up to this many cells, exact brute-force kNN (sklearn / OpenMP+BLAS) is
# used: measured 0.5-1.0 s at 12k-40k on 30-D PCA, as fast as approximate
# pynndescent there, with no neighbour-recall loss and no numba cold start.
# Larger datasets keep scanpy's default approximate pynndescent path.
EXACT_KNN_MAX_CELLS = 50000
# UMAP layout settings for overview plots.  Spectral initialisation is kept
# (random initialisation degraded 2-D cluster separation in tests); half the
# epochs and fewer negative samples cut layout time ~2-4x with near-identical
# 2-D structure.  UMAP is used for visualisation only; clustering uses the
# kNN graph on PCA/harmony space.
UMAP_MAXITER = 100
UMAP_NEG_RATE = 2


def _knn_representation(adata, use_rep: str | None = None,
                        n_pcs: int | None = None) -> np.ndarray:
    if use_rep is not None and use_rep in adata.obsm:
        X = adata.obsm[use_rep]
    elif "X_pca" in adata.obsm:
        X = adata.obsm["X_pca"]
    else:
        X = adata.X
    X = np.asarray(X)
    if n_pcs is not None:
        X = X[:, :min(int(n_pcs), X.shape[1])]
    return np.ascontiguousarray(X, dtype=np.float32)


def _build_knn_graph(adata, n_neighbors: int, n_pcs: int | None = None,
                     use_rep: str | None = None, random_state: int = 0) -> None:
    """Build the kNN graph (obsp connectivities/distances and uns['neighbors']).

    At <= EXACT_KNN_MAX_CELLS cells use exact brute-force kNN (sklearn,
    multi-threaded BLAS) and the same UMAP fuzzy-simplicial-set connectivity
    that scanpy uses; larger datasets keep scanpy's default approximate
    pynndescent path.
    """
    import scipy.sparse as sparse
    from sklearn.neighbors import NearestNeighbors

    n = int(adata.n_obs)
    k = int(min(max(2, int(n_neighbors)), max(1, n)))
    if n > EXACT_KNN_MAX_CELLS:
        kw = dict(n_neighbors=k, random_state=random_state)
        if use_rep is not None:
            kw["use_rep"] = use_rep
        if n_pcs is not None:
            kw["n_pcs"] = int(n_pcs)
        sc.pp.neighbors(adata, **kw)
        return

    X = _knn_representation(adata, use_rep=use_rep, n_pcs=n_pcs)
    kq = min(k + 1, n)
    nn = NearestNeighbors(n_neighbors=kq, algorithm="brute",
                          metric="euclidean", n_jobs=-1).fit(X)
    d_raw, i_raw = nn.kneighbors(X)
    ind = np.empty((n, k), dtype=np.int64)
    dist = np.empty((n, k), dtype=np.float32)
    ind[:, 0] = np.arange(n, dtype=np.int64)
    dist[:, 0] = 0.0
    for i in range(n):
        mask = i_raw[i] != i
        sel = i_raw[i][mask][:k - 1]
        dsel = d_raw[i][mask][:k - 1]
        m = sel.size
        if m:
            ind[i, 1:1 + m] = sel
            dist[i, 1:1 + m] = dsel.astype(np.float32, copy=False)
        if m < k - 1:
            ind[i, 1 + m:] = i
            dist[i, 1 + m:] = dist[i, 1 + m - 1] if m else 0.0

    from umap.umap_ import fuzzy_simplicial_set
    conn, _sigmas, _rhos = fuzzy_simplicial_set(
        sparse.coo_matrix((n, 1)), k, None, None,
        knn_indices=ind, knn_dists=dist,
        set_op_mix_ratio=1.0, local_connectivity=1.0)
    conn = sparse.csr_matrix(conn)
    if k > 1:
        r = np.repeat(np.arange(n, dtype=np.int64), k - 1)
        c = ind[:, 1:].ravel()
        v = dist[:, 1:].ravel()
        dmat = sparse.csr_matrix((v, (r, c)), shape=(n, n))
    else:
        dmat = sparse.csr_matrix((n, n), dtype=np.float32)
    adata.obsp["connectivities"] = conn
    adata.obsp["distances"] = dmat
    adata.uns["neighbors"] = {
        "connectivities_key": "connectivities",
        "distances_key": "distances",
        "params": {"n_neighbors": k, "method": "umap",
                   "random_state": int(random_state), "metric": "euclidean"},
    }


def _qc_one(adata: "ad.AnnData", min_counts: int, min_genes: int,
            max_pct_ctrl: float, max_cells: int, seed: int) -> tuple["ad.AnnData", dict]:
    """Cell-level QC for one sample; returns the kept cells and a stats dict."""
    X = adata.X
    total = np.asarray(X.sum(axis=1)).ravel()
    detected = np.asarray((X > 0).sum(axis=1)).ravel()
    n_ctrl = np.asarray(adata.obs.get("n_ctrl", np.zeros(adata.n_obs))).ravel()
    pct_ctrl = 100.0 * n_ctrl / np.maximum(total, 1)

    adata.obs["total_counts"] = total
    adata.obs["n_genes_by_counts"] = detected
    adata.obs["pct_ctrl"] = pct_ctrl

    keep = (total >= min_counts) & (detected >= min_genes) & (pct_ctrl <= max_pct_ctrl)
    stats = {
        "n_cells_raw": int(adata.n_obs),
        "n_cells_kept": int(keep.sum()),
        "median_counts": float(np.median(total)),
        "median_genes": float(np.median(detected)),
        "median_pct_ctrl": float(np.median(pct_ctrl)),
        "p95_pct_ctrl": float(np.percentile(pct_ctrl, 95)),
        "median_genes_raw": float(np.median(detected)),
    }
    adata = adata[keep].copy()
    if max_cells and adata.n_obs > max_cells:
        rng = np.random.default_rng(seed)
        idx = np.sort(rng.choice(adata.n_obs, max_cells, replace=False))
        adata = adata[idx].copy()
        stats["n_cells_used"] = int(adata.n_obs)
        stats["subsampled"] = True
    else:
        stats["n_cells_used"] = int(adata.n_obs)
        stats["subsampled"] = False
    return adata, stats


def _patch_umap_numba() -> None:
    """Force C-contiguous arrays into umap's numba kernels.

    umap 0.6 + numpy 2.x hands non-contiguous kNN arrays to njit functions,
    which raises TypingError. p1 uses the same workaround; without it both
    sc.pp.neighbors and sc.tl.umap can fail on larger cell counts.
    """
    import umap.umap_ as _uu

    _orig = _uu.compute_membership_strengths

    def _cms(rows, cols, vals, dists, *a, **k):
        return _orig(np.ascontiguousarray(rows),
                     np.ascontiguousarray(cols),
                     np.ascontiguousarray(vals, dtype=np.float32),
                     np.ascontiguousarray(dists, dtype=np.float32), *a, **k)

    _uu.compute_membership_strengths = _cms


def _umap_fit(adata: "ad.AnnData", emb: np.ndarray, seed: int) -> None:
    """Fit UMAP with a precomputed exact kNN graph.

    Exact kNN is computed with sklearn brute force (chunked multi-threaded
    BLAS) and passed as ``precomputed_knn``, so umap does not run pynndescent
    graph construction here (also avoiding the non-contiguous-array numba
    issue on umap 0.6 + numpy 2.x).
    """
    _umap = _UMAP_PREIMPORTED
    if _umap is None:
        import umap as _umap
    from sklearn.neighbors import NearestNeighbors

    nn = NearestNeighbors(n_neighbors=15, algorithm="brute", n_jobs=-1).fit(emb)
    dist, idx = nn.kneighbors(emb)
    knn = (np.ascontiguousarray(idx, dtype=np.int64),
           np.ascontiguousarray(dist, dtype=np.float32), None)
    adata.obsm["X_umap"] = _umap.UMAP(
        n_neighbors=15, min_dist=0.3, random_state=seed,
        n_epochs=UMAP_MAXITER, negative_sample_rate=UMAP_NEG_RATE,
        metric="euclidean", precomputed_knn=knn).fit_transform(emb)


def _batch_asw(embedding: np.ndarray, labels: np.ndarray, seed: int = 0) -> float:
    """Silhouette width of sample labels in an embedding (lower = better mixing)."""
    from sklearn.metrics import silhouette_score

    n = embedding.shape[0]
    if len(np.unique(labels)) < 2 or n < 50:
        return float("nan")
    if n > 5000:
        rng = np.random.default_rng(seed)
        idx = rng.choice(n, 5000, replace=False)
        embedding, labels = embedding[idx], labels[idx]
    try:
        return float(silhouette_score(embedding, labels))
    except Exception:
        return float("nan")


def _mixing_entropy(clusters: np.ndarray, samples: np.ndarray) -> float:
    """Mean normalized Shannon entropy of sample distribution within clusters."""
    df = pd.DataFrame({"cluster": clusters, "sample": samples})
    ents = []
    k = df["sample"].nunique()
    if k < 2:
        return float("nan")
    for _, g in df.groupby("cluster"):
        p = g["sample"].value_counts(normalize=True).to_numpy()
        h = -(p * np.log(p)).sum()
        ents.append(h / np.log(k))
    return float(np.mean(ents)) if ents else float("nan")


def _versions() -> dict[str, str]:
    """Versions of the packages that actually produced this module's output."""
    from importlib import metadata
    out = {}
    for pkg in ("scanpy", "anndata", "numpy", "scipy", "pandas",
                "scikit-learn", "umap-learn", "leidenalg", "harmonypy"):
        try:
            out[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            continue
    return out


def _write_bridges(out: Path, per_sample: dict[str, dict],
                   raw_obs: dict[str, dict], present: list[str],
                   args) -> None:
    """补齐报告质控章需要的那几份产物。

    整合模式下 cluster 阶段不跑，原本由它写出的 ``p1/qc_summary.json``、
    ``p1/qc_distributions.png``、``p1/provenance.json`` 就不会出现；报告会退化成
    「没有质控数据」。这里按同一套字段口径，用逐样本 QC 的统计补齐。
    """
    if not per_sample:
        return
    # 汇总口径：中位数按「原始细胞数」加权，避免大样本把中位数拉走
    def _wmedian(key: str, weight: str) -> float:
        rows = [(float(s.get(key) or 0), int(s.get(weight) or 0))
                for s in per_sample.values()]
        rows = [(v, w) for v, w in rows if w > 0] or [(float(s.get(key) or 0), 1)
                                                    for s in per_sample.values()]
        rows.sort(key=lambda x: x[0])
        total = sum(w for _v, w in rows) or 1
        acc = 0.0
        for v, w in rows:
            acc += w
            if acc >= total / 2:
                return v
        return rows[-1][0]

    summary = {
        "mode": "integrated",
        "n_cells_raw": int(sum(s.get("n_cells_raw") or 0 for s in per_sample.values())),
        "n_cells_kept": int(sum(s.get("n_cells_kept") or 0 for s in per_sample.values())),
        "median_counts_raw": round(_wmedian("median_counts", "n_cells_raw"), 1),
        "median_genes_raw": round(_wmedian("median_genes_raw", "n_cells_raw"), 1),
        "median_pct_ctrl": round(_wmedian("median_pct_ctrl", "n_cells_raw"), 2),
        "p95_pct_ctrl": round(max(float(s.get("p95_pct_ctrl") or 0)
                                 for s in per_sample.values()), 2),
        "thresholds": {"min_counts": args.min_counts, "min_genes": args.min_genes,
                       "max_pct_ctrl": args.max_pct_ctrl},
        "per_sample": [dict(sample=sid, **{k: v for k, v in stats.items()})
                       for sid, stats in per_sample.items()],
        "note": "整合模式：逐样本细胞级 QC，阈值一致；汇总中位数为按原始细胞数加权",
        # 质控分布图的口径：post_qc_cached 表示该样本命中缓存、用的是保留细胞分布
        "distribution_scope": ("post_qc_cached"
                               if any(v.get("scope") == "post_qc_cached"
                                      for v in raw_obs.values()) else "raw"),
        "versions": _versions(),
    }
    (out / "qc_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    (out / "provenance.json").write_text(
        json.dumps({"versions": _versions(),
                    "samples": list(per_sample),
                    "coordinate_convention": "per-sample, 见各样本 reader 记录",
                    "note": "整合模式下由 integration 阶段写入"},
                   ensure_ascii=False, indent=2), encoding="utf-8")

    if not raw_obs:
        return
    try:
        fig, axes = plt.subplots(1, 3, figsize=(14, 3.8), dpi=150)
        specs = (("total", "total counts", args.min_counts),
                 ("detected", "genes detected", args.min_genes),
                 ("pct_ctrl", "negative control %", args.max_pct_ctrl))
        for ax, (key, title, cut) in zip(axes, specs):
            for sid, obs in raw_obs.items():
                v = np.asarray(obs.get(key))
                if v.size == 0:
                    continue
                hi = float(np.percentile(v, 99)) or 1.0
                bins = np.linspace(0, max(hi, cut * 1.2), 60)
                ax.hist(np.clip(v, 0, bins[-1]), bins=bins, histtype="step",
                        linewidth=1.1, label=sid, alpha=0.9)
            ax.axvline(cut, color="#b3261e", linewidth=1.0, linestyle="--")
            ax.set_title(title, fontsize=9)
            ax.set_ylabel("cells", fontsize=8)
            ax.tick_params(labelsize=7)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
        axes[0].legend(fontsize=6.5, frameon=False)
        fig.tight_layout()
        _save(fig, out, "qc_distributions")
        plt.close(fig)
    except Exception as exc:  # noqa: BLE001 - 画图失败不该让整合失败
        print(f"[warn] 质控分布图绘制失败: {exc}", file=sys.stderr)


def _select_hvg(adata, n_hvg_requested: int, min_vars: int,
                batch_key: str) -> tuple[bool, int]:
    """按面板大小决定是否做 HVG 筛选，返回 (是否启用, 选中基因数)。

    与 p1 的主线口径对齐：1K 这种小 panel（基因数 ≤ min_vars）直接用全部基因，
    否则会像之前那样把 1000 个基因截成 999 个、报告里写「1000 个基因的 panel
    只用了 999 个高变基因」；n_hvg=0 也明确表示不筛选（全基因）。只有大 panel
    （6K / WTA）才真的按 n_hvg 选，省内存且与参数说明一致。
    结果写在 ``adata.var["highly_variable"]``。
    """
    n_vars = int(adata.n_vars)
    applied = bool(int(n_hvg_requested) > 0 and n_vars > int(min_vars))
    if not applied:
        adata.var["highly_variable"] = True
        return False, n_vars
    n_top = int(min(int(n_hvg_requested), max(200, n_vars - 1)))
    try:
        sc.pp.highly_variable_genes(adata, n_top_genes=n_top, batch_key=batch_key)
    except Exception as exc:  # noqa: BLE001 - 分批 HVG 异常退回全基因，不让整合整体失败
        print(f"[warn] 分批 HVG 计算失败（{exc}），退回全部基因不筛选", file=sys.stderr)
        adata.var["highly_variable"] = True
        return False, n_vars
    n_sel = int(adata.var["highly_variable"].sum())
    if n_sel < 200:
        # panel 较小或全部基因都被判为可变，退回全基因
        adata.var["highly_variable"] = True
        return False, n_vars
    return True, n_sel


def _design_check(present: list[str], batch_key: str,
                  batches: dict[str, str], groups: dict[str, str]) -> dict | None:
    """核对「分组」与「批次/样本」是否完全混杂（样本级设计检查）。

    什么算完全混杂：某个分组只落在 1 个批次（或 1 个样本）上。这时组间差异
    与批次/个体效应在数学上无法分开——比如两样本 1 组 1 个（实测
    d4_confounded_2：KO 1 样本 vs HET 1 样本），整合本身能跑，但任何
    「KO 与 HET 有差异」的结论都不能成立。
    每组有 ≥2 个独立批次时不算完全混杂（哪怕每个芯片只来自一个组），
    只记录批次嵌套于分组的信息。

    没登记分组（老任务 / 样本表未填 condition）时返回 None，不产生误报。
    """
    if not groups:
        return None
    used = [s for s in present if str(groups.get(s) or "").strip()]
    if len({str(groups[s]) for s in used}) < 2:
        return None
    g_of = {s: str(groups[s]) for s in used}
    b_of = {s: str(batches.get(s) or s) for s in used}
    groups_s: dict[str, list[str]] = {}
    groups_b: dict[str, set[str]] = {}
    batches_g: dict[str, set[str]] = {}
    for s in used:
        g, b = g_of[s], b_of[s]
        groups_s.setdefault(g, []).append(s)
        groups_b.setdefault(g, set()).add(b)
        batches_g.setdefault(b, set()).add(g)
    n_samples = {g: len(v) for g, v in groups_s.items()}
    n_batches = {g: len(v) for g, v in groups_b.items()}
    disjoint = all(len(v) == 1 for v in batches_g.values())
    confounded = any(n < 2 for n in n_batches.values())
    desc = "；".join(f"{g}: {n_samples[g]} 个样本 / {n_batches[g]} 个独立批次"
                     for g in sorted(groups_s))
    desc_en = "; ".join(f"{g}: {n_samples[g]} sample(s) / {n_batches[g]} independent batch(es)"
                        for g in sorted(groups_s))
    if confounded:
        detail = f"{desc}。分组与批次/样本完全混杂（有分组仅 1 个独立批次/样本）"
        detail_en = f"{desc_en}. Groups are completely confounded with batch/sample (a group has only 1 independent batch/sample)"
    else:
        detail = f"{desc}。每组跨多个独立批次，分组与批次可区分"
        detail_en = f"{desc_en}. Each group spans multiple independent batches; groups are distinguishable from batch"
        if disjoint:
            detail += "（批次嵌套于分组：每个批次只来自一个组）"
            detail_en += " (batches nested in groups: each batch comes from one group only)"
    return {
        "batch_key": batch_key,
        "groups": g_of,
        "batches": b_of,
        "n_samples_per_group": n_samples,
        "n_batches_per_group": n_batches,
        "group_batch_disjoint": bool(disjoint),
        "confounded": bool(confounded),
        "detail": detail,
        "detail_en": detail_en,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-root", required=True)
    ap.add_argument("--dataset-ids", required=True, help="逗号分隔的样本 ID")
    ap.add_argument("--out", default="runs/integration")
    ap.add_argument("--method", default="harmony",
                    choices=["harmony", "pca", "combat"])
    ap.add_argument("--batch-key", default="sample",
                    help="sample 或 chip_id；chip_id 需要 --chip-map")
    ap.add_argument("--chip-map", default="", help="sid=chip,sid=chip")
    ap.add_argument("--sample-dirs", default="",
                    help="sid=绝对路径,sid=绝对路径；样本登记在不同根目录时用")
    ap.add_argument("--sample-groups", default="",
                    help="sid=分组,sid=分组；用于核对分组与批次/样本是否完全混杂")
    ap.add_argument("--min-counts", type=int, default=50)
    ap.add_argument("--min-genes", type=int, default=20)
    ap.add_argument("--max-pct-ctrl", type=float, default=5.0)
    ap.add_argument("--resolution", type=float, default=0.8)
    ap.add_argument("--n-pcs", type=int, default=30)
    ap.add_argument("--n-hvg", type=int, default=2000,
                    help="大 panel 参与 PCA 的高变基因数；0 = 不筛选")
    ap.add_argument("--hvg-min-vars", type=int, default=3000,
                    help="面板基因数超过此值才启用 HVG（1K panel 全基因，与 p1 一致）")
    ap.add_argument("--max-cells-per-sample", type=int, default=60000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    ids = [s.strip() for s in args.dataset_ids.split(",") if s.strip()]
    root = Path(args.data_root)
    # 样本可以登记在不同盘/不同根：sid=路径 映射优先于 data_root/sid
    dir_map: dict[str, Path] = {}
    for pair in (args.sample_dirs or "").split(","):
        if "=" in pair:
            _sid, _path = pair.split("=", 1)
            if _sid.strip() and _path.strip():
                dir_map[_sid.strip()] = Path(_path.strip())

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from cosmx_reader import build_anndata  # noqa: E402 - 同目录脚本

    present: list[str] = []
    missing: list[str] = []
    parts: list[ad.AnnData] = []
    per_sample: dict[str, dict] = {}
    raw_obs: dict[str, dict[str, np.ndarray]] = {}   # 质控前的分布，画图用
    empty_samples: list[str] = []                     # QC 后 0 细胞的样本（不能进 HVG 分批）
    failed_samples: dict[str, str] = {}               # 读取/质控抛异常的样本及原因

    for sid in ids:
        try:
            d = dir_map.get(sid) or (root / sid)
            if not d.is_dir():
                missing.append(sid)
                continue
            cache = Path(os.environ.get("TMPDIR", "/tmp")) / "cosmx_integration_cache"
            cache.mkdir(parents=True, exist_ok=True)
            # 缓存键必须绑定样本的真实路径（拆分样本再绑父 exprMat 的大小/mtime）：
            # 不同数据集下允许出现同名子样本，仅用 sid 会把别的数据的缓存套进来。
            _src = str(d.resolve())
            try:
                _man = json.loads((d / "_fov_subset.json").read_text(encoding="utf-8"))
                _ep = Path(str(_man.get("parent_dir") or "")) / str(_man.get("exprmat_file") or "")
                if _ep.is_file():
                    _st = _ep.stat()
                    _src += f"|{_st.st_size}|{int(_st.st_mtime)}"
            except Exception:  # noqa: BLE001 - 普通目录无清单时仅按路径区分
                pass
            _tag = hashlib.sha1(_src.encode("utf-8", "replace")).hexdigest()[:10]
            cached = cache / (f"{sid}_{_tag}_{args.min_counts}_{args.min_genes}_"
                              f"{args.max_pct_ctrl}_{args.max_cells_per_sample}.h5ad")
            if cached.is_file():
                print(f"[info] 复用已 QC 缓存 {cached.name}", flush=True)
                adata = ad.read_h5ad(cached)
                stats = _json_sidecar(cached)
                if adata.n_obs == 0:
                    # 空样本不进 parts：scanpy 的 HVG 分批在空批次上会抛
                    # ValueError("Cannot cut empty array")，整次整合随之失败。
                    stats = dict(stats or {})
                    stats.setdefault("n_cells_kept", 0)
                    stats.setdefault("n_cells_used", 0)
                    stats["skipped_reason"] = "no cells passed QC (cached)"
                    per_sample[sid] = stats
                    empty_samples.append(sid)
                    print(f"[warn] {sid}: 缓存样本 QC 后 0 个细胞，已从整合中跳过", flush=True)
                    continue
                per_sample[sid] = stats
                present.append(sid)
                parts.append(adata)
                # 命中缓存时没有质控前的原始分布：用保留细胞的分布画图，
                # 至少让报告里的质控图不为空（口径写在 qc_summary 的 scope 里）
                _cols = {"total_counts", "n_genes_by_counts", "pct_ctrl"}
                if _cols <= set(adata.obs.columns):
                    raw_obs[sid] = {
                        "total": adata.obs["total_counts"].to_numpy(),
                        "detected": adata.obs["n_genes_by_counts"].to_numpy(),
                        "pct_ctrl": adata.obs["pct_ctrl"].to_numpy(),
                        "scope": "post_qc_cached",
                    }
                continue
            print(f"[info] 读取 {sid}: {d}", flush=True)
            adata, _rep = build_anndata(d)
            _X = adata.X
            _tot = np.asarray(_X.sum(axis=1)).ravel()
            _det = np.asarray((_X > 0).sum(axis=1)).ravel()
            _ctrl = np.asarray(adata.obs.get("n_ctrl", np.zeros(adata.n_obs))).ravel()
            raw_obs[sid] = {"total": _tot, "detected": _det,
                            "pct_ctrl": 100.0 * _ctrl / np.maximum(_tot, 1)}
            adata, stats = _qc_one(adata, args.min_counts, args.min_genes,
                                   args.max_pct_ctrl, args.max_cells_per_sample, args.seed)
            adata.obs["sample"] = sid
            per_sample[sid] = stats
            if adata.n_obs == 0:
                stats["skipped_reason"] = "no cells passed QC"
                empty_samples.append(sid)
                print(f"[warn] {sid}: QC 后 0 个细胞（min_counts={args.min_counts}, "
                      f"min_genes={args.min_genes}, max_pct_ctrl={args.max_pct_ctrl}），"
                      "已从整合中跳过", flush=True)
                continue
            present.append(sid)
            parts.append(adata)
            try:
                adata.write_h5ad(cached, compression="gzip")
                (cached.parent / (cached.stem + ".json")).write_text(
                    json.dumps(stats, ensure_ascii=False), encoding="utf-8")
            except Exception as exc:  # noqa: BLE001 - 缓存失败不影响分析
                print(f"[warn] 缓存写入失败: {exc}", file=sys.stderr)
            print(f"[info] {sid}: {stats['n_cells_kept']:,} 通过 QC, "
                  f"使用 {stats['n_cells_used']:,}", flush=True)
        except Exception as exc:  # noqa: BLE001 - 单个样本坏不拖垮整次整合
            msg = f"{type(exc).__name__}: {exc}"
            failed_samples[sid] = msg
            print(f"[warn] 读取/质控 {sid} 失败，已跳过：{msg}", file=sys.stderr, flush=True)

    if len(parts) < 2:
        _bits = []
        if missing:
            _bits.append(f"目录不存在 {len(missing)} 个：{missing[:6]}")
        if empty_samples:
            _bits.append(f"QC 后 0 细胞 {len(empty_samples)} 个：{empty_samples[:6]}")
        if failed_samples:
            _bits.append(f"读取失败 {len(failed_samples)} 个：{list(failed_samples)[:6]}")
        summary = {
            "enabled": True, "status": "insufficient_samples",
            "requested": ids, "present": present, "missing": missing,
            "empty_samples": empty_samples, "failed_samples": failed_samples,
            "message": ("整合至少需要两个可读且有细胞的样本，本次可用 "
                        f"{len(parts)} 个，已跳过整合。"
                        + ("；".join(_bits) if _bits else "")),
            "generated_at": datetime.now(timezone.utc).isoformat(),
        }
        (out / "integration_summary.json").write_text(
            json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
        print("[warn] 可用样本不足两个，整合跳过：" + summary["message"], file=sys.stderr)
        return 0

    adata = ad.concat(parts, label="sample", keys=present,
                      index_unique="-", merge="same")
    adata.obs["sample"] = adata.obs["sample"].astype("category")
    # 去掉未使用的分类水平：空样本（或芯片分组里无细胞）否则仍作为空批次进入
    # HVG/PCA 等分批步骤，触发 "Cannot cut empty array" 之类的非预期崩溃。
    adata.obs["sample"] = adata.obs["sample"].cat.remove_unused_categories()

    # 批次键：默认按样本校正；给了芯片映射且确实跨芯片时按芯片校正
    chip_map = {}
    for item in args.chip_map.split(","):
        if "=" in item:
            k, v = item.split("=", 1)
            if k.strip() and v.strip():
                chip_map[k.strip()] = v.strip()
    batch_key = "chip" if args.batch_key in ("chip", "chip_id") else "sample"
    batch_note = ""
    batch_note_en = ""
    if batch_key == "chip":
        adata.obs["chip"] = adata.obs["sample"].astype(str).map(chip_map).fillna("unknown")
        if adata.obs["chip"].nunique() < 2:
            batch_key = "sample"
            batch_note = "所选样本同属一个芯片，按样本校正"
            batch_note_en = "All selected samples share one chip; corrected by sample"
    adata.obs[batch_key] = adata.obs[batch_key].astype("category")
    adata.obs[batch_key] = adata.obs[batch_key].cat.remove_unused_categories()
    print(f"[info] 批次键 = {batch_key}（{adata.obs[batch_key].nunique()} 个批次）", flush=True)
    # 分组与批次/样本是否完全混杂：结果写进 summary，供评估闸门与报告使用
    _groups: dict[str, str] = {}
    for item in (args.sample_groups or "").split(","):
        if "=" in item:
            _k, _v = item.split("=", 1)
            if _k.strip() and _v.strip():
                _groups[_k.strip()] = _v.strip()
    _batch_of = {s: str(adata.obs.loc[adata.obs["sample"].astype(str) == s, batch_key]
                        .astype(str).iloc[0])
                 for s in present if (adata.obs["sample"].astype(str) == s).any()}
    design_check = _design_check(present, batch_key, _batch_of, _groups)
    if design_check and design_check.get("confounded"):
        print(f"[warn] 设计混杂：{design_check['detail']}", flush=True)
    adata.var_names_make_unique()
    print(f"[info] 合并后 {adata.n_obs:,} 细胞 × {adata.n_vars:,} 基因", flush=True)

    # 归一化前把原始 counts 存进 layers：整合模式不跑 cluster，p1 那份 counts 矩阵
    # 在联合对象上不存在；下游要做「背景 + profile」这类基于 counts 的核对（如
    # scripts/posterior_typing.py）只能从这份 layer 取。代价是文件变大（稀疏，可接受）。
    adata.layers["counts"] = adata.X.copy()

    # 按细胞归一化后再取 HVG；不同样本测序深度差异大，先各自标定尺度
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    hvg_applied, n_sel = _select_hvg(adata, args.n_hvg, args.hvg_min_vars, batch_key)
    # PCA/校正只在 HVG 子集的工作副本上做（scale 会把稀疏矩阵稠密化，不能
    # 写回主对象）。主对象 adata 必须保留全基因、log1p 归一化后的 X：
    # 下游注释（cosmx_annotate）与 CellTypist 读的就是它——以前这里直接把
    # adata 切成 HVG 再 scale，写出的联合对象 X 成了 z-score、还少了基因，
    # 结果注释把 63% 的细胞判成 Unresolved、转移直接报「Invalid expression matrix」。
    work = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(work, max_value=10)
    n_pcs = int(min(args.n_pcs, work.n_vars - 1, work.n_obs - 1))
    sc.tl.pca(work, n_comps=n_pcs, svd_solver="arpack")

    labels = adata.obs[batch_key].astype(str).to_numpy()
    asw_before = _batch_asw(work.obsm["X_pca"][:, :min(30, n_pcs)], labels, args.seed)

    method = args.method
    applied = method
    note = ""
    note_en = ""
    if method == "harmony":
        try:
            sc.external.pp.harmony_integrate(work, batch_key,
                                             basis="X_pca", adjusted_basis="X_pca_harmony")
        except Exception:
            # scanpy 1.11 + harmonypy 2.x 偶发 obsm 写入形状错误，直接调用
            # harmonypy 并把校正矩阵写回，比退回未校正空间更可取
            try:
                import harmonypy

                ho = harmonypy.run_harmony(
                    np.asarray(work.obsm["X_pca"], dtype=np.float64),
                    work.obs, batch_key)
                Z = np.asarray(ho.Z_corr)
                if Z.shape[0] != work.n_obs:
                    Z = Z.T
                work.obsm["X_pca_harmony"] = np.ascontiguousarray(Z)
            except Exception as exc:  # noqa: BLE001 - Harmony 不可用时不能中断分析
                applied = "pca"
                note = f"Harmony 不可用（{exc}），退回未校正的 PCA 空间"
                note_en = f"Harmony unavailable ({exc}); fell back to uncorrected PCA space"
                print(f"[warn] {note}", file=sys.stderr)
    elif method == "combat":
        try:
            sc.pp.combat(work, key=batch_key)
            sc.tl.pca(work, n_comps=n_pcs, svd_solver="arpack")
        except Exception as exc:  # noqa: BLE001
            applied = "pca"
            note = f"ComBat 不可用（{exc}），退回 PCA"
            note_en = f"ComBat unavailable ({exc}); fell back to PCA"
            print(f"[warn] {note}", file=sys.stderr)

    # 把降维/校正结果挂回全基因主对象；X 仍是 log1p 归一化表达
    adata.obsm["X_pca"] = work.obsm["X_pca"]
    if "X_pca_harmony" in work.obsm:
        adata.obsm["X_pca_harmony"] = work.obsm["X_pca_harmony"]
    use_rep = "X_pca_harmony" if applied == "harmony" else "X_pca"
    asw_after = _batch_asw(adata.obsm[use_rep][:, :min(30, n_pcs)], labels, args.seed)

    _patch_umap_numba()
    _build_knn_graph(adata, n_neighbors=15, use_rep=use_rep,
                     random_state=args.seed)
    sc.tl.leiden(adata, resolution=args.resolution, key_added="leiden",
                 random_state=args.seed, flavor="igraph", n_iterations=2,
                 directed=False)
    # umap 0.6 的 numba 内核要求 C 连续数组；pynndescent 在部分 numpy 版本下
    # 返回非连续 knn 数组会直接 TypingError，因此改用 sklearn 近邻并强制连续
    emb = np.ascontiguousarray(adata.obsm[use_rep][:, :min(30, n_pcs)],
                               dtype=np.float32)
    try:
        _umap_fit(adata, emb, args.seed)
    except Exception as exc:  # noqa: BLE001
        print(f"[warn] UMAP 计算失败（{exc}），改用 PCA 前两维", file=sys.stderr)
        adata.obsm["X_umap"] = emb[:, :2].copy()

    clusters = adata.obs["leiden"].astype(str).to_numpy()
    entropy = _mixing_entropy(clusters, labels)

    # 簇 × 样本构成：整合分析最常被追问的一张表
    tab = (pd.crosstab(adata.obs["leiden"], adata.obs["sample"])
           .reindex(sorted(adata.obs["leiden"].unique(), key=lambda x: int(x))))
    tab.to_csv(out / "cluster_by_sample.csv")
    pct = (tab.div(tab.sum(axis=1), axis=0) * 100).round(2)
    pct.to_csv(out / "cluster_by_sample_pct.csv")

    comp_rows = []
    for sid in present:
        sub = adata.obs[adata.obs["sample"] == sid]
        vc = sub["leiden"].value_counts()
        for cl in tab.index:
            comp_rows.append({
                "sample": sid, "leiden": str(cl),
                "n": int(vc.get(cl, 0)),
                "pct": round(100.0 * int(vc.get(cl, 0)) / max(len(sub), 1), 2),
            })
    pd.DataFrame(comp_rows).to_csv(out / "composition_by_sample.csv", index=False)

    # 图：左按样本着色，右按联合簇着色
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), dpi=150)
    um = adata.obsm["X_umap"]
    palette = plt.get_cmap("tab10")
    for i, sid in enumerate(present):
        m = (adata.obs["sample"] == sid).to_numpy()
        axes[0].scatter(um[m, 0], um[m, 1], s=1.2, color=palette(i % 10),
                        label=sid, alpha=0.65, linewidths=0)
    axes[0].set_title("Integrated UMAP · by sample", fontsize=10)
    axes[0].legend(markerscale=8, fontsize=7, frameon=False, loc="best")
    cl_ids = list(tab.index)
    for i, cl in enumerate(cl_ids):
        m = (adata.obs["leiden"].astype(str) == str(cl)).to_numpy()
        axes[1].scatter(um[m, 0], um[m, 1], s=1.2, color=palette(i % 10),
                        label=f"C{cl}", alpha=0.7, linewidths=0)
    axes[1].set_title(f"Integrated UMAP · Leiden (res={args.resolution})", fontsize=10)
    axes[1].legend(markerscale=8, fontsize=6, frameon=False, ncol=2, loc="best")
    for ax in axes:
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel("UMAP1", fontsize=8)
        ax.set_ylabel("UMAP2", fontsize=8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout()
    _save(fig, out, "umap_integration")
    plt.close(fig)

    adata.write_h5ad(out / "adata_integrated.h5ad", compression="gzip")
    # 报告质控章所需的桥接产物（整合模式下 cluster 不跑，这些原本由它产出）
    _write_bridges(out, per_sample, raw_obs, present, args)

    summary = {
        "enabled": True,
        "status": "ok",
        # 流程位置：整合在聚类之前（逐样本质控 → 合并/校正 → 联合聚类）。
        # 旧流程把整合当成聚类之后的延伸步骤，报告要靠这个字段区分，
        # 否则会把老任务也写成「整合在前」。
        "flow": "integration_first",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "method": applied,
        "method_requested": method,
        "note": "; ".join(x for x in (batch_note, note) if x),
        "note_en": "; ".join(x for x in (batch_note_en, note_en) if x),
        "samples": present,
        "missing_samples": missing,
        "empty_samples": empty_samples,
        "failed_samples": failed_samples,
        "design_check": design_check,
        "per_sample": per_sample,
        "n_cells": int(adata.n_obs),
        "n_genes_total": int(parts[0].n_vars),
        "n_hvg": int(n_sel),
        "n_hvg_requested": int(args.n_hvg),
        "hvg_applied": bool(hvg_applied),
        "n_clusters": int(len(cl_ids)),
        "resolution": args.resolution,
        "n_pcs": n_pcs,
        "batch_key": batch_key,
        "batch_asw_before": None if np.isnan(asw_before) else round(asw_before, 4),
        "batch_asw_after": None if np.isnan(asw_after) else round(asw_after, 4),
        "mixing_entropy": None if np.isnan(entropy) else round(entropy, 4),
        "clusters": [str(c) for c in cl_ids],
        "versions": _versions(),
        "cluster_sizes": {str(k): int(v) for k, v in
                          adata.obs["leiden"].value_counts().items()},
    }
    (out / "integration_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    print("\n===== 整合结果 =====")
    print(f"  方法 {applied} | 细胞 {adata.n_obs:,} | 簇 {len(cl_ids)}")
    print(f"  batch ASW: {asw_before:.4f} -> {asw_after:.4f}（越低越混合）")
    print(f"  样本混合熵: {entropy:.3f}（1 = 完全混合）")
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    _rc = main()
    # 产物均已写完并关闭；先刷新日志，再跳过解释器清理直接退出——部分环境中
    # numba/OpenMP 线程与 matplotlib/HDF5 的释放顺序会让进程在退出时卡住或崩溃。
    try:
        sys.stdout.flush()
        sys.stderr.flush()
    except Exception:  # noqa: BLE001
        pass
    os._exit(int(_rc or 0))
