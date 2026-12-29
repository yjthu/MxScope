#!/usr/bin/env python3
"""CosMx P1 流水线：读取 → QC → 归一化 → 降维聚类 → marker 注释 → 落盘。

设计原则：
  - 参数全部由 CLI 显式给定，不交给 LLM 决定（可复现）
  - 产出 h5ad + 图 + 汇总 JSON + provenance（含输入 md5）
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import os
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

# 共享存储（NFS）上 HDF5 文件锁不可用，读写 h5ad 前必须关闭，否则报 errno 37
os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

import numpy as np
import pandas as pd
from scipy import sparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
from plotstyle import BAD, INK_2, OK, PALETTE, WARN, palette  # noqa: E402
from plotstyle import halo_texts  # noqa: E402
from plotstyle import lineage_color  # noqa: E402
_setup()


import anndata as ad
import scanpy as sc

# 兼容层：scipy>=1.17 移除了 sparse array 的 getnnz，而 scanpy 1.11.x 仍在调用
from scipy.sparse import csr_array, csc_array

for _cls in (csr_array, csc_array):
    if not hasattr(_cls, "getnnz"):
        def _getnnz(self, axis=None):
            return self.nnz if axis is None else self._getnnz(axis=axis)
        _cls.getnnz = _getnnz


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


CONTROL_PREFIX = ("Negative", "NegPrb", "SystemControl", "SysCtrl", "FalseCode")


def _pkg_version(name: str) -> str:
    """Installed version of an analysis package, or 未安装 when absent."""
    from importlib import metadata
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return "未安装"

MARKERS = {
    "Epithelial": ["Epcam", "Cdh1", "Krt8", "Krt18", "Krt19", "Krt20"],
    "Fibroblast": ["Col1a1", "Col1a2", "Col3a1", "Pdgfra", "Dcn", "Lum"],
    "Endothelial": ["Pecam1", "Cdh5", "Flt1", "Emcn", "Vwf"],
    "T_NK": ["Cd3e", "Cd3d", "Cd3g", "Cd2", "Nkg7", "Gzma"],
    "B": ["Cd19", "Ms4a1", "Cd79a", "Cd79b"],
    "Plasma": ["Jchain", "Mzb1", "Sdc1", "Derl3"],
    "Myeloid": ["Lyz2", "Cd68", "Itgam", "Csf1r", "Fcgr3", "Ccl6"],
    "SmoothMuscle_Pericyte": ["Acta2", "Tagln", "Des", "Rgs5", "Myh11"],
    "Proliferating": ["Mki67", "Top2a", "Stmn1", "Birc5"],
}


def find_one(root: Path, suffix: str) -> Path | None:
    for s in (suffix, suffix + ".gz"):
        hits = [h for h in sorted(glob.glob(str(root / f"*{s}"))) if not h.endswith(".md5")]
        if hits:
            return Path(hits[0])
    return None


def is_control(c: str) -> bool:
    low = str(c).lower()
    return any(low.startswith(p.lower()) for p in CONTROL_PREFIX)


def md5(path: Path, buf: int = 1 << 20) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        while chunk := f.read(buf):
            h.update(chunk)
    return h.hexdigest()


def draw_umap_overview(adata, emb_label: str, out) -> None:
    """画「Leiden 聚类 + 初步类型」双面板 UMAP。

    抽成函数是为了能对已有 h5ad 单独重绘（改配色时不必重跑整条 p1），
    也免得再写一份几乎相同的绘图代码。
    """
    # 图 1：聚类结果。右面板在「注释前」是清一色 Unassigned，画出来等于空白，
    # 所以只有当 celltype 真的分出类型时才画 UMAP，否则改画每簇细胞数——
    # 后者在挑簇、判断测序深度是否失衡时更有用。
    n_clusters = int(adata.obs["leiden"].nunique())
    # 用 palette(n) 而不是 PALETTE[:n]：簇数超过 8 时切片只会拿到 8 个色，
    # 第 9 个簇会和第 1 个簇同色（scanpy 还会因颜色数不足报错）。
    adata.uns["leiden_colors"] = palette(max(n_clusters, 1))
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.6))
    sc.pl.umap(adata, color="leiden", ax=axes[0], show=False,
               legend_loc="on data", size=8, alpha=.85,
               title=f"Leiden clusters \u00b7 {n_clusters} clusters ({emb_label})",
               frameon=False)
    n_types = int(adata.obs["celltype_cluster"].nunique())
    if n_types > 1:
        # 按谱系名取色：这里的粗分类和后面 annotate 阶段用同一套色，
        # 两张 UMAP 对照时不会因为颜色不同而误以为类型变了。
        _ct_cats = (list(adata.obs["celltype_cluster"].cat.categories)
                    if hasattr(adata.obs["celltype_cluster"], "cat")
                    else sorted(adata.obs["celltype_cluster"].astype(str).unique()))
        adata.uns["celltype_cluster_colors"] = [lineage_color(str(c)) for c in _ct_cats]
        sc.pl.umap(adata, color="celltype_cluster", ax=axes[1], show=False,
                   legend_loc="right margin", size=8, alpha=.85,
                   # 这一步只是 score_genes 逐细胞打分的粗分类，和 annotate 阶段的
                   # 簇级判读可能不同（本数据里簇 0 这里判 Myeloid、annotate 判
                   # Epithelial）。标题写明是 preliminary，免得两张图对不上时
                   # 让人以为是流程 bug。
                   title="Preliminary type \u00b7 marker score (see annotation stage)",
                   frameon=False)
    else:
        ax = axes[1]
        ax.clear()
        vc = adata.obs["leiden"].value_counts().sort_values()
        share = vc / adata.n_obs * 100
        ax.barh([str(i) for i in vc.index], vc.to_numpy(), color=PALETTE[0],
                height=.72, linewidth=0)
        ax.set_xlabel("Cells")
        ax.set_ylabel("Leiden cluster")
        ax.set_title("Cells per cluster")
        for i, (n, pc) in enumerate(zip(vc.to_numpy(), share.to_numpy())):
            ax.annotate(f"{n:,}  ({pc:.1f}%)", (n, i), xytext=(4, 0),
                        textcoords="offset points", va="center",
                        fontsize=8.5, color=INK_2)
        ax.set_xlim(0, float(vc.max()) * 1.28)
        ax.grid(False, axis="y")
        ax.annotate("no cell type resolved before annotation stage",
                    xy=(.98, .03), xycoords="axes fraction", ha="right",
                    va="bottom", fontsize=8, color="#9A93A4")
    # 簇编号是写在点云上的，深色字压在密集点上几乎看不清，加白描边。
    halo_texts(axes[0], lw=2.8, size=11)
    fig.subplots_adjust(left=.015, right=.86, top=.9, bottom=.03, wspace=.05)
    _save(fig, out, "umap_overview")
    plt.close(fig)


def _load_canonical(h5: Path):
    """读 canonical h5ad：X 必须是原始 counts，obs 必带 fov，可选 n_ctrl / spatial。

    明确拒绝已标准化的矩阵——负值当 counts 会让 log1p/PCA 算出无意义的结果，
    而这种错误在图上往往「看起来还行」，等到注释阶段才发现就晚了。
    """
    a = ad.read_h5ad(str(h5))
    if "fov" not in a.obs:
        raise SystemExit(f"{h5.name}: obs 缺 fov，无法按视野做质控与空间分析")
    if a.n_obs < 10 or a.n_vars < 10:
        raise SystemExit(f"{h5.name}: 维度异常 {a.n_obs} x {a.n_vars}")
    X = a.X.tocsr() if hasattr(a.X, "tocsr") else sparse.csr_matrix(a.X)
    xmin = float(X.data.min()) if X.nnz else 0.0
    if xmin < -1e-6:
        raise SystemExit(
            f"{h5.name}: X 含负值（最小 {xmin:.3g}），看起来是标准化后的矩阵；"
            "canonical 入口要求原始 counts。请改用 counts 层或重新导出。")
    a.X = X
    if "n_ctrl" not in a.obs:
        a.obs["n_ctrl"] = np.zeros(a.n_obs, dtype=np.float32)
    # 外部 h5ad 可能把负对照探针留在 X/var_names 里：自动剥离并把计数累加到
    # obs.n_ctrl（否则 PCA/聚类会把探针当基因，pct_ctrl 也读成 0）
    try:
        from cosmx_reader import strip_control_genes
        _stripped = strip_control_genes(a)
    except Exception as exc:  # noqa: BLE001 - 失败时保留原样并明确警告
        _stripped = {"n_removed": 0}
        print(f"[warn] h5ad 负对照探针自动剥离失败：{exc}", file=sys.stderr)
    if _stripped.get("n_removed"):
        a.uns["h5ad_controls_stripped"] = int(_stripped["n_removed"])
    genes = list(map(str, a.var_names))
    # 行索引统一成 RangeIndex：CosMx 的 CSV 入口本来就产出 "0".."N-1"，
    # 两个入口的产物才能逐行对齐（细胞身份仍在 obs.fov / obs.cell_ID 里）。
    if "cell_ID" in a.obs:
        a.obs["cell_ID"] = a.obs["cell_ID"].astype(str)
    a.obs_names = pd.Index([str(i) for i in range(a.n_obs)])
    print(f"[info] 来自 h5ad {h5.name}: cells={a.n_obs:,} genes={len(genes)}"
          f"（对照已聚合在 obs.n_ctrl）")
    return a, genes, [], [h5]


def _read_expression_csr(expr_p: Path, fov_col: str, cid_col: str,
                         gene_cols: list[str], ctrl_cols: list[str],
                         keep_fovs: set[str] | None = None,
                         chunk_rows: int | None = None):
    """分块读取表达矩阵并直接构造 CSR，避免全量 read_csv 造成 OOM。

    返回 (fov_values, cell_id_values, X, n_ctrl)。``keep_fovs`` 非空时按
    FOV 字符串（1 / 1.0 / "1" 归一）过滤；每块目标约 1600 万个数值，
    大 panel 自动减小行数（float64 读入 + float32 转稀疏的峰值受限）。
    """
    n_cols = max(len(gene_cols) + len(ctrl_cols) + 2, 1)
    if chunk_rows is None:
        chunk_rows = max(500, min(50_000, 16_000_000 // n_cols))
    blocks: list = []
    fov_parts: list = []
    cid_parts: list = []
    ctrl_parts: list = []
    n_read = 0
    for ch in pd.read_csv(expr_p, chunksize=chunk_rows, low_memory=False):
        if keep_fovs is not None:
            norm = (ch[fov_col].astype(str).str.strip()
                    .str.replace(r"\.0$", "", regex=True))
            mask = norm.isin(keep_fovs)
            if not mask.any():
                continue
            if not mask.all():
                ch = ch.loc[mask]
        blocks.append(sparse.csr_matrix(ch[gene_cols].to_numpy(dtype=np.float32)))
        fov_parts.append(ch[fov_col].to_numpy())
        cid_parts.append(ch[cid_col].to_numpy())
        if ctrl_cols:
            ctrl_parts.append(ch[ctrl_cols].sum(axis=1).to_numpy(dtype=np.float32))
        else:
            ctrl_parts.append(np.zeros(len(ch), dtype=np.float32))
        n_read += len(ch)
        print(f"[info] 已读 {n_read:,} 行", flush=True)
    if blocks:
        X = sparse.vstack(blocks, format="csr")
        fov_values = np.concatenate(fov_parts)
        cid_values = np.concatenate(cid_parts)
        ctrl_sum = np.concatenate(ctrl_parts).astype(np.float32, copy=False)
    else:
        X = sparse.csr_matrix((0, len(gene_cols)), dtype=np.float32)
        fov_values = np.array([], dtype=object)
        cid_values = np.array([], dtype=object)
        ctrl_sum = np.zeros(0, dtype=np.float32)
    return fov_values, cid_values, X, ctrl_sum


def _load_cosmx_dir(root: Path):
    """读 CosMx 三件套，构造与分析路径一致的 AnnData。

    全程分块读取（只保留每块转出的稀疏矩阵与细胞键），不再把整张
    exprMat 一次读进内存，大 panel / 多细胞样本也不会 OOM。
    """
    meta_p = find_one(root, "metadata_file.csv")
    try:
        from cosmx_reader import find_expr_file, read_fov_subset
        expr_p = find_expr_file(root)
        _subset = read_fov_subset(root)
    except Exception:  # noqa: BLE001 - 兼容单独拷出的旧脚本
        expr_p = find_one(root, "exprMat_file.csv")
        _subset = None
    if not expr_p or not meta_p:
        raise SystemExit("[error] 缺少 exprMat 或 metadata")

    print(f"[info] {expr_p.name}")
    try:
        from cosmx_reader import ID_COLS as _ID_COLS
    except Exception:
        _ID_COLS = ("fov", "FOV", "cell_ID", "cell_id", "cell", "Cell")
    # 只读表头：列名决定基因/对照/ID 列，不加载数据行。
    _cols = [str(c) for c in pd.read_csv(expr_p, nrows=0).columns]
    # CosMx exports may carry an extra string column such as `cell`
    # (e.g. "c_4_1_1"); treating it as a gene breaks the float cast.
    id_cols = [c for c in _ID_COLS if c in _cols]
    gene_cols = [c for c in _cols if c not in id_cols and not is_control(c)]
    ctrl_cols = [c for c in _cols if is_control(c)]
    fov_col = next((c for c in ("fov", "FOV") if c in _cols), None)
    cid_col = next((c for c in ("cell_ID", "cell_id", "cell", "Cell") if c in _cols), None)
    if not fov_col or not cid_col:
        raise SystemExit(f"[error] {expr_p.name} 缺少 fov / cell_ID 列")

    _keep = None
    if _subset:
        # 拆分样本：exprMat 是原目录的完整矩阵，只保留本样本 FOV 的行。
        # 同时以 metadata 的 fov 为准，避免两边的 FOV 写法差异漏过滤。
        _meta_head = pd.read_csv(meta_p, usecols=lambda c: c.strip().lower() == "fov",
                                 low_memory=False)
        _keep = {str(v).strip().removesuffix(".0") for v in _meta_head["fov"].unique()}
    fov_values, cid_values, X, n_ctrl = _read_expression_csr(
        expr_p, fov_col, cid_col, gene_cols, ctrl_cols, keep_fovs=_keep)
    print(f"[info] cells={len(fov_values):,} genes={len(gene_cols)} controls={len(ctrl_cols)}")

    obs = pd.DataFrame({"fov": fov_values, "cell_ID": cid_values})
    obs["n_ctrl"] = n_ctrl
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(gene_cols, name="gene")))
    del X

    # 合并 metadata 的面积等字段（避免与已有 fov/cell_ID 列名冲突）
    meta = pd.read_csv(meta_p, low_memory=False)
    add_cols = [c for c in ("Area", "nCount_RNA", "nFeature_RNA",
                            "nCount_negprobes", "nCount_falsecode",
                            "CenterX_global_px", "CenterY_global_px")
                if c in meta.columns]
    merged = adata.obs.merge(meta[["fov", "cell_ID"] + add_cols], on=["fov", "cell_ID"],
                             how="left", suffixes=("", "_meta"))
    merged = merged[[c for c in merged.columns if not c.endswith("_meta")]]
    merged.index = adata.obs_names
    # 把 FOVindexing.csv 的样本信息按 FOV 落到每个细胞：一套导出里可能有
    # 多个 FFPE 切片/样本位点，只写目录名会让它们全部混成一个样本。
    try:
        from cosmx_reader import merge_fov_samples, read_fov_sample_index
        _fov_idx = read_fov_sample_index(root)
        if not _fov_idx.empty:
            merged = merge_fov_samples(merged.reset_index(drop=True), _fov_idx)
            merged.index = adata.obs_names
    except Exception as exc:  # noqa: BLE001 - 缺索引时保持原行为并在日志说明
        print(f"[warn] FOVindexing.csv 样本字段未能合并：{exc}", file=sys.stderr)
    adata.obs = merged
    return adata, gene_cols, ctrl_cols, [expr_p, meta_p]


def main() -> int:
    ap = argparse.ArgumentParser()
    # 两种输入二选一：--dir 读厂商原始三件套（CosMx），--h5ad 读已规范化的
    # AnnData（X = 原始 counts、obs.fov、obs.n_ctrl、obsm.spatial）。
    # 后者是接其它平台（Xenium / Atera）的入口，分析逻辑完全共用。
    ap.add_argument("--dir", default="")
    ap.add_argument("--h5ad", default="",
                    help="canonical h5ad：X 为原始 counts，obs 有 fov，"
                         "可选 obsm['spatial']（µm）与 obs['n_ctrl']")
    ap.add_argument("--out", default="runs/p1")
    ap.add_argument("--min-counts", type=int, default=50)
    ap.add_argument("--min-genes", type=int, default=20)
    ap.add_argument("--max-pct-ctrl", type=float, default=5.0)
    ap.add_argument("--resolution", type=float, default=0.8)
    ap.add_argument("--n-pcs", type=int, default=30)
    # 高变基因数。只对「基因数超过 hvg_min_vars」的大 panel 生效（6K / WTA）；
    # 1K panel 全基因降维本来就快，走原路径可以避免改变既有结果。
    # 设 0 表示不做 HVG 筛选（全基因 scale，内存占用随基因数线性上升）。
    ap.add_argument("--n-hvg", type=int, default=2000,
                    help="大 panel 参与 PCA 的高变基因数；0 = 不筛选")
    ap.add_argument("--hvg-min-vars", type=int, default=3000,
                    help="panel 基因数超过此值才启用 HVG（1K panel 不受影响）")
    # 浅测序样本（CosMx 单细胞 counts 中位数只有几十）在固定阈值下可能一个细胞
    # 都留不下来，随后 log1p/PCA 抛出的是 sklearn 的「0 sample(s)」栈，用户根本
    # 看不出是质控阈值的问题。auto 会按本样本分布放宽并如实记录，fixed 保持原语义。
    ap.add_argument("--qc-mode", choices=("fixed", "auto"), default="auto",
                    help="fixed=严格使用给定阈值；auto=阈值过严时按数据分布自动放宽")
    ap.add_argument("--min-cells", type=int, default=50,
                    help="质控后至少保留多少细胞，低于此值判为不可分析")
    args = ap.parse_args()

    if not args.dir and not args.h5ad:
        raise SystemExit("需要 --dir 或 --h5ad")
    root = Path(args.dir).resolve() if args.dir else None
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    if args.h5ad:
        adata, gene_cols, ctrl_cols, inputs = _load_canonical(Path(args.h5ad))
    else:
        adata, gene_cols, ctrl_cols, inputs = _load_cosmx_dir(root)

    sc.pp.calculate_qc_metrics(adata, inplace=True, percent_top=None, log1p=False)
    adata.obs["pct_ctrl"] = 100.0 * adata.obs["n_ctrl"] / np.maximum(adata.obs["total_counts"], 1)

    n0 = adata.n_obs
    _h5_ctrl = int(adata.uns.get("h5ad_controls_stripped") or 0) if args.h5ad else 0
    qc = {
        "n_cells_raw": int(n0),
        "n_genes": int(len(gene_cols)),
        # h5ad 入口的对照已经聚合在 obs.n_ctrl 里：若输入 h5ad 残留负对照
        # 探针列，剥离数记在 uns 里可如实报告；本就没有探针列时留 None
        # （写 0 会被报告读成「这份数据没有负对照」）。
        "n_controls": (int(len(ctrl_cols)) if ctrl_cols else
                       (_h5_ctrl if _h5_ctrl else (None if args.h5ad else 0))),
        "median_counts_raw": float(np.median(adata.obs["total_counts"])),
        "median_genes_raw": float(np.median(adata.obs["n_genes_by_counts"])),
        "median_pct_ctrl": float(np.median(adata.obs["pct_ctrl"])),
        "p95_pct_ctrl": float(np.percentile(adata.obs["pct_ctrl"], 95)),
    }

    requested = {"min_counts": args.min_counts, "min_genes": args.min_genes,
                 "max_pct_ctrl": args.max_pct_ctrl}
    _total = adata.obs["total_counts"].to_numpy(dtype=float)
    _ngene = adata.obs["n_genes_by_counts"].to_numpy(dtype=float)
    _pctrl = adata.obs["pct_ctrl"].to_numpy(dtype=float)

    def _gate(mc: float, mg: float, pc: float) -> np.ndarray:
        return (_total >= mc) & (_ngene >= mg) & (_pctrl <= pc)

    eff = dict(requested)
    relaxed: list[str] = []
    mask = _gate(eff["min_counts"], eff["min_genes"], eff["max_pct_ctrl"])
    floor = max(int(args.min_cells), 1)

    if args.qc_mode == "auto" and int(mask.sum()) < floor:
        # 先放宽测序深度（按本样本 5% 分位，且不低于 1 条 counts）；
        # 负对照占比先不动——它判的是背景噪声，放宽了会把噪声细胞放进来。
        mc = max(1, min(int(eff["min_counts"]), int(round(np.percentile(_total, 5)))))
        mg = max(1, min(int(eff["min_genes"]), int(round(np.percentile(_ngene, 5)))))
        if (mc, mg) != (eff["min_counts"], eff["min_genes"]):
            relaxed.append(
                f"深度阈值按本样本 5% 分位放宽：counts {eff['min_counts']}→{mc}、"
                f"基因 {eff['min_genes']}→{mg}")
        eff["min_counts"], eff["min_genes"] = mc, mg
        mask = _gate(mc, mg, eff["max_pct_ctrl"])
        if int(mask.sum()) < floor:
            # 深度已经很松还是不够，才动负对照阈值（取 95% 分位）
            pc = min(100.0, max(float(eff["max_pct_ctrl"]),
                                float(np.percentile(_pctrl, 95))))
            if pc != eff["max_pct_ctrl"]:
                relaxed.append(
                    f"负对照阈值按本样本 95% 分位放宽：max_pct_ctrl "
                    f"{eff['max_pct_ctrl']:g}→{pc:.4g}")
            eff["max_pct_ctrl"] = pc
            mask = _gate(mc, mg, pc)

    n_keep = int(mask.sum())
    if n_keep < floor:
        # 无法分析时把「为什么」说清楚：原始分布 + 生效阈值 + 该怎么调。
        # 不复现 sklearn 的 "Found array with 0 sample(s)" 栈。
        basis = {"n_cells_raw": int(n0),
                 "n_cells_kept": n_keep,
                 "thresholds": eff,
                 "thresholds_requested": requested,
                 "qc_mode": args.qc_mode,
                 "median_counts_raw": float(np.median(_total)),
                 "median_genes_raw": float(np.median(_ngene)),
                 "median_pct_ctrl": float(np.median(_pctrl))}
        with open(out / "qc_summary.json", "w", encoding="utf-8") as f:
            json.dump(basis, f, ensure_ascii=False, indent=2)
        print(f"[error] 质控后只剩 {n_keep} 个细胞（原始 {n0:,}），达不到最少 "
              f"{floor} 个，无法继续聚类。", file=sys.stderr)
        print(f"        本样本分布：counts 中位数 {np.median(_total):.0f}、"
              f"检出基因中位数 {np.median(_ngene):.0f}、"
              f"负对照占比中位数 {np.median(_pctrl):.1f}%", file=sys.stderr)
        print(f"        生效阈值：min_counts={eff['min_counts']} "
              f"min_genes={eff['min_genes']} max_pct_ctrl={eff['max_pct_ctrl']:g}%",
              file=sys.stderr)
        print("        处理办法：把 qc.min_counts 降到与 counts 中位数同量级"
              "（这类浅测序数据常见 10~50），或放宽 qc.max_pct_ctrl；"
              "也可以保持 --qc-mode auto 让它按分布自适应。", file=sys.stderr)
        return 3

    adata = adata[mask].copy()
    pct_keep = adata.n_obs / max(n0, 1) * 100
    print(f"[info] QC 保留 {adata.n_obs:,} / {n0:,}  ({pct_keep:.1f}%)")
    if relaxed:
        print("[warn] 固定阈值下存活细胞过少，已按本样本分布放宽：", file=sys.stderr)
        for line in relaxed:
            print(f"       - {line}", file=sys.stderr)
        print(f"       生效阈值：counts≥{eff['min_counts']}、基因≥{eff['min_genes']}、"
              f"负对照≤{eff['max_pct_ctrl']:g}%", file=sys.stderr)
    qc["n_cells_kept"] = int(adata.n_obs)
    qc["thresholds"] = dict(eff)
    qc["thresholds_requested"] = dict(requested)
    qc["qc_mode"] = args.qc_mode
    # ---- 阈值口径披露（对齐官方 CosMx vignette 的面板分档建议；不改阈值）----
    # NanoString CosMx Analysis Scratch Space（vignette 第 1 篇）建议按 panel 分档：
    # 1K 20–50、6K 50–100、WTx 100–200，删除比例建议 ≤10%（宽松 5%）；
    # 这里只记录「阈值落在哪档 / 实际删了多少 / 是否超出建议」，便于报告和审稿核对。
    # 不在这里静默改用户给的阈值：删除率不达标时用 stderr 明确提示、由人决定是否复核。
    _ng = int(len(gene_cols))
    _band = (("1K", 20.0, 50.0) if _ng <= 1500 else
             ("6K", 50.0, 100.0) if _ng <= 10000 else ("WTx", 100.0, 200.0))
    _removed = 1.0 - adata.n_obs / max(n0, 1)
    qc["panel_class"] = _band[0]
    qc["official_qc_band"] = [_band[1], _band[2]]
    qc["removal_share"] = round(float(_removed), 4)
    qc["threshold_in_official_band"] = bool(
        _band[1] <= float(eff["min_counts"]) <= _band[2])
    qc["removal_within_official_cap"] = bool(_removed <= 0.10)
    if not (qc["threshold_in_official_band"] and qc["removal_within_official_cap"]):
        print(f"[warn] 单细胞 QC 与官方建议档位有偏差：panel={_band[0]}，"
              f"min_counts={eff['min_counts']}（建议 {_band[1]:g}–{_band[2]:g}），"
              f"删除 {_removed * 100:.1f}%（建议 ≤10%）；结果里如实披露，"
              f"可用较低阈值做敏感性复核。", file=sys.stderr)
    if relaxed:
        qc["relaxed"] = relaxed

    # 空间坐标：保留全局像素坐标并换算为 µm，供空间邻域分析使用
    UM_PER_PX = 0.12028
    if "spatial" in adata.obsm and np.asarray(adata.obsm["spatial"]).ndim == 2:
        # canonical h5ad 自带 µm 坐标：直接用，不再按像素换算（换错单位会让
        # 空间邻域的邻域半径整体偏 8 倍，而且图上只看得出「聚得更紧」）。
        xy = np.asarray(adata.obsm["spatial"], dtype=np.float32)[:, :2]
        ok = np.isfinite(xy).all(axis=1)
        adata.obs["x_um"] = xy[:, 0]
        adata.obs["y_um"] = xy[:, 1]
        adata.obsm["spatial"] = np.where(ok[:, None], xy, np.nan)
        qc["spatial_coords"] = int(ok.sum())
        qc["spatial_source"] = "obsm"
        print(f"[info] 空间坐标（h5ad obsm）{int(ok.sum()):,} / {adata.n_obs:,} 个细胞")
    elif {"CenterX_global_px", "CenterY_global_px"} <= set(adata.obs.columns):
        x_um = pd.to_numeric(adata.obs["CenterX_global_px"], errors="coerce") * UM_PER_PX
        y_um = pd.to_numeric(adata.obs["CenterY_global_px"], errors="coerce") * UM_PER_PX
        adata.obs["x_um"] = x_um.astype(np.float32)
        adata.obs["y_um"] = y_um.astype(np.float32)
        ok = np.isfinite(x_um) & np.isfinite(y_um)
        coords = np.column_stack([adata.obs["x_um"].to_numpy(dtype=np.float32),
                                  adata.obs["y_um"].to_numpy(dtype=np.float32)])
        adata.obsm["spatial"] = np.where(ok.to_numpy()[:, None], coords, np.nan)
        qc["spatial_coords"] = int(ok.sum())
        print(f"[info] 空间坐标 {int(ok.sum()):,} / {adata.n_obs:,} 个细胞")
    else:
        qc["spatial_coords"] = 0
        print("[warn] metadata 缺少全局坐标列，跳过空间坐标", file=sys.stderr)

    # 归一化与降维
    # 原始 counts 单独留一层：下游样本间差异（de_between）的 pseudobulk 必须按
    # 原始计数求和（logCPM），不能拿 log 归一化后的 X 去"求和当 counts"。
    # 在 normalize 之前拷一份稀疏矩阵，1K 面板上内存开销可忽略。
    if "counts" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()
    _raw_counts = adata.layers["counts"]
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata
    # 大 panel（6K / WTA 18k）不能对全部基因做 scale：scale 会把稀疏矩阵稠密化，
    # 18,028 基因 × 10 万细胞 × 4 B ≈ 7 GB，加临时副本直接吃满内存。
    # 这里只对 HVG 子集降维，结果回写到全基因对象上（raw 与写出的 X 仍是全基因）。
    # 1K panel 不走这条分支，行为与以前逐位一致。
    hvg_info: dict = {}
    if args.n_hvg > 0 and adata.n_vars > args.hvg_min_vars:
        n_top = int(min(args.n_hvg, adata.n_vars - 1))
        sc.pp.highly_variable_genes(adata, n_top_genes=n_top)
        mask = adata.var["highly_variable"].to_numpy()
        red = adata[:, mask].copy()
        sc.pp.scale(red, max_value=10)
        hvg_info = {"n_top_requested": n_top, "n_selected": int(mask.sum()),
                    "n_vars_full": int(adata.n_vars)}
        print(f"[info] 大 panel：仅用 {int(mask.sum()):,} 个 HVG 做 PCA"
              f"（全基因 {adata.n_vars:,} 仍在 raw 与输出中）")
    else:
        red = adata
        sc.pp.scale(red, max_value=10)
        # 1K 面板（基因数 ≤ hvg_min_vars）或 n_hvg=0：如实记下「用了全部基因」，
        # 否则 qc_summary 里查不到 n_hvg 的口径（6K 全基因跑完像没记录）。
        hvg_info = {"mode": "all_genes",
                    "n_top_requested": int(args.n_hvg) if args.n_hvg > 0 else 0,
                    "n_selected": int(adata.n_vars),
                    "n_vars_full": int(adata.n_vars)}
    # arpack 要求 n_components < min(n_obs, n_vars)：细胞数不多时按实际上限收窄，
    # 否则「30 must be between 1 and min(...)=5」这种错会被当成流程 bug。
    n_comps = int(min(args.n_pcs, max(adata.n_obs - 1, 1), max(adata.n_vars - 1, 1)))
    if n_comps < 2:
        print(f"[error] 可用于降维的维度不足（{adata.n_obs} 细胞 / {adata.n_vars} 基因），"
              "请放宽质控阈值或检查数据", file=sys.stderr)
        return 3
    if n_comps != args.n_pcs:
        print(f"[warn] 细胞数只有 {adata.n_obs:,}，PCA 维数由 {args.n_pcs} 收窄为 {n_comps}",
              file=sys.stderr)
    sc.tl.pca(red, n_comps=n_comps, svd_solver="arpack")
    if red is not adata:
        # 降维结果回写到全基因对象：下游 neighbors/umap/leiden 都只用 X_pca
        adata.obsm["X_pca"] = red.obsm["X_pca"]
        adata.uns["pca"] = dict(red.uns.get("pca") or {})
        adata.uns["pca"]["basis"] = "HVG"
        adata.uns["pca"]["n_hvg"] = hvg_info.get("n_selected", 0)
        del red
    if hvg_info:
        qc["hvg"] = hvg_info          # qc_summary 里如实记下用了多少 HVG

    # umap 0.6 的 numba 函数要求 C 连续数组；pynndescent 返回的邻居数组可能是切片视图
    import umap.umap_ as _uu

    _orig_cms = _uu.compute_membership_strengths

    def _cms(rows, cols, vals, dists, *a, **k):
        return _orig_cms(np.ascontiguousarray(rows),
                         np.ascontiguousarray(cols),
                         np.ascontiguousarray(vals, dtype=np.float32),
                         np.ascontiguousarray(dists, dtype=np.float32), *a, **k)

    _uu.compute_membership_strengths = _cms

    emb_key, emb_label = "X_umap", "UMAP"
    k_nn = int(min(15, max(adata.n_obs - 1, 2)))
    try:
        _build_knn_graph(adata, n_neighbors=k_nn, n_pcs=n_comps)
        sc.tl.umap(adata, maxiter=UMAP_MAXITER,
                   negative_sample_rate=UMAP_NEG_RATE)
    except Exception as exc:  # 兜底：sklearn kNN 图 + PCA 二维投影
        print(f"[warn] neighbors/umap 失败，改用 sklearn 图: {type(exc).__name__}: {exc}")
        from sklearn.neighbors import kneighbors_graph
        G = kneighbors_graph(adata.obsm["X_pca"], k_nn, mode="connectivity", include_self=False)
        G = G.maximum(G.T).tocsr()
        adata.obsp["connectivities"] = G
        adata.uns["neighbors"] = {"params": {"method": "sklearn"},
                                  "connectivities_key": "connectivities"}
        adata.obsm["X_umap"] = np.ascontiguousarray(adata.obsm["X_pca"][:, :2])
        emb_label = "PC1 / PC2"

    if adata.n_obs >= 3:
        sc.tl.leiden(adata, resolution=args.resolution, key_added="leiden",
                     flavor="igraph", n_iterations=2)
    else:
        # 只有个位数细胞时 igraph/leiden 无从下手：直接并成一簇，
        # 让下游阶段至少能拿到一份可读的结果，而不是在聚类这里整体失败。
        adata.obs["leiden"] = pd.Categorical(["0"] * adata.n_obs)
    print(f"[info] leiden 簇数: {adata.obs['leiden'].nunique()}")

    # marker 打分注释
    # raw.to_adata() 会丢掉 layers：把归一化前留下的 counts 层补回来，
    # 供下游样本间差异（de_between）做真正的 pseudobulk。
    adata = adata.raw.to_adata()
    adata.layers["counts"] = _raw_counts
    from cosmx_reader import resolve_genes as _rg
    present = {k: list(_rg(v, adata.var_names).values()) for k, v in MARKERS.items()}
    present = {k: v for k, v in present.items() if v}
    for ct, genes in present.items():
        sc.tl.score_genes(adata, genes, score_name=f"score_{ct}", ctrl_size=50, n_bins=25)
    score_cols = [f"score_{ct}" for ct in present]
    S = adata.obs[score_cols].to_numpy()
    z = (S - S.mean(0)) / (S.std(0) + 1e-9)
    if z.shape[1] == 0 or z.size == 0:
        # No lineage marker matched this panel/species. Leave assignment to the
        # dedicated annotate stage instead of failing the whole clustering run.
        adata.obs["celltype"] = "Unassigned"
        adata.obs["lineage_margin"] = 0.0
    else:
        adata.obs["celltype"] = np.where(z.max(1) < 0.1, "Unassigned",
                                     np.array(list(present))[z.argmax(1)])
    # 簇级多数投票，得到更稳的标签
    majority = adata.obs.groupby("leiden", observed=True)["celltype"].agg(
        lambda s: s.value_counts().idxmax())
    adata.obs["celltype_cluster"] = adata.obs["leiden"].map(majority).astype("category")

    counts = adata.obs["celltype_cluster"].value_counts()
    print("[info] 簇级注释分布:")
    for k, v in counts.items():
        print(f"       {k:<24s} {v:>7,}  ({v / adata.n_obs * 100:5.1f}%)")

    draw_umap_overview(adata, emb_label, out)

    # 图 2：质控分布。原来只有三张 log 直方图，看不出「阈值卡在哪」，这里把
    # 真正生效的过滤阈值（而非再算一遍的 P1 分位数）画上去，两侧留出边距，
    # 免得阈值线正好压在坐标轴上。
    qc_specs = [
        ("total_counts", "Total counts per cell", PALETTE[0],
         float(eff["min_counts"]), "kept \u2265 {:,.0f}"),
        ("n_genes_by_counts", "Genes detected per cell", PALETTE[1],
         float(eff["min_genes"]), "kept \u2265 {:,.0f}"),
        ("pct_ctrl", "Negative-control fraction (%)", PALETTE[7],
         float(eff["max_pct_ctrl"]), "kept \u2264 {:,.1f}%"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.6))
    for ax, (col, ttl, colr, cut, lab) in zip(axes, qc_specs):
        v = adata.obs[col].to_numpy(float)
        v = v[np.isfinite(v)]
        ax.hist(v, bins=80, color=colr, linewidth=0)
        ax.set_yscale("log")
        ax.set_title(ttl)
        ax.set_ylabel("Cells")
        med = float(np.median(v))
        ax.axvline(cut, color=WARN, ls=(0, (4, 3)), lw=1.2,
                   label=lab.format(cut))
        ax.axvline(med, color=INK_2, ls=(0, (2, 3)), lw=1.0,
                   label=f"median = {med:,.0f}")
        span = float(v.max() - v.min()) or 1.0
        ax.set_xlim(min(float(v.min()), cut) - .04 * span,
                    max(float(v.max()), cut) + .04 * span)
        ax.legend(frameon=False, fontsize=7.5, labelcolor=INK_2,
                  loc="upper right")
    fig.tight_layout()
    _save(fig, out, "qc_distributions")
    plt.close(fig)

    counts.to_frame("n_cells").to_csv(out / "celltype_counts.csv")
    adata.write_h5ad(out / "adata_p1.h5ad", compression="gzip")

    prov = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "inputs": {p.name: {"size": p.stat().st_size, "md5": md5(p)} for p in inputs},
        "params": vars(args),
        "qc": qc,
        "n_clusters": int(adata.obs["leiden"].nunique()),
        "markers": present,
        "versions": {
            "python": platform.python_version(),
            "scanpy": sc.__version__,
            "anndata": ad.__version__,
            "numpy": np.__version__,
            "pandas": pd.__version__,
            **{
                pkg: _pkg_version(pkg) for pkg in
                ("scipy", "scikit-learn", "umap-learn", "leidenalg",
                 "igraph", "matplotlib")
                if _pkg_version(pkg) != "未安装"
            },
        },
    }
    with open(out / "provenance.json", "w", encoding="utf-8") as f:
        json.dump(prov, f, ensure_ascii=False, indent=2)
    with open(out / "qc_summary.json", "w", encoding="utf-8") as f:
        json.dump(qc, f, ensure_ascii=False, indent=2)

    print(f"[done] 输出目录 {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
