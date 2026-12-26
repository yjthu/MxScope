#!/usr/bin/env python3
"""参数稳定性网格：min_counts × Leiden resolution。

目的不是产出"更好的注释"，而是回答"哪些构成结论对参数稳健"。

做法：
  - 只读一次 exprMat，构建完整 AnnData
  - 每个参数组合只做：子集 → 归一化 → scale → PCA → kNN → Leiden → 簇级打分
  - 不做 UMAP、不做单细胞打分、不做零模型（与稳健性无关，纯耗时）
  - 类型空间冻结为「当前注释口径的谱系表」：按 --species/--tissue 取
    tissue_markers.lineages_for（与 cosmx_annotate 一致，脑组织含 Astrocyte/
    Oligodendrocyte/OPC/Neuron 等）；--types 可再收窄；跨设置同一套谱系可比

输出：
  stability_long.csv      每个设置 × 谱系的占比
  stability_summary.csv   每个谱系的中位数、极差、跨设置一致数
  stability_grid.png      热图
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

# 兼容层（与 cosmx_p1_pipeline.py 一致）
from scipy.sparse import csr_array, csc_array

for _cls in (csr_array, csc_array):
    if not hasattr(_cls, "getnnz"):
        def _getnnz(self, axis=None):
            return self.nnz if axis is None else self._getnnz(axis=axis)
        _cls.getnnz = _getnnz

import umap.umap_ as _uu

_orig_cms = _uu.compute_membership_strengths

def _cms(rows, cols, vals, dists, *a, **k):
    return _orig_cms(np.ascontiguousarray(rows), np.ascontiguousarray(cols),
                     np.ascontiguousarray(vals, dtype=np.float32),
                     np.ascontiguousarray(dists, dtype=np.float32), *a, **k)

_uu.compute_membership_strengths = _cms

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
from plotstyle import INK, WARM_NAME  # noqa: E402
_setup()


from cosmx_reader import build_anndata, resolve_genes
from cosmx_annotate import LINEAGES, mark_usable

# 默认类型空间：通用八谱系。实际口径按 --species/--tissue 取组织特异表
# （与 cosmx_annotate 同一函数），旧版写死的 5 类已不能代表当前口径
# （会漏掉 Endothelial/T_NK/B 以及脑组织的 Astrocyte/Oligodendrocyte/OPC/Neuron）。
DEFAULT_TYPES = list(LINEAGES.keys())

# 与 cosmx_annotate 的 --min-marker-expr 默认值一致（log-normalized 簇均表达）
MIN_MARKER_EXPR = 1.0


def annotate_once(adata, resolution, types, min_margin=0.25, n_pcs=30,
                  lineages=None, n_hvg=2000, hvg_min_vars=3000):
    table = lineages if lineages is not None else LINEAGES
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.layers["lognorm"] = adata.X.copy()   # 保留 log 数据，供后面算簇均值

    # 与 cosmx_p1_pipeline 同一口径：大 panel（基因数 > hvg_min_vars）只对
    # n_hvg 个高变基因做 scale/PCA，避免全基因稠密化（也是耗时主因）；
    # 1K panel 或 n_hvg=0 走全基因路径。
    if n_hvg > 0 and adata.n_vars > hvg_min_vars:
        n_top = int(min(n_hvg, adata.n_vars - 1))
        sc.pp.highly_variable_genes(adata, n_top_genes=n_top)
        mask = adata.var["highly_variable"].to_numpy()
        red = adata[:, mask].copy()
        sc.pp.scale(red, max_value=10)
    else:
        red = adata
        sc.pp.scale(red, max_value=10)
    n_comps = int(min(n_pcs, max(adata.n_obs - 1, 1), max(adata.n_vars - 1, 1)))
    if n_comps < 2:
        raise ValueError(f"可用于降维的维度不足（{adata.n_obs} 细胞 / {adata.n_vars} 基因）")
    sc.tl.pca(red, n_comps=n_comps, svd_solver="arpack")
    if red is not adata:
        adata.obsm["X_pca"] = red.obsm["X_pca"]
        del red
    sc.pp.neighbors(adata, n_neighbors=int(min(15, max(adata.n_obs - 1, 2))),
                    n_pcs=n_comps)
    sc.tl.leiden(adata, resolution=resolution, key_added="leiden",
                 flavor="igraph", n_iterations=2)

    groups = sorted(adata.obs["leiden"].astype(str).unique(),
                    key=lambda x: int(x) if x.isdigit() else x)
    # 与 cosmx_annotate 同一口径：簇均表达 + 簇检出率两条判据（mark_usable），
    # 不能只看绝对均值——低深度 panel 的免疫 marker 均值低但簇间检出率对比强，
    # 只按绝对值会整类判成不可用，网格就会凭空出现「占比 0↔8%」的假不稳定。
    L = adata.layers["lognorm"]
    mean_rows, det_rows = {}, {}
    for g in groups:
        mask = (adata.obs["leiden"].astype(str) == g).to_numpy()
        sub = L[mask]
        mean_rows[g] = np.asarray(sub.mean(axis=0)).ravel()
        det_rows[g] = np.asarray((sub > 0).mean(axis=0)).ravel()
    means = pd.DataFrame(mean_rows, index=adata.var_names).T
    det = pd.DataFrame(det_rows, index=adata.var_names).T

    rel = means.div(means.mean(axis=1).replace(0, np.nan), axis=0)
    z = (rel - rel.mean(0)) / (rel.std(0) + 1e-9)

    max_expr = means.max(axis=0)
    score = {}
    for ct in types:
        present = list(resolve_genes(table[ct], adata.var_names).values())
        usable, _info = mark_usable(present, max_expr, det, MIN_MARKER_EXPR,
                                    0.05, 3.0)
        if len(usable) >= 2:
            score[ct] = z[usable].mean(axis=1)
    if not score:
        raise ValueError("网格谱系没有可判定类别（marker 全不可用）")
    score = pd.DataFrame(score)
    arr = score.to_numpy()
    order = np.argsort(-arr, axis=1)
    idx = np.arange(len(arr))
    top2 = (arr[idx, order[:, 1]] if arr.shape[1] >= 2 else np.zeros(len(arr)))
    margin = arr[idx, order[:, 0]] - top2
    n_valid = np.sum(~np.isnan(arr), axis=1)
    label = np.where((margin < min_margin) | (n_valid < 2), "Unresolved",
                     score.columns.to_numpy()[order[:, 0]])

    n = adata.obs.groupby("leiden", observed=True).size().reindex(score.index).to_numpy()
    return pd.DataFrame({"leiden": score.index, "label": label, "n": n}), int(adata.obs["leiden"].nunique())


def load_joint(path: str, max_cells: int, sample_key: str = "") -> tuple:
    """读联合对象，按样本分层抽样，返回 (AnnData, 元信息)。

    为什么需要它：整合模式下主对象是 ``integration/adata_integrated.h5ad``，
    而网格原本只认厂商目录（``build_anndata(dir)``）。把文件当目录传进去会直接
    抛 NotADirectoryError——参数说明写着「整合模式下也跑」，一开就崩。

    抽样是必须的：网格每个参数组合都要重做归一化 → PCA → 邻接 → Leiden，
    全量联合对象（两个样本近十万细胞）×9 组会把一次判定拖到半小时以上。
    按样本分层保证每个样本都出现在子集里，否则「两样本是否一致」这件事测不出来。

    联合对象不含负对照基因（reader 就把它们拆出去了），所以 ``pct_ctrl`` 记 0，
    网格里那条 ``pct_ctrl <= 5`` 过滤等于不生效——这一点写进 meta，报告要说明。
    """
    import anndata as ad
    from scipy import sparse

    a = ad.read_h5ad(path, backed="r")
    n = int(a.n_obs)
    obs_cols = list(a.obs.columns)
    key = ""
    for cand in (sample_key, "sample_id", "sample", "dataset_id", "dataset", "batch"):
        if cand and cand in obs_cols:
            key = cand
            break
    rng = np.random.default_rng(0)
    idx = np.arange(n)
    if max_cells and n > max_cells:
        if key:
            # 分层：每个样本按自身占比分名额，至少 200 个细胞，避免小样本被抽空
            sid = a.obs[key].astype(str).to_numpy()
            picks = []
            for s in pd.unique(sid):
                pos = np.flatnonzero(sid == s)
                k = max(200, int(round(len(pos) / n * max_cells)))
                picks.append(rng.choice(pos, size=min(k, len(pos)), replace=False))
            idx = np.sort(np.concatenate(picks))
        else:
            idx = np.sort(rng.choice(n, size=max_cells, replace=False))
    sub = a[idx].to_memory()
    a.file.close()

    X = sub.layers["counts"] if "counts" in sub.layers else sub.X
    X = sparse.csr_matrix(X)
    adata = ad.AnnData(X=X, obs=sub.obs.copy(),
                       var=pd.DataFrame(index=sub.var_names.copy()))
    has_ctrl = "n_ctrl" in sub.obs.columns
    if key:
        info = {
            "scope": "joint",
            "source": str(path),
            "n_total": n,
            "n_subsampled": int(adata.n_obs),
            "sample_key": key,
            "samples": sorted(pd.unique(sub.obs[key].astype(str))),
            "negative_controls": "present" if has_ctrl else "absent",
            "note": ("联合对象通常不含负对照基因，pct_ctrl 记为 0（该条过滤不生效）；"
                     "网格按样本分层抽样，评估的是联合聚类的参数稳健性"),
        }
    else:
        # 单样本 p1 对象（如 --h5ad p1/adata_p1.h5ad）：没有样本列时按随机抽样，
        # 谱系口径同样走 tissue/species 表；不要把它标成「联合对象」误导读者。
        info = {
            "scope": "sample_h5ad",
            "source": str(path),
            "n_total": n,
            "n_subsampled": int(adata.n_obs),
            "sample_key": "",
            "samples": [],
            "negative_controls": "present" if has_ctrl else "absent",
            "note": ("单样本表达对象（p1/p1 对象）上评估参数稳健性；"
                     "按 max_cells 随机抽样以控制耗时" if n > int(adata.n_obs)
                     else "单样本表达对象（p1 对象）上评估参数稳健性"),
        }
    return adata, info


def main() -> int:
    ap = argparse.ArgumentParser()
    # --dir 与 --h5ad 二选一：厂商目录，或整合后的联合对象
    ap.add_argument("--dir", default="")
    ap.add_argument("--h5ad", default="")
    ap.add_argument("--max-cells", type=int, default=40000,
                    help="读联合对象时的抽样上限（按样本分层），0 表示不抽样")
    ap.add_argument("--sample-key", default="",
                    help="联合对象里的样本列，留空自动找 sample_id/dataset_id/batch")
    ap.add_argument("--out", default="runs/stability")
    ap.add_argument("--min-counts", default="50,90,130")
    ap.add_argument("--resolutions", default="0.6,0.8,1.0")
    ap.add_argument("--min-margin", type=float, default=0.25)
    ap.add_argument("--n-pcs", default="30")
    ap.add_argument("--tissue", default="",
                    help="组织（如 brain/lung/breast）：与注释阶段取同一张 marker 表")
    ap.add_argument("--species", default="",
                    help="物种 human/mouse：决定基因名大小写与组织特异谱系")
    ap.add_argument("--types", default="",
                    help="可选：逗号分隔的谱系白名单（对应 annotate.frozen_types）")
    ap.add_argument("--n-hvg", type=int, default=2000,
                    help="大 panel 参与 PCA 的高变基因数（与 cluster.n_hvg 对齐；0=全基因）")
    ap.add_argument("--hvg-min-vars", type=int, default=3000,
                    help="基因数超过此值才启用 HVG（1K panel 不受影响）")
    args = ap.parse_args()

    if not args.dir and not args.h5ad:
        ap.error("--dir 与 --h5ad 必须给一个")

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    mcs = [int(float(x)) for x in args.min_counts.split(",")]

    species = str(args.species or "").strip().lower()
    if species not in ("human", "mouse"):
        species = ""
    try:
        import tissue_markers as _tm  # 与注释阶段同一份组织/物种谱系表
    except Exception:  # noqa: BLE001 - 缺模块时退回通用表
        _tm = None
    if _tm is not None and species:
        lineage_table = _tm.lineages_for(species, args.tissue)
        lineage_source = f"tissue_markers:{species}:{args.tissue or 'generic'}"
    else:
        lineage_table = LINEAGES
        lineage_source = "cosmx_annotate.LINEAGES(generic)"
    if args.types:
        wanted = [x.strip() for x in args.types.split(",") if x.strip()]
        type_list = [x for x in wanted if x in lineage_table]
        lineage_source += "+types_filter"
    else:
        type_list = list(lineage_table.keys())
    print(f"[info] 谱系口径 {len(type_list)} 类（{lineage_source}）："
          + ", ".join(type_list))
    ress = [float(x) for x in args.resolutions.split(",")]
    pcss = [int(float(x)) for x in args.n_pcs.split(",")]

    if args.h5ad:
        adata, rep = load_joint(args.h5ad, args.max_cells, args.sample_key)
        print(f"[info] 联合对象 {rep['n_total']:,} 细胞 → 抽样 "
              f"{rep['n_subsampled']:,}"
              + (f"（样本 {'、'.join(rep['samples'])}）" if rep["samples"] else ""))
    else:
        adata, rep = build_anndata(Path(args.dir).resolve())
        rep = {"scope": "sample", "source": str(Path(args.dir).resolve()),
               "n_total": int(adata.n_obs), "n_subsampled": int(adata.n_obs),
               "um_per_px": rep.get("um_per_px")}
    tot = np.asarray(adata.X.sum(axis=1)).ravel()
    ngen = np.asarray((adata.X > 0).sum(axis=1)).ravel()
    adata.obs["total_counts"] = tot
    adata.obs["n_genes_by_counts"] = ngen
    n_ctrl = (adata.obs["n_ctrl"].to_numpy() if "n_ctrl" in adata.obs
              else np.zeros(len(tot)))
    adata.obs["pct_ctrl"] = 100.0 * n_ctrl / np.maximum(tot, 1)
    print(f"[info] 全量 {adata.n_obs:,} 细胞；网格 {len(mcs)}×{len(ress)}")

    long_rows = []
    for mc, res, n_pc in itertools.product(mcs, ress, pcss):
        keep = ((adata.obs["n_genes_by_counts"].to_numpy() >= 20)
                & (adata.obs["pct_ctrl"].to_numpy() <= 5.0)
                & (adata.obs["total_counts"].to_numpy() >= mc))
        sub = adata[keep].copy()
        cl, nclu = annotate_once(sub, res, type_list, args.min_margin, n_pc,
                                 lineages=lineage_table, n_hvg=args.n_hvg,
                                 hvg_min_vars=args.hvg_min_vars)
        total = cl["n"].sum()
        comp = cl.groupby("label")["n"].sum()
        print(f"[setting] mc={mc:<4} res={res:<4} pcs={n_pc:<3} cells={total:>7,} clusters={nclu:>2}  "
              + "  ".join(f"{k}={v / total * 100:.1f}%" for k, v in comp.items()))
        for t in type_list + ["Unresolved"]:
            long_rows.append({"min_counts": mc, "resolution": res, "n_pcs": n_pc, "lineage": t,
                              "n": int(comp.get(t, 0)), "pct": float(comp.get(t, 0) / total * 100),
                              "total_cells": int(total), "n_clusters": nclu})
        del sub

    long = pd.DataFrame(long_rows)
    long.to_csv(out / "stability_long.csv", index=False)

    summ = []
    for t in type_list + ["Unresolved"]:
        v = long[long.lineage == t]["pct"]
        summ.append({"lineage": t, "median": round(float(v.median()), 1),
                     "min": round(float(v.min()), 1), "max": round(float(v.max()), 1),
                     "range": round(float(v.max() - v.min()), 1)})
    summ = pd.DataFrame(summ).sort_values("median", ascending=False)
    summ["verdict"] = np.where(summ["range"] < 5, "robust",
                               np.where(summ["range"] <= 15, "sensitive", "unstable"))
    summ.to_csv(out / "stability_summary.csv", index=False)

    print("\n===== 稳健性 =====")
    print(summ.to_string(index=False))

    pivot = long.pivot_table(index="lineage", columns=["min_counts", "resolution", "n_pcs"], values="pct")
    fig, ax = plt.subplots(figsize=(9, 4.6))
    im = ax.imshow(pivot.to_numpy(), aspect="auto", cmap=WARM_NAME)
    ax.set_xticks(range(len(pivot.columns)))
    ax.set_xticklabels([f"mc{c}/r{r}/p{p}" for c, r, p in pivot.columns],
                       fontsize=7.5, rotation=45, ha="right")
    ax.set_yticks(range(len(pivot.index)))
    ax.set_yticklabels(pivot.index, fontsize=8.5)
    # 数值压在深色格上时要翻成白字，否则读不出来
    vmax = float(np.nanmax(pivot.to_numpy())) or 1.0
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            v = float(pivot.to_numpy()[i, j])
            ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=7.5,
                    color="white" if v > 0.62 * vmax else INK)
    ax.set_xticks(np.arange(-.5, pivot.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-.5, pivot.shape[0], 1), minor=True)
    ax.grid(which="minor", color="white", lw=1.4)
    ax.tick_params(which="minor", length=0)
    ax.grid(which="major", visible=False)
    cb = fig.colorbar(im, label="share of cells (%)", pad=.02)
    cb.outline.set_visible(False)
    ax.set_title("Composition across parameter grid")
    fig.tight_layout()
    _save(fig, out, "stability_grid")
    plt.close(fig)

    with open(out / "stability_meta.json", "w", encoding="utf-8") as f:
        json.dump({"dir": args.dir or args.h5ad, "h5ad": args.h5ad,
                   "min_counts": mcs, "resolutions": ress, "n_pcs": pcss,
                   "frozen_types": type_list, "min_margin": args.min_margin,
                   "lineage_source": lineage_source, "tissue": args.tissue,
                   "species": species, "n_hvg": args.n_hvg,
                   "hvg_min_vars": args.hvg_min_vars,
                   "um_per_px": rep.get("um_per_px"),
                   # 评估对象是「厂商目录的单样本」还是「整合后的联合对象」
                   "scope": rep.get("scope", "sample"),
                   "source": rep.get("source", args.dir),
                   "n_total": rep.get("n_total"),
                   "n_subsampled": rep.get("n_subsampled"),
                   "samples": rep.get("samples", []),
                   "negative_controls": rep.get("negative_controls", "present"),
                   "scope_note": rep.get("note", "")},
                  f, ensure_ascii=False, indent=2)
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
