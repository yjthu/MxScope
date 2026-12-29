#!/usr/bin/env python3
"""CosMx 双细胞检测（Scrublet），并映射到已有 Leiden 簇。

背景：cluster 4（50,258 细胞）同时表达上皮与浆细胞 marker，Epi/Plasma 得分差仅 0.04，
高度怀疑双细胞或 ambient RNA。本脚本给出每个簇的双细胞比例，作为后续处理的依据。

用法:
  python cosmx_doublets.py --dir data/raw/mouse_colon_cosmx \
      --p1 runs/p1_mouse_colon/adata_p1.h5ad --out runs/doublets
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
_setup()


from cosmx_reader import build_anndata


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--p1", required=True, help="第一轮 adata（提供 leiden 标签）")
    ap.add_argument("--out", default="runs/doublets")
    ap.add_argument("--rate", type=float, default=0.06, help="预期双细胞率")
    ap.add_argument("--subsample", type=int, default=0, help=">0 时随机抽样，控制耗时")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    adata, rep = build_anndata(Path(args.dir).resolve())
    print(f"[info] 原始矩阵 {adata.shape[0]:,} × {adata.shape[1]:,}")
    if args.subsample and adata.n_obs > args.subsample:
        rng = np.random.default_rng(0)
        keep = rng.choice(adata.n_obs, args.subsample, replace=False)
        adata = adata[np.sort(keep)].copy()
        print(f"[info] 抽样至 {adata.n_obs:,} 细胞")

    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=min(1000, adata.n_vars))
    sc.tl.pca(adata, n_comps=30, mask_var="highly_variable")
    print("[info] 运行 Scrublet …")
    sc.pp.scrublet(adata, expected_doublet_rate=args.rate, random_state=0,
                   n_prin_comps=30)
    print(f"[info] 预测双细胞 {int(adata.obs['predicted_doublet'].sum()):,} "
          f"({adata.obs['predicted_doublet'].mean() * 100:.2f}%)")

    # 映射 leiden
    p1 = sc.read_h5ad(args.p1)
    k1 = (p1.obs["fov"].astype(str) + "_" + p1.obs["cell_ID"].astype(str)).to_numpy()
    leiden = pd.Series(p1.obs["leiden"].astype(str).to_numpy(), index=k1)
    ctype = pd.Series(p1.obs["celltype"].astype(str).to_numpy(), index=k1)

    obs = adata.obs.copy()
    obs["leiden"] = obs.index.map(leiden)
    obs["celltype"] = obs.index.map(ctype)

    per_cluster = obs.groupby("leiden", observed=True).agg(
        n=("doublet_score", "size"),
        doublet_rate=("predicted_doublet", "mean"),
        median_score=("doublet_score", "median"),
    ).sort_index(key=lambda s: s.astype(int))
    per_cluster["doublet_rate"] = per_cluster["doublet_rate"].round(4)
    per_cluster.to_csv(out / "doublet_by_cluster.csv")

    per_type = obs.groupby("celltype", observed=True).agg(
        n=("doublet_score", "size"),
        doublet_rate=("predicted_doublet", "mean")).round(4)
    per_type.to_csv(out / "doublet_by_celltype.csv")

    print("[info] 各簇双细胞率:")
    for g, row in per_cluster.iterrows():
        print(f"       {g:>3}  n={int(row['n']):>7,}  rate={row['doublet_rate'] * 100:5.2f}%  "
              f"median_score={row['median_score']:.3f}")

    summary = {
        "n_cells": int(adata.n_obs),
        "expected_rate": args.rate,
        "predicted_doublets": int(adata.obs["predicted_doublet"].sum()),
        "predicted_fraction": float(adata.obs["predicted_doublet"].mean()),
        "threshold": float(adata.uns["scrublet"].get("threshold", np.nan)),
        "by_cluster": per_cluster.reset_index().to_dict(orient="records"),
        "by_celltype": per_type.reset_index().to_dict(orient="records"),
    }
    with open(out / "doublet_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), dpi=140)
    axes[0].hist(obs["doublet_score"], bins=80)
    axes[0].axvline(summary["threshold"], color="crimson", lw=1, ls="--")
    axes[0].set_title("Doublet score distribution")
    axes[0].set_xlabel("score")
    order = per_cluster.index.astype(int).astype(str)
    axes[1].bar(order.astype(str), per_cluster["doublet_rate"].to_numpy() * 100)
    axes[1].set_title("Doublet rate by cluster (%)")
    axes[1].set_xlabel("Leiden cluster")
    fig.tight_layout()
    _save(fig, out, "doublet_overview")
    plt.close(fig)

    obs[["leiden", "celltype", "doublet_score", "predicted_doublet"]].to_csv(
        out / "doublet_per_cell.csv.gz", compression="gzip")
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
