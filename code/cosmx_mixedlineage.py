#!/usr/bin/env python3
"""混合谱系代理指标（doublet proxy）。

不用 Scrublet：在 12 万细胞上单线程超过 18 分钟，不适合放进流水线。
改用已算好的单细胞谱系分数：若两个不同谱系的 z 分数同时偏高，则该细胞疑似
双细胞或 ambient 污染。

注意：这是**代理指标**，不是 Scrublet 的正式判定；用于排序与筛查，不能直接当
双细胞计数写进方法学。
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



def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--out", default="runs/mixedlineage")
    ap.add_argument("--z-threshold", type=float, default=1.0)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(args.h5ad)
    cols = [c for c in adata.obs.columns if c.startswith("score_")]
    if len(cols) < 2:
        print(f"[error] 缺少谱系分数列（找到 {len(cols)} 个）")
        return 2
    print(f"[info] 使用 {len(cols)} 个谱系分数: {[c[6:] for c in cols]}")

    S = adata.obs[cols].to_numpy(dtype=float)
    z = (S - S.mean(0)) / (S.std(0) + 1e-9)
    top2_idx = np.argsort(-z, axis=1)[:, :2]
    idx = np.arange(len(z))
    t1 = z[idx, top2_idx[:, 0]]
    t2 = z[idx, top2_idx[:, 1]]
    mixed = (t1 >= args.z_threshold) & (t2 >= args.z_threshold)

    adata.obs["mixed_second_lineage_z"] = t2
    adata.obs["mixed_lineage_suspect"] = mixed

    per_cluster = adata.obs.groupby("leiden", observed=True).agg(
        n=("mixed_lineage_suspect", "size"),
        mixed_frac=("mixed_lineage_suspect", "mean"),
        median_second_z=("mixed_second_lineage_z", "median"),
    ).round(4).sort_index(key=lambda s: s.astype(int))
    per_cluster.to_csv(out / "mixed_by_cluster.csv")

    per_type = adata.obs.groupby("celltype", observed=True).agg(
        n=("mixed_lineage_suspect", "size"),
        mixed_frac=("mixed_lineage_suspect", "mean")).round(4)
    per_type.to_csv(out / "mixed_by_celltype.csv")

    overall = float(mixed.mean())
    print(f"[info] 全体可疑比例 {overall * 100:.2f}%")
    print("[info] 各簇:")
    for g, r in per_cluster.iterrows():
        print(f"       {g:>3}  n={int(r['n']):>7,}  mixed={r['mixed_frac'] * 100:5.2f}%  "
              f"median_2nd_z={r['median_second_z']:.2f}")

    summary = {
        "method": "co-expression proxy on lineage z-scores (NOT Scrublet)",
        "z_threshold": args.z_threshold,
        "overall_fraction": overall,
        "by_cluster": per_cluster.reset_index().to_dict(orient="records"),
        "by_celltype": per_type.reset_index().to_dict(orient="records"),
    }
    with open(out / "mixed_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    fig, ax = plt.subplots(figsize=(8.5, 4.2), dpi=140)
    ax.bar(per_cluster.index.astype(str), per_cluster["mixed_frac"].to_numpy() * 100)
    ax.set_xlabel("Leiden cluster")
    ax.set_ylabel("suspect mixed-lineage cells (%)")
    ax.set_title(f"Mixed-lineage proxy (z>= {args.z_threshold} on top-2 lineages)")
    fig.tight_layout()
    _save(fig, out, "mixed_by_cluster")
    plt.close(fig)

    adata.obs[["leiden", "celltype", "mixed_lineage_suspect"]].to_csv(
        out / "mixed_per_cell.csv.gz", compression="gzip")
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
