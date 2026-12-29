#!/usr/bin/env python3
"""低深度细胞根因分析。

回答三个问题：
  1) 它们集中在哪些 FOV / 样本 / 基因型？
  2) 是分割问题（面积小）、背景问题（负对照高）还是真实低 RNA 含量？
  3) 空间上是否聚集（组织边缘 / 特定区域）？

输入：CosMx 目录 + 第一轮 adata（含 leiden）+ FOVindexing.csv
"""
from __future__ import annotations

import argparse
import glob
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


from cosmx_reader import find_one, find_fov_index


def gini(x):
    x = np.sort(np.asarray(x, float))
    n = len(x)
    if n == 0 or x.sum() == 0:
        return 0.0
    return float((2 * np.arange(1, n + 1) - n - 1).dot(x) / (n * x.sum()))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--p1", required=True)
    ap.add_argument("--out", default="runs/rootcause")
    ap.add_argument("--low-cluster", default="2")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    root = Path(args.dir).resolve()

    meta_p = find_one(root, "metadata_file.csv")
    meta = pd.read_csv(meta_p, low_memory=False)
    meta.columns = [c.strip().lstrip("\ufeff") for c in meta.columns]

    p1 = sc.read_h5ad(args.p1)
    cid = "cell_ID" if "cell_ID" in meta.columns else "cell_id"
    key_m = meta["fov"].astype(str) + "_" + meta[cid].astype(str)
    key_a = p1.obs["fov"].astype(str) + "_" + p1.obs["cell_ID"].astype(str)
    lab = pd.Series(p1.obs["leiden"].astype(str).to_numpy(), index=key_a.to_numpy())
    meta["leiden"] = key_m.map(lab).astype(str)
    meta["is_low"] = meta["leiden"] == args.low_cluster
    meta["key"] = key_m.to_numpy()

    print(f"[info] 细胞 {len(meta):,}，低深度簇({args.low_cluster}) {int(meta['is_low'].sum()):,}")

    # ---------- 1. 低深度簇 vs 其余细胞的画像
    num_cols = [c for c in ["nCount_RNA", "nFeature_RNA", "Area", "AspectRatio",
                            "nCount_negprobes", "nCount_falsecode",
                            "Mean.DAPI", "Max.DAPI", "Mean.PanCK", "Max.PanCK",
                            "Mean.CD45", "Max.CD45", "Mean.G", "Max.G"] if c in meta.columns]
    prof = meta.groupby("is_low")[num_cols].median().T
    prof.columns = ["other", "low_cluster"]
    prof["ratio_low_over_other"] = (prof["low_cluster"] / prof["other"].replace(0, np.nan)).round(3)
    prof.to_csv(out / "profile_low_vs_other.csv")
    print("\n[info] 中位数对比（低深度簇 / 其余）:")
    print(prof.head(12).to_string())

    # ---------- 2. FOV 级别
    fov = meta.groupby("fov").agg(
        n_cells=("is_low", "size"),
        n_low=("is_low", "sum"),
        med_counts=("nCount_RNA", "median"),
        med_area=("Area", "median"),
        med_neg=("nCount_negprobes", "median"),
        med_false=("nCount_falsecode", "median"),
        med_dapi=("Mean.DAPI", "median") if "Mean.DAPI" in meta else ("nCount_RNA", "median"),
        med_panck=("Mean.PanCK", "median") if "Mean.PanCK" in meta else ("nCount_RNA", "median"),
    )
    fov["low_frac"] = fov["n_low"] / fov["n_cells"]
    fov = fov.reset_index()

    idx_p = find_fov_index(root)
    if idx_p:
        fidx = pd.read_csv(idx_p, encoding="utf-8-sig")
        fidx.columns = [c.strip().lstrip("\ufeff") for c in fidx.columns]
        fcol = "FOV" if "FOV" in fidx.columns else "fov"
        fidx[fcol] = pd.to_numeric(fidx[fcol], errors="coerce")
        fov = fov.merge(fidx, left_on="fov", right_on=fcol, how="left")
    fov.to_csv(out / "fov_lowdepth.csv", index=False)

    # ---------- 3. 按样本/基因型归因
    group_cols = [c for c in ["Genotype", "FFPE ID", "Sample position"] if c in fov.columns]
    if group_cols:
        agg = fov.groupby(group_cols, dropna=False).agg(
            n_fov=("fov", "size"), n_cells=("n_cells", "sum"),
            low_cells=("n_low", "sum"),
            low_frac=("low_frac", "mean"),
            med_counts=("med_counts", "median")).round(4)
        agg["low_frac_weighted"] = (agg["low_cells"] / agg["n_cells"]).round(4)
        agg.to_csv(out / "by_sample_genotype.csv")
        print("\n[info] 按样本/基因型:")
        print(agg.to_string())

    # ---------- 4. 机制判断
    low = meta[meta["is_low"]]
    oth = meta[~meta["is_low"]]
    checks = {}
    if "nCount_negprobes" in meta:
        checks["negprobe_ratio_low"] = float(low["nCount_negprobes"].sum() / low["nCount_RNA"].sum())
        checks["negprobe_ratio_other"] = float(oth["nCount_negprobes"].sum() / oth["nCount_RNA"].sum())
    if "nCount_falsecode" in meta:
        checks["falsecode_ratio_low"] = float(low["nCount_falsecode"].sum() / low["nCount_RNA"].sum())
        checks["falsecode_ratio_other"] = float(oth["nCount_falsecode"].sum() / oth["nCount_RNA"].sum())
    if "Area" in meta:
        checks["area_median_low"] = float(low["Area"].median())
        checks["area_median_other"] = float(oth["Area"].median())
    checks["low_frac_fov_gini"] = gini(fov["low_frac"])
    checks["n_fov"] = int(len(fov))
    checks["n_fov_gt50pct_low"] = int((fov["low_frac"] > 0.5).sum())
    checks["n_fov_lt5pct_low"] = int((fov["low_frac"] < 0.05).sum())
    for c in ["med_counts", "med_area", "med_neg", "med_false", "med_dapi", "med_panck"]:
        if c in fov:
            checks[f"corr_lowfrac_{c}"] = float(fov["low_frac"].corr(fov[c]))

    print("\n[info] 机制诊断:")
    for k, v in checks.items():
        print(f"       {k:<28s} {v:+.4f}" if isinstance(v, float) else f"       {k:<28s} {v}")

    with open(out / "rootcause_summary.json", "w", encoding="utf-8") as f:
        json.dump(checks, f, ensure_ascii=False, indent=2)

    # ---------- 5. 图
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4), dpi=140)
    axes[0].hist(fov["low_frac"] * 100, bins=30)
    axes[0].set_xlabel("low-depth cells per FOV (%)")
    axes[0].set_title(f"FOV distribution (Gini={checks['low_frac_fov_gini']:.2f})")

    cc = "Genotype" if "Genotype" in fov else None
    if cc:
        for g, s in fov.groupby(cc, dropna=False):
            axes[1].hist(s["low_frac"] * 100, bins=20, alpha=0.6, label=str(g))
        axes[1].legend(fontsize=8)
    axes[1].set_xlabel("low-depth cells per FOV (%)")
    axes[1].set_title("By genotype")

    if "med_dapi" in fov:
        axes[2].scatter(fov["med_dapi"], fov["low_frac"] * 100, s=14, alpha=0.7)
        axes[2].set_xlabel("FOV median Mean.DAPI")
        axes[2].set_ylabel("low-depth fraction (%)")
        axes[2].set_title(f"DAPI vs low-depth\nr={checks.get('corr_lowfrac_med_dapi', 0):+.2f}")
    fig.tight_layout()
    _save(fig, out, "rootcause_overview")
    plt.close(fig)

    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
