#!/usr/bin/env python3
"""提取三个新闸门的原始指标，用于阈值标定。

输出每个数据集的：
  neg_median / neg_max / neg_ratio
  area_ratio_median / area_ratio_max / area_ratio_fold
  amb_median / amb_max / amb_fold
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from cosmx_reader import build_anndata, find_one
from cosmx_annotate import LINEAGES


def metrics(root: Path) -> dict:
    adata, _ = build_anndata(root)
    total = np.asarray(adata.X.sum(axis=1)).ravel()
    fov = adata.obs["fov"].to_numpy()

    neg = adata.obs["n_ctrl"].to_numpy(float) if "n_ctrl" in adata.obs else np.zeros(len(adata))
    nr = pd.DataFrame({"fov": fov, "neg": neg, "cnt": total}).groupby("fov").sum()
    nrat = nr["neg"] / np.maximum(nr["cnt"], 1)

    meta_p = find_one(root, "metadata_file.csv")
    meta = pd.read_csv(meta_p, low_memory=False)
    cid = "cell_ID" if "cell_ID" in meta.columns else "cell_id"
    mk = meta["fov"].astype(str) + "_" + meta[cid].astype(str)
    ak = adata.obs["fov"].astype(str) + "_" + adata.obs["cell_ID"].astype(str)
    area = pd.Series(pd.to_numeric(meta["Area"], errors="coerce").to_numpy(),
                     index=mk.to_numpy()).reindex(ak.to_numpy()).to_numpy(float)
    ar = pd.DataFrame({"fov": fov, "area": area, "cnt": np.maximum(total, 1)}).groupby("fov").sum()
    arat = ar["area"] / ar["cnt"]

    lookup = {str(g).upper(): g for g in adata.var_names}
    S = np.zeros((adata.n_obs, len(LINEAGES)))
    for j, (ct, genes) in enumerate(LINEAGES.items()):
        idx = [adata.var_names.get_loc(lookup[g.upper()]) for g in genes if g.upper() in lookup]
        if idx:
            S[:, j] = np.asarray(adata.X[:, idx].sum(axis=1)).ravel()
    Z = (S - S.mean(0)) / (S.std(0) + 1e-9)
    top2 = np.sort(Z, axis=1)[:, -2:]
    amb = ((top2[:, 0] > 1.0) & (top2[:, 1] > 1.0)).astype(float)
    af = pd.DataFrame({"fov": fov, "amb": amb}).groupby("fov")["amb"].mean()

    def trio(s, fold_cut=2.0):
        med, mx = float(s.median()), float(s.max())
        frac = float((s > fold_cut * max(med, 1e-6)).mean()) if len(s) else 0.0
        return {"median": round(med, 4), "max": round(mx, 4),
                "fold": round(mx / max(med, 1e-6), 2),
                "frac_fov_gt_fold": round(frac, 3)}

    return {"n_cells": int(adata.n_obs), "n_fov": int(len(nrat)),
            "neg": trio(nrat, 3.0), "area": trio(arat, 2.0), "amb": trio(af, 2.0)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", nargs="+", required=True, help="name=path")
    ap.add_argument("--out", default="runs/calibration")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for spec in args.datasets:
        name, path = spec.split("=", 1)
        print("[info]", name, flush=True)
        m = metrics(Path(path))
        m["dataset"] = name
        rows.append(m)
        print("   ", json.dumps({k: m[k] for k in ("neg", "area", "amb")}), flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(out / "gate_metrics.csv", index=False)
    print("\n" + df[["dataset", "n_cells", "n_fov"]].to_string(index=False))
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
