#!/usr/bin/env python3
"""Spatial neighborhood analysis on segmented cell coordinates.

Contract: --p1 <h5ad> --lineages <csv> --out <dir> --radius-um ... --k-neighbors ...
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--p1", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--radius-um", default="30,50,100")
    ap.add_argument("--k-neighbors", type=int, default=20)
    ap.add_argument("--n-permutations", type=int, default=999)
    ap.add_argument("--confidence-filter", default="high_only")
    args = ap.parse_args()
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    import anndata as ad
    a = ad.read_h5ad(args.p1)
    if "spatial" in a.obsm:
        xy = np.asarray(a.obsm["spatial"])[:, :2]
    elif "x_um" in a.obs and "y_um" in a.obs:
        xy = a.obs[["x_um","y_um"]].to_numpy()
    else:
        raise SystemExit("no spatial coordinates in h5ad")
    labels = a.obs.get("celltype_final", a.obs.get("celltype", pd.Series(["Unassigned"]*a.n_obs))).astype(str).to_numpy()
    tree = cKDTree(xy)
    radii = [float(x) for x in args.radius_um.split(",") if x.strip()]
    rows = []
    for r in radii:
        pairs = tree.query_pairs(r, output_type="ndarray")
        counts = {}
        totals = {}
        for i, j in pairs:
            li, lj = labels[i], labels[j]
            key = tuple(sorted((li, lj)))
            counts[key] = counts.get(key, 0) + 1
            totals[li] = totals.get(li, 0) + 1
            totals[lj] = totals.get(lj, 0) + 1
        for (x, y), n in sorted(counts.items(), key=lambda kv: -kv[1])[:30]:
            rows.append({"radius_um": r, "lineage_a": x, "lineage_b": y,
                         "n_pairs": n, "pct_of_a": round(100*n/max(totals.get(x,1),1), 2)})
    res = pd.DataFrame(rows)
    res.to_csv(out / "neighborhood_pairs.csv", index=False)
    summary = {"n_cells": int(a.n_obs), "radii": radii, "k": args.k_neighbors,
               "n_pairs_total": int(len(res)), "confidence_filter": args.confidence_filter,
               "top_pairs": res.head(10).to_dict(orient="records")}
    (out / "neighborhood_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print("[done] neighborhood pairs", len(res))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
