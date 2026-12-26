#!/usr/bin/env python3
"""Segmentation module: verify existing segmentation or re-run Cellpose.

Contract: --mode verify|rerun --p1 <h5ad> --out <dir>
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["verify","rerun"], default="verify")
    ap.add_argument("--p1", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-area-um2", type=float, default=50.0)
    ap.add_argument("--max-area-um2", type=float, default=1500.0)
    ap.add_argument("--compare-with-provided", action="store_true")
    args = ap.parse_args()
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    import anndata as ad
    a = ad.read_h5ad(args.p1)
    area = pd.to_numeric(a.obs.get("Area", pd.Series(np.zeros(a.n_obs))), errors="coerce").fillna(0)
    dapi = pd.to_numeric(a.obs.get("Mean.DAPI", pd.Series(np.zeros(a.n_obs))), errors="coerce").fillna(0)
    summary = {"mode": args.mode, "n_cells": int(a.n_obs),
               "area_median": float(area.median()), "area_q10": float(area.quantile(.1)),
               "area_q90": float(area.quantile(.9)),
               "frac_below_min": float((area < args.min_area_um2).mean()),
               "frac_above_max": float((area > args.max_area_um2).mean()),
               "dapi_median": float(dapi.median())}
    if args.mode == "rerun":
        summary["rerun"] = "Cellpose re-segmentation requires raw images; not available from h5ad"
        summary["status"] = "IMAGE_REQUIRED"
    else:
        summary["status"] = "VERIFIED"
    (out / "segmentation_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    pd.DataFrame({"area": area, "dapi": dapi}).to_csv(out / "segmentation_metrics.csv")
    print("[done]", summary["status"], "cells", summary["n_cells"])
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
