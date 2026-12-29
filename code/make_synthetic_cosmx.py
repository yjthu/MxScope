#!/usr/bin/env python3
"""构造已知构成的合成 CosMx 数据集（支持多种污染模式）。

模式：
  clean      无污染
  lowdepth   20 个 FOV 表达/染色降低，且从索引表移除
  highneg    20 个 FOV 负对照探针升高（背景污染），索引完整
  markerleak 20 个 FOV 中 marker 串扰到其它谱系
  segarea    20 个 FOV 的 Area 被放大 3 倍（分割问题）

真实构成写在 ground_truth.json。
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from cosmx_annotate import LINEAGES

TYPES = ["Epithelial", "Fibroblast", "Plasma", "Myeloid", "SmoothMuscle_Pericyte"]
PROP = np.array([0.40, 0.20, 0.15, 0.15, 0.10])
MODES = ["clean", "lowdepth", "highneg", "markerleak", "segarea",
         "neg_area", "leak_neg", "leak_area"]

EXPECTED = {
    "clean": {"composition": "REPORTABLE", "differential": "REPORTABLE"},
    "lowdepth": {"composition": "WITH_CAVEATS", "differential": "NOT_REPORTABLE"},
    "highneg": {"composition": "REPORTABLE", "differential": "REPORTABLE"},
    "markerleak": {"composition": "REPORTABLE", "differential": "REPORTABLE"},
    "segarea": {"composition": "REPORTABLE", "differential": "REPORTABLE"},
    "neg_area": {"composition": "REPORTABLE", "differential": "REPORTABLE"},
    "leak_neg": {"composition": "REPORTABLE", "differential": "REPORTABLE"},
    "leak_area": {"composition": "REPORTABLE", "differential": "REPORTABLE"},
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--mode", choices=MODES, default="clean")
    ap.add_argument("--cells", type=int, default=30000)
    ap.add_argument("--fovs", type=int, default=100)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    out = Path(args.out) / args.mode
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    marker_sets, used = {}, set()
    for t in TYPES:
        genes = [g for g in LINEAGES[t] if g not in used]
        used.update(genes)
        marker_sets[t] = genes
    markers = [g for gs in marker_sets.values() for g in gs]
    genes = markers + [f"GENE{i:04d}" for i in range(1000 - len(markers))]
    gene_idx = {g: i for i, g in enumerate(genes)}

    n = args.cells
    fov = (np.arange(n) % args.fovs) + 1
    cell_id = np.arange(n) // args.fovs + 1
    types = rng.choice(TYPES, size=n, p=PROP)

    X = rng.poisson(0.16, size=(n, len(genes))).astype(np.int32)
    for t, gs in marker_sets.items():
        idx = [gene_idx[g] for g in gs]
        m = np.flatnonzero(types == t)
        X[np.ix_(m, idx)] = rng.poisson(3.2, size=(len(m), len(idx))).astype(np.int32)
    C = rng.poisson(0.02, size=(n, 20)).astype(np.int32)
    dapi = rng.normal(120, 20, n)
    areas = np.maximum(2000, X.sum(1) * 25 + rng.normal(0, 300, n)).astype(int)

    bad = set(range(args.fovs - 19, args.fovs + 1))
    bad_mask = np.isin(fov, list(bad))

    if args.mode == "lowdepth":
        X[bad_mask] = rng.poisson(0.05, size=(bad_mask.sum(), len(genes))).astype(np.int32)
        C[bad_mask] = rng.poisson(0.005, size=(bad_mask.sum(), 20)).astype(np.int32)
        dapi[bad_mask] = rng.normal(45, 10, bad_mask.sum())
    if args.mode in ("highneg", "neg_area", "leak_neg"):
        C[bad_mask] = rng.poisson(1.2, size=(bad_mask.sum(), 20)).astype(np.int32)
    if args.mode in ("markerleak", "leak_neg", "leak_area"):
        second = rng.choice(TYPES, size=bad_mask.sum())
        for i, pos in enumerate(np.flatnonzero(bad_mask)):
            idx = [gene_idx[g] for g in marker_sets[second[i]][:4]]
            X[pos, idx] = np.maximum(X[pos, idx], rng.poisson(2.0, size=len(idx))).astype(np.int32)
    if args.mode in ("segarea", "neg_area", "leak_area"):
        areas[bad_mask] = (areas[bad_mask] * 3).astype(int)

    counts = X.sum(1) + C.sum(1)

    expr = pd.DataFrame(X, columns=genes)
    expr.insert(0, "cell_ID", cell_id)
    expr.insert(0, "fov", fov)
    for k in range(20):
        expr[f"NegativeProbe_{k}"] = C[:, k]
    expr.to_csv(out / "exprMat_file.csv.gz", index=False, compression="gzip")

    fov_px = (np.arange(args.fovs) * 4200 + 787).astype(float)
    fov_py = (np.arange(args.fovs) // 10) * 4200 + 1000.0
    meta = pd.DataFrame({"fov": fov, "cell_ID": cell_id, "Area": areas,
                         "nCount_RNA": counts, "nFeature_RNA": (X > 0).sum(1),
                         "nCount_negprobes": C.sum(1),
                         "Mean.DAPI": np.maximum(1, dapi).astype(int),
                         "Max.DAPI": (np.maximum(1, dapi) * 4).astype(int)})
    lx, ly = rng.integers(20, 4180, n), rng.integers(20, 4180, n)
    meta["CenterX_local_px"], meta["CenterY_local_px"] = lx, ly
    meta["CenterX_global_px"] = lx + fov_px[fov - 1]
    meta["CenterY_global_px"] = fov_py[fov - 1] - ly
    meta.to_csv(out / "metadata_file.csv.gz", index=False, compression="gzip")

    pd.DataFrame({"FOV": np.arange(1, args.fovs + 1), "x_global_px": fov_px,
                  "y_global_px": fov_py, "x_global_mm": fov_px * 0.00012,
                  "y_global_mm": fov_py * 0.00012}).to_csv(
        out / "fov_positions_file.csv.gz", index=False, compression="gzip")

    idx = pd.DataFrame({"FOV": np.arange(1, args.fovs + 1),
                        "Sample position": (np.arange(args.fovs) % 10) + 9,
                        "FFPE ID": [f"P{(i % 10) + 1}" for i in range(args.fovs)],
                        "Genotype": ["HET" if i % 2 == 0 else "KO" for i in range(args.fovs)]})
    if args.mode == "lowdepth":
        idx = idx[~idx["FOV"].isin(bad)]
    idx.to_csv(out / "FOVindexing.csv", index=False)

    gt = {"mode": args.mode, "seed": args.seed, "n_cells": int(n), "n_fov": int(args.fovs),
          "composition": {t: float((types == t).mean()) for t in TYPES},
          "bad_fovs": sorted(bad) if args.mode != "clean" else [],
          "expected_verdict": EXPECTED[args.mode],
          "marker_sets": marker_sets}
    (out / "ground_truth.json").write_text(
        json.dumps(gt, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] {out} expected={EXPECTED[args.mode]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
