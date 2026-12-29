#!/usr/bin/env python3
"""只保留有样本/基因型标注的 FOV，生成新的 CosMx 输入目录。"""
from __future__ import annotations

import argparse
import glob
from pathlib import Path

import pandas as pd

from cosmx_reader import find_one


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    src = Path(args.dir).resolve()
    dst = Path(args.out).resolve()
    dst.mkdir(parents=True, exist_ok=True)

    idx_p = find_one(src, "FOVindexing.csv")
    idx = pd.read_csv(idx_p, encoding="utf-8-sig")
    idx.columns = [c.strip().lstrip("\ufeff") for c in idx.columns]
    fcol = "FOV" if "FOV" in idx.columns else "fov"
    good_fov = set(pd.to_numeric(idx[fcol], errors="coerce").dropna().astype(int))
    print(f"[info] 有标注 FOV {len(good_fov)}")

    meta_p = find_one(src, "metadata_file.csv")
    expr_p = find_one(src, "exprMat_file.csv")
    fov_p = find_one(src, "fov_positions_file.csv")

    meta = pd.read_csv(meta_p, low_memory=False)
    m0, m1 = len(meta), int(meta["fov"].isin(good_fov).sum())
    meta = meta[meta["fov"].isin(good_fov)].copy()
    meta.to_csv(dst / "indexed_metadata_file.csv", index=False)

    expr = pd.read_csv(expr_p, low_memory=False)
    e0, e1 = len(expr), int(expr["fov"].isin(good_fov).sum())
    expr = expr[expr["fov"].isin(good_fov)].copy()
    expr.to_csv(dst / "indexed_exprMat_file.csv", index=False)

    pos = pd.read_csv(fov_p)
    pos = pos[pos["FOV"].isin(good_fov)].copy()
    pos.to_csv(dst / "indexed_fov_positions_file.csv", index=False)

    idx.to_csv(dst / "FOVindexing.csv", index=False)

    print(f"[info] metadata {m0:,} -> {m1:,} ({m1/m0*100:.1f}%)")
    print(f"[info] exprMat   {e0:,} -> {e1:,} ({e1/e0*100:.1f}%)")
    print(f"[info] 输出 {dst}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
