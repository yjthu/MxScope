#!/usr/bin/env python3
"""CosMx 下机数据核对（P0 验收脚本）。

目标：不依赖 spatialdata，仅用 pandas 完成两件事
  1) 用 exprMat 的基因列求和，与 metadata 的 nCount_RNA 对账（必须完全一致）
  2) 输出负对照比例、假码比例、每 FOV 细胞数等基础质控指标

用法：
  python cosmx_qc_audit.py --dir /path/to/cosmx_output --out runs/_audit
  python cosmx_qc_audit.py --dir ... --sample 200000   # 快速抽样自查
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

GENE_COL_PATTERNS = ("Negative", "NegPrb", "SystemControl", "SysCtrl", "FalseCode")


def find_one(root: Path, suffix: str) -> Path | None:
    hits = sorted(glob.glob(str(root / f"*{suffix}")))
    hits = [h for h in hits if not h.endswith(".md5")]
    if not hits:
        return None
    if len(hits) > 1:
        print(f"[warn] 找到多个 {suffix}，使用第一个: {os.path.basename(hits[0])}")
    return Path(hits[0])


def is_control(col: str) -> bool:
    return any(col.startswith(p) or col.startswith(p.lower()) for p in GENE_COL_PATTERNS)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True, help="CosMx 输出目录")
    ap.add_argument("--out", default="runs/_audit", help="结果输出目录")
    ap.add_argument("--sample", type=int, default=0, help="仅抽样前 N 行，0 表示全量")
    ap.add_argument("--chunksize", type=int, default=200_000)
    args = ap.parse_args()

    root = Path(args.dir).expanduser().resolve()
    if not root.is_dir():
        print(f"[error] 目录不存在: {root}", file=sys.stderr)
        return 2

    expr_path = find_one(root, "exprMat_file.csv") or find_one(root, "exprMat_file.csv.gz")
    meta_path = find_one(root, "metadata_file.csv") or find_one(root, "metadata_file.csv.gz")
    if expr_path is None or meta_path is None:
        print("[error] 未找到 exprMat_file / metadata_file", file=sys.stderr)
        print(f"        已扫描: {root}", file=sys.stderr)
        return 3

    print(f"[info] exprMat : {expr_path.name}")
    print(f"[info] metadata: {meta_path.name}")

    header = pd.read_csv(expr_path, nrows=0)
    cols = list(header.columns)
    id_cols = [c for c in cols if c.lower() in ("fov", "cell_id", "cellid")]
    gene_cols = [c for c in cols if c not in id_cols and not is_control(c)]
    ctrl_cols = [c for c in cols if is_control(c)]
    print(f"[info] 基因列 {len(gene_cols)}，对照列 {len(ctrl_cols)}，ID 列 {id_cols}")
    if not gene_cols:
        print("[error] 未识别到基因列，请检查表头", file=sys.stderr)
        return 4

    # 逐块累加，避免整表进内存
    parts = []
    n_rows = 0
    read_kw = dict(chunksize=args.chunksize, low_memory=False)
    for chunk in pd.read_csv(expr_path, **read_kw):
        n_rows += len(chunk)
        key = chunk[id_cols].copy()
        key["nCount_calc"] = chunk[gene_cols].sum(axis=1).astype(np.int64)
        if ctrl_cols:
            key["nCtrl_calc"] = chunk[ctrl_cols].sum(axis=1).astype(np.int64)
        else:
            key["nCtrl_calc"] = 0
        key["nFeature_calc"] = (chunk[gene_cols].to_numpy() > 0).sum(axis=1).astype(np.int32)
        parts.append(key)
        if args.sample and n_rows >= args.sample:
            print(f"[info] 抽样达到 {n_rows} 行，停止读取")
            break

    calc = pd.concat(parts, ignore_index=True)
    del parts
    print(f"[info] exprMat 行数: {len(calc):,}")

    meta = pd.read_csv(meta_path, low_memory=False)
    meta.columns = [c.strip() for c in meta.columns]
    m_key = "cell_ID" if "cell_ID" in meta.columns else ("cell_id" if "cell_id" in meta.columns else None)
    if m_key is None or "fov" not in meta.columns:
        print(f"[error] metadata 缺少 fov / cell_ID 列，实际列: {list(meta.columns)[:12]}", file=sys.stderr)
        return 5

    rename = {"nCount_RNA": "nCount_meta", "nFeature_RNA": "nFeature_meta",
              "nCount_negprobes": "nNeg_meta", "nCount_falsecode": "nFalse_meta"}
    keep = ["fov", m_key] + [c for c in rename if c in meta.columns]
    meta_s = meta[keep].rename(columns={m_key: "cell_ID", **rename})

    merged = calc.merge(meta_s, on=["fov", "cell_ID"], how="left", validate="one_to_one")
    matched = merged["nCount_meta"].notna().sum()

    report: dict = {
        "dir": str(root),
        "files": {"exprMat": expr_path.name, "metadata": meta_path.name},
        "n_cells_exprMat": int(len(calc)),
        "n_cells_metadata": int(len(meta_s)),
        "n_matched": int(matched),
        "n_gene_cols": len(gene_cols),
        "n_control_cols": len(ctrl_cols),
        "n_fov": int(calc["fov"].nunique()),
    }

    if matched > 0:
        m = merged.dropna(subset=["nCount_meta"])
        diff = (m["nCount_calc"] - m["nCount_meta"].astype(np.int64)).abs()
        report["reconciliation"] = {
            "exact_match_ratio": float((diff == 0).mean()),
            "n_mismatch": int((diff != 0).sum()),
            "max_abs_diff": int(diff.max()),
            "median_nCount": float(m["nCount_calc"].median()),
            "mean_nCount": float(m["nCount_calc"].mean()),
        }
        if "nFeature_meta" in m.columns:
            fdiff = (m["nFeature_calc"] - m["nFeature_meta"].astype(np.int64)).abs()
            report["reconciliation"]["nFeature_exact_ratio"] = float((fdiff == 0).mean())

    if "nCtrl_calc" in calc.columns:
        ctrl_ratio = (calc["nCtrl_calc"] / calc["nCount_calc"].replace(0, np.nan)).replace([np.inf], np.nan)
        report["background"] = {
            "median_ctrl_ratio": float(np.nanmedian(ctrl_ratio)),
            "p95_ctrl_ratio": float(np.nanpercentile(ctrl_ratio.dropna(), 95)) if ctrl_ratio.notna().any() else None,
        }
        if "nNeg_meta" in merged.columns:
            neg = merged["nNeg_meta"].dropna()
            if len(neg):
                report["background"]["median_negprobes"] = float(neg.median())

    per_fov = calc.groupby("fov").agg(cells=("nCount_calc", "size"),
                                      median_counts=("nCount_calc", "median"))
    report["per_fov"] = {
        "min_cells": int(per_fov["cells"].min()),
        "max_cells": int(per_fov["cells"].max()),
        "median_cells": float(per_fov["cells"].median()),
    }

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "qc_audit.json", "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    per_fov.to_csv(out / "cells_per_fov.csv")

    print("\n===== 核对结果 =====")
    print(f"细胞数(exprMat) : {report['n_cells_exprMat']:,}")
    print(f"细胞数(metadata): {report['n_cells_metadata']:,}")
    print(f"可配对细胞      : {report['n_matched']:,}")
    print(f"FOV 数          : {report['n_fov']}")
    if "reconciliation" in report:
        r = report["reconciliation"]
        print(f"nCount 完全一致 : {r['exact_match_ratio'] * 100:.4f}%  (不一致 {r['n_mismatch']:,} 个, 最大差 {r['max_abs_diff']})")
        print(f"中位 nCount     : {r['median_nCount']:.0f}")
        if "nFeature_exact_ratio" in r:
            print(f"nFeature 一致率 : {r['nFeature_exact_ratio'] * 100:.4f}%")
    if "background" in report:
        b = report["background"]
        print(f"对照占比中位数  : {b['median_ctrl_ratio'] * 100:.3f}%   P95: {(b['p95_ctrl_ratio'] or 0) * 100:.3f}%")
    print(f"每 FOV 细胞数   : 中位 {report['per_fov']['median_cells']:.0f} (范围 {report['per_fov']['min_cells']}–{report['per_fov']['max_cells']})")
    print(f"\n输出: {out / 'qc_audit.json'}")

    if "reconciliation" in report and report["reconciliation"]["exact_match_ratio"] < 1.0:
        print("\n[判断] 未完全一致。优先排查：ID 列名、是否有行被抽样截断、metadata 与 exprMat 是否来自同一 run。")
        return 1
    print("\n[判断] 对账通过，可进入 P1。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
