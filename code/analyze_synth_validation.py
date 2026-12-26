#!/usr/bin/env python3
"""汇总多模式多种子金标准验证结果。"""
from __future__ import annotations

import argparse
import glob
import json
import os
from pathlib import Path

import pandas as pd

OUT_MSGS = {"REPORTABLE": "通过", "WITH_CAVEATS": "带说明", "NOT_REPORTABLE": "拒绝"}


def read_json(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.environ.get("COSMX_ROOT", "."))
    ap.add_argument("--eval-root", default="runs/synthgrid")
    ap.add_argument("--out", default="results/synth_validation")
    args = ap.parse_args()

    root = Path(args.root)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    rows = []
    pattern = str(root / args.eval_root / "*/evaluation.json")
    for p in sorted(glob.glob(pattern)):
        d = Path(p).parent
        tag = d.name
        if tag.endswith("_diff"):
            continue
        mode, seed = tag.rsplit("_s", 1)
        ev = read_json(p)
        dp = root / args.eval_root / f"{tag}_diff/evaluation.json"
        evd = read_json(dp) if dp.exists() else {}
        gt = read_json(root / f"data/synthetic_modes/{mode}/ground_truth.json")
        exp = gt["expected_verdict"]
        rows.append({
            "mode": mode, "seed": int(seed),
            "expected_comp": exp["composition"], "observed_comp": ev["overall_verdict"],
            "expected_diff": exp["differential"], "observed_diff": evd.get("overall_verdict", ""),
            "match_comp": exp["composition"] == ev["overall_verdict"],
            "match_diff": exp["differential"] == evd.get("overall_verdict", ""),
            "gates": ";".join(g["gate"] + ":" + g["level"] for g in ev["gates"]
                              if g["level"] in ("BLOCK", "WARN", "UNKNOWN")),
        })

    df = pd.DataFrame(rows).sort_values(["mode", "seed"])
    df.to_csv(out / "validation_matrix.csv", index=False)

    summ = df.groupby("mode").agg(
        n=("seed", "size"),
        comp_match=("match_comp", "sum"),
        diff_match=("match_diff", "sum")).reset_index()
    summ["accuracy_comp"] = (summ["comp_match"] / summ["n"]).round(3)
    summ["accuracy_diff"] = (summ["diff_match"] / summ["n"]).round(3)
    summ.to_csv(out / "validation_summary.csv", index=False)

    print("===== 逐样本 =====")
    print(df[["mode", "seed", "expected_comp", "observed_comp", "match_comp",
              "observed_diff", "match_diff"]].to_string(index=False))
    print("\n===== 按模式 =====")
    print(summ.to_string(index=False))
    print(f"\n总体: composition {df.match_comp.mean()*100:.1f}% / "
          f"differential {df.match_diff.mean()*100:.1f}%")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
