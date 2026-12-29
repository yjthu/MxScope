#!/usr/bin/env python3
"""样本数不足时的替代方案：同平台样本间相对排名。

判据：某样本在某指标上排名第一，且比第二名高 1.5× 以上，同时超过绝对门槛。
样本数 <3 的平台跳过（无法比较）。
"""
from __future__ import annotations

import argparse
import ast
from pathlib import Path

import numpy as np
import pandas as pd

PLATFORM = {
    "mouse_full": "mouse_colon", "mouse_indexed": "mouse_colon",
    "gastric": "gastric", "kidney": "kidney_cosmos", "kidney_t14": "kidney_cosmos",
    "synth_clean": "synthetic", "synth_lowdepth": "synthetic",
    "synth_highneg": "synthetic", "synth_markerleak": "synthetic",
    "synth_segarea": "synthetic",
}
ABS = {"neg": 0.15, "area": 0.16, "amb": 0.15}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--metrics", nargs="+", required=True)
    ap.add_argument("--out", default="runs/crossdataset_rank")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    frames = []
    for p in args.metrics:
        d = pd.read_csv(p)
        for col in ["neg", "area", "amb"]:
            d[col] = d[col].apply(lambda x: ast.literal_eval(x) if isinstance(x, str) else x)
        frames.append(d)
    d = pd.concat(frames, ignore_index=True)
    d["platform"] = d["dataset"].map(PLATFORM).fillna("unknown")

    rows = []
    for plat, g in d.groupby("platform"):
        if len(g) < 3:
            print(f"[skip] {plat}: 仅 {len(g)} 个样本，不做排名比较")
            continue
        for metric in ["neg", "area", "amb"]:
            v = pd.Series([x["frac_fov_gt_fold"] for x in g[metric]], index=g["dataset"])
            v = v.sort_values(ascending=False)
            top, second = float(v.iloc[0]), float(v.iloc[1])
            flag = top > 1.5 * max(second, 1e-6) and top > ABS[metric]
            rows.append({"platform": plat, "metric": metric, "top_sample": v.index[0],
                         "top": round(top, 3), "second": round(second, 3),
                         "fold": round(top / max(second, 1e-6), 2),
                         "flag": bool(flag)})
            print(f"{plat:14s} {metric:5s} top={v.index[0]:20s} {top:.3f} "
                  f"vs {second:.3f} ({top/max(second,1e-6):.1f}×) -> "
                  f"{'OUTLIER' if flag else 'ok'}")

    r = pd.DataFrame(rows)
    r.to_csv(out / "crossdataset_rank.csv", index=False)
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
