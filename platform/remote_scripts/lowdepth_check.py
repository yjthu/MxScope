#!/usr/bin/env python3
"""低深度视野定位：区分「视野整体测序差」与「少数细胞质量差」。

判定口径（都从原始 metadata 算，不依赖聚类）：
  * 每个细胞的 nCount_RNA 取全片 P5 作为低深度阈值
  * 每个 FOV 的低深度细胞占比 low_frac
  * 视野整体深度 median_counts
  * 负对照比例 propNegativeCellAvg（偏高说明该视野背景脏）

输出 fov_depth.csv / depth_summary.json / 两张图：
  depth_hist.png  细胞深度分布 + 阈值线
  fov_lowfrac.png 空间上按低深度占比着色，直接看出是哪片区域
"""
from __future__ import annotations

import argparse
import glob
import json
import os
from pathlib import Path

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
from plotstyle import BAD, INK_2, PALETTE, WARM_NAME, WARN, no_grid  # noqa: E402
_setup()


# 图内文字统一英文，字体用 matplotlib 自带的 DejaVu Sans：
# 不依赖机器上装没装中文字体，Linux/Windows 出图一致。
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["axes.unicode_minus"] = False


def _find(root: Path, suffix: str) -> Path | None:
    for s in (suffix, suffix + ".gz"):
        hits = [h for h in sorted(glob.glob(str(root / f"*{s}")))
                if not h.endswith(".md5")]
        if hits:
            return Path(hits[0])
    return None


def _pick(cols, *cands):
    low = {str(c).lower(): c for c in cols}
    for c in cands:
        if c.lower() in low:
            return low[c.lower()]
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pct", type=float, default=5.0, help="低深度分位点（默认 P5）")
    args = ap.parse_args()

    root = Path(args.dir).resolve()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    meta_p = _find(root, "metadata_file.csv")
    if not meta_p:
        print(f"[error] 未找到 metadata_file.csv（{root}）")
        return 2

    cols = pd.read_csv(meta_p, nrows=0).columns
    fcol = _pick(cols, "fov")
    cnt = _pick(cols, "nCount_RNA", "nCount")
    area = _pick(cols, "Area")
    negp = _pick(cols, "propNegativeCellAvg")
    gx = _pick(cols, "CenterX_global_px")
    gy = _pick(cols, "CenterY_global_px")
    keep = [c for c in (fcol, cnt, area, negp, gx, gy) if c]
    df = pd.read_csv(meta_p, usecols=keep, low_memory=False).rename(columns={fcol: "fov"})
    if not cnt:
        print("[error] metadata 缺少 nCount_RNA 列")
        return 3

    thr = float(df[cnt].quantile(args.pct / 100))
    df["low"] = df[cnt] < thr
    agg = {"n_cells": ("fov", "size"),
           "low_frac": ("low", "mean"),
           "counts_med": (cnt, "median")}
    if area:
        agg["area_med"] = (area, "median")
    if negp:
        agg["neg_frac"] = (negp, "mean")
    per = df.groupby("fov").agg(**agg).reset_index()
    per["low_frac"] = (per["low_frac"] * 100).round(2)
    per = per.sort_values("low_frac", ascending=False)
    per.to_csv(out / "fov_depth.csv", index=False)

    # 视野整体差 vs 局部差：低占比高但深度中位数也低 → 整体差
    med_counts = float(per["counts_med"].median())
    overall = per[(per["low_frac"] > 10) & (per["counts_med"] < med_counts * 0.8)]
    report = {
        "n_cells": int(len(df)),
        "n_fov": int(df["fov"].nunique()),
        "low_count_threshold": round(thr, 1),
        "low_pct": args.pct,
        "low_cells_total": int(df["low"].sum()),
        "low_cells_pct": round(float(df["low"].mean() * 100), 2),
        "counts_median": round(float(df[cnt].median()), 1),
        "fov_with_many_low": int((per["low_frac"] > 10).sum()),
        "fov_overall_poor": int(len(overall)),
        "worst_fovs": [{"fov": int(r["fov"]), "low_frac": float(r["low_frac"]),
                        "counts_med": float(r["counts_med"])}
                       for _, r in per.head(8).iterrows()],
    }

    try:
        from matplotlib.patches import Patch
        vals = df[cnt].to_numpy(float)
        clip = float(np.percentile(vals, 99.5))
        med = float(np.median(vals))
        n_clip = int((vals > clip).sum())
        fig, ax = plt.subplots(figsize=(7.4, 3.4))
        _, _, patches = ax.hist(np.clip(vals, 0, clip), bins=80,
                                color=PALETTE[0], linewidth=0)
        # 被截断的细胞全堆在最后一格里，单独上色并在图例里报数，
        # 否则那根孤零零的高柱看起来像异常值。
        if n_clip:
            patches[-1].set_color(BAD)
        ax.axvline(thr, color=WARN, ls=(0, (5, 3)), lw=1.3,
                   label=f"P{args.pct:g} = {thr:.0f} · low-depth cutoff")
        ax.axvline(med, color=INK_2, ls=(0, (2, 3)), lw=1.1,
                   label=f"median = {med:.0f}")
        handles, labels = ax.get_legend_handles_labels()
        if n_clip:
            handles.append(Patch(color=BAD))
            labels.append(f"\u2265 {clip:.0f} (clipped, n={n_clip:,})")
        ax.set_xlabel("nCount_RNA per cell")
        ax.set_ylabel("Cells")
        ax.set_title(f"Per-cell sequencing depth \u00b7 {len(vals):,} cells")
        ax.legend(handles, labels, frameon=False, fontsize=8,
                  loc="upper right", handlelength=1.6)
        _save(fig, out, "depth_hist")
        plt.close(fig)

        if gx and gy:
            step = max(1, len(df) // 40000)
            s = df.iloc[::step]
            m = per.set_index("fov")["low_frac"]
            colors = s["fov"].map(m).to_numpy()
            x_lo, x_hi = float(df[gx].min()), float(df[gx].max())
            y_lo, y_hi = float(df[gy].min()), float(df[gy].max())
            w_px, h_px = max(x_hi - x_lo, 1.0), max(y_hi - y_lo, 1.0)
            fw = min(8.4, max(4.6, 7.0 * w_px / h_px))
            fig, ax = plt.subplots(figsize=(fw, 7.0))
            sc = ax.scatter(s[gx], s[gy], c=colors, s=2.2, cmap=WARM_NAME,
                            linewidths=0, alpha=.9, rasterized=True,
                            vmin=0, vmax=max(5.0, float(np.nanpercentile(colors, 99))))
            no_grid(ax)
            ax.invert_yaxis()
            ax.set_aspect("equal")
            ax.set_xlim(x_lo - .02 * w_px, x_hi + .02 * w_px)
            ax.set_ylim(y_hi + .02 * h_px, y_lo - .02 * h_px)
            ax.set_title(f"Low-depth cells by FOV \u00b7 "
                         f"{report['low_cells_pct']:.1f}% of all cells")
            ax.set_xlabel("global x (px)")
            ax.set_ylabel("global y (px)")
            cb = fig.colorbar(sc, ax=ax, shrink=.72, pad=.02)
            cb.set_label("low-depth cells in FOV (%)", fontsize=9)
            cb.outline.set_visible(False)
            cb.ax.tick_params(labelsize=8, length=2.5)
            _save(fig, out, "fov_lowfrac")
            plt.close(fig)
    except Exception as exc:  # noqa: BLE001
        print(f"[warn] 绘图跳过：{exc}", flush=True)

    report["files"] = sorted(p.name for p in out.glob("*"))
    with open(out / "depth_summary.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, ensure_ascii=False, indent=1)
    print(f"[ok] 阈值 {thr:.0f} · 低深度细胞 {report['low_cells_pct']}% · 输出 {out}",
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
