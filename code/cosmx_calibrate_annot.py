#!/usr/bin/env python3
"""注释阈值标定：把 ``min_margin`` / ``min_marker_expr`` 从经验值变成有依据的值。

为什么要单独一个脚本：注释阶段给的是**一个**阈值跑出来的结论，读者无法判断
「0.25 这个数是从哪来的」。这里把阈值当成连续变量扫一遍，回答三个问题：

1. 当前阈值下有多少簇被记成 Unresolved？再收紧一档会多丢几簇？
2. margin 的分布在哪儿有「自然的缝」？缝在 0.18 和 0.34 之间时，阈值落在缝里
   最稳（两侧各留余量），落在簇堆里则是「随便挑了个数」。
3. 每个簇的 margin 排序后，在哪个位置换标签最不痛（丢的簇最少、噪声最大的一批
   恰好是低 margin 的那批）。

输入只需要注释阶段已经产出的 ``cluster_scores.csv``（含每个可判定谱系的分数、
margin、细胞数）——不必重跑聚类与表达矩阵，所以标定是秒级的。

局限（写进产物里，不藏着）：没有金标准时，标定只能说明「阈值对结论的影响有多大」，
不能说明「哪个阈值生物学正确」。它把「拍脑袋」变成「可复现的取舍」，仅此而已。
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import GRID, INK, INK_2, MUTED, SEQ, WARM, no_grid, save as _save, setup as _setup  # noqa: E402

_setup()

# cluster_scores.csv 里除这些列之外，剩下的是各谱系的打分列
_META = {"leiden", "label", "margin", "n_cells", "manual_override"}


def load_scores(path: Path) -> tuple[pd.DataFrame, list[str]]:
    df = pd.read_csv(path)
    if "margin" not in df.columns:
        raise SystemExit(f"[error] {path} 里没有 margin 列，不像注释阶段的 cluster_scores.csv")
    types = [c for c in df.columns if c not in _META]
    if not types:
        raise SystemExit("[error] cluster_scores.csv 里没有谱系打分列")
    return df, types


def margin_curve(margins: np.ndarray, n_cells: np.ndarray, grid: np.ndarray) -> pd.DataFrame:
    """阈值 → （被判为 Unresolved 的簇数、占细胞比例、丢掉的最低 margin 簇）。"""
    rows = []
    total = max(int(n_cells.sum()), 1)
    for th in grid:
        keep = margins >= th
        rows.append({
            "min_margin": round(float(th), 4),
            "n_clusters_resolved": int(keep.sum()),
            "n_clusters_unresolved": int((~keep).sum()),
            "pct_cells_resolved": round(float(n_cells[keep].sum()) / total * 100, 2),
            "min_kept_margin": round(float(margins[keep].min()), 4) if keep.any() else None,
        })
    return pd.DataFrame(rows)


def natural_gap(margins: np.ndarray) -> dict:
    """margin 排序后中段最大的那段空档——阈值落在空档里最稳。

    只看排序后的 10%~85% 区间：最高的那段空档往往只是「一个离群簇离得很远」，
    把阈值推到那儿等于只留一个簇，不是标定想要的结果。
    """
    s = np.sort(margins)
    if len(s) < 3:
        return {"low": float(s.min()) if len(s) else 0.0, "high": 0.0,
                "width": 0.0, "index": None}
    gaps = np.diff(s)
    lo = max(int(0.10 * len(s)), 0)
    hi = max(int(0.85 * len(s)), lo + 1)
    idx = list(range(lo, min(hi, len(gaps))))
    if not idx:
        idx = list(range(len(gaps)))
    i = max(idx, key=lambda j: gaps[j])
    return {"low": round(float(s[i]), 4), "high": round(float(s[i + 1]), 4),
            "width": round(float(gaps[i]), 4), "index": i}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", required=True,
                    help="注释阶段的 cluster_scores.csv")
    ap.add_argument("--out", default="runs/calib")
    ap.add_argument("--current", type=float, default=0.25,
                    help="当前使用的 min_margin（画竖线对照）")
    ap.add_argument("--grid-max", type=float, default=0.8)
    ap.add_argument("--grid-step", type=float, default=0.01)
    args = ap.parse_args()

    src = Path(args.scores)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    df, types = load_scores(src)
    df = df[df["label"].astype(str) != "Unresolved"].copy() if "label" in df.columns else df
    if df.empty:
        print("[error] 所有簇都是 Unresolved，没有可标定的 margin", file=sys.stderr)
        return 3
    margins = df["margin"].to_numpy(dtype=float)
    n_cells = (df["n_cells"].to_numpy(dtype=float) if "n_cells" in df.columns
               else np.ones(len(df)))

    # 网格要盖住真实的 margin 上界：只扫到 grid_max 时，margin 更高的簇在
    # 曲线右端会凭空「消失」，看起来像阈值调高反而更保细胞。
    top = max(float(args.grid_max), float(margins.max()) * 1.02)
    grid = np.arange(0.0, top + 1e-9, args.grid_step)
    curve = margin_curve(margins, n_cells, grid)
    curve.to_csv(out / "calib_margin.csv", index=False)

    gap = natural_gap(margins)
    span = float(margins.max() - margins.min()) or 1.0
    # 阈值是否真的在起作用：所有簇的 margin 都远高于它，说明这个数在本样本上
    # 是「摆着好看」的——这时该说的是「阈值非约束」，而不是硬推一个新数。
    binding = bool(margins.min() < args.current)
    # 建议值取「自然空档的下沿」：既保住高 margin 的簇，又给阈值留出余量。
    # 空档不够宽（< 分布跨度的 8%）说明簇是连续分布的，没有天然分界，
    # 这时退回当前值，不硬编一个数骗人。
    suggested = (gap["low"] if gap["width"] > 0.08 * span else float(args.current))
    # 再挡一层：建议值不能把一半以上的簇判掉（那已经不是「标定」是「重做注释」）。
    # 簇数少（<10）时最大空档本来就不可靠，宁可保留当前值并如实说明。
    if (margins >= suggested).mean() < 0.5 or not binding:
        suggested = float(args.current)
    at_cur = curve.iloc[int(np.argmin(np.abs(curve["min_margin"] - args.current)))]
    at_sug = curve.iloc[int(np.argmin(np.abs(curve["min_margin"] - suggested)))]

    # ---- 图 1：margin 分布 + 阈值曲线
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.6))
    ax = axes[0]
    # 簇少的时候直方图没有信息量（每格 1 个簇），改成每个簇一个点的条带图，
    # 谁贴着阈值一目了然；簇多才退回直方图。
    if len(margins) <= 16:
        ax.scatter(margins, np.zeros_like(margins), s=46, color=SEQ(.62),
                   alpha=.85, edgecolors="#FFFFFF", linewidths=.8, zorder=3)
        ax.set_ylim(-0.6, 1.0)
        ax.set_yticks([])
    else:
        ax.hist(margins, bins=min(24, max(6, len(margins))), color=SEQ(.62), linewidth=0)
    ax.axvline(args.current, color=INK_2, lw=1.1, ls="--")
    if abs(suggested - args.current) > 1e-9:
        ax.axvline(suggested, color=WARM(.75), lw=1.3)
    ax.set_xlabel("Cluster margin (top1 − top2)")
    ax.set_ylabel("Clusters")
    ax.set_title(f"Margin distribution · {len(margins)} resolved clusters", fontsize=10)
    ax.text(args.current, ax.get_ylim()[1] * .96, f" current {args.current:g}",
            color=INK_2, fontsize=7.5, va="top")
    if abs(suggested - args.current) > 1e-9:
        ax.text(suggested, ax.get_ylim()[1] * .84, f" knee {suggested:g}",
                color=WARM(.75), fontsize=7.5, va="top")
    no_grid(ax)
    ax.grid(True, axis="y", color=GRID, lw=.7)
    ax.set_axisbelow(True)

    ax = axes[1]
    ax.plot(curve["min_margin"], curve["pct_cells_resolved"], color=SEQ(.6), lw=1.6)
    ax.axvline(args.current, color=INK_2, lw=1.1, ls="--")
    if abs(suggested - args.current) > 1e-9:
        ax.axvline(suggested, color=WARM(.75), lw=1.3)
    ax.set_xlabel("min_margin threshold")
    ax.set_ylabel("Cells kept (%)")
    ax.set_title("How much the threshold costs", fontsize=10)
    no_grid(ax)
    ax.grid(True, axis="y", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    for a in axes:
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    fig.tight_layout()
    _save(fig, out, "calib_margin")
    plt.close(fig)

    # ---- 图 2：逐簇 margin 排序（哪几簇在阈值附近摇摆）
    order = np.argsort(margins)
    fig, ax = plt.subplots(figsize=(7.4, max(2.4, .28 * len(order) + 1.4)))
    yy = np.arange(len(order))
    cols = [SEQ(.62) if margins[i] >= args.current else MUTED for i in order]
    ax.barh(yy, margins[order], height=.66, linewidth=0, color=cols)
    ax.axvline(args.current, color=INK_2, lw=1.1, ls="--")
    if abs(suggested - args.current) > 1e-9:
        ax.axvline(suggested, color=WARM(.75), lw=1.3)
    labels = [f"c{df['leiden'].astype(str).iloc[i]}" if "leiden" in df.columns
              else f"#{i}" for i in order]
    ax.set_yticks(yy)
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlabel("margin")
    ax.set_title("Per-cluster margin (sorted) · bars left of the dashed line are Unresolved",
                 fontsize=10)
    no_grid(ax)
    ax.grid(True, axis="x", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    _save(fig, out, "calib_clusters")
    plt.close(fig)

    summary = {
        "source": src.name,
        "n_clusters_resolved": int(len(df)),
        "n_types_scored": len(types),
        "current_min_margin": float(args.current),
        "suggested_min_margin": round(float(suggested), 4),
        "natural_gap": gap,
        "threshold_binding": binding,
        "min_margin_observed": round(float(margins.min()), 4),
        "at_current": at_cur.to_dict(),
        "at_suggested": at_sug.to_dict(),
        "margin_quantiles": {q: round(float(np.quantile(margins, q)), 4)
                             for q in (0.05, 0.25, 0.5, 0.75, 0.95)},
        "method": "sweep min_margin over cluster margins; knee = lower edge of the widest gap",
        "caveat": ("Without a gold standard this only quantifies how much the threshold "
                   "matters, not which value is biologically correct."),
        "files": ["calib_margin.csv", "calib_margin.png", "calib_margin.pdf",
                  "calib_clusters.png", "calib_clusters.pdf"],
    }
    (out / "calib_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[info] 当前 {args.current:g}：保留 {at_cur['n_clusters_resolved']} 簇 / "
          f"{at_cur['pct_cells_resolved']}% 细胞；建议 {suggested:g}："
          f"{at_sug['n_clusters_resolved']} 簇 / {at_sug['pct_cells_resolved']}%")
    if not binding:
        print(f"[info] 阈值非约束：最小 margin {margins.min():.3f} 已高于 "
              f"{args.current:g}，本样本上这个阈值不会改变任何判定")
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
