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


def detect_pass(info: dict, min_detect: float, min_contrast: float) -> bool:
    """按注释阶段的两条放行路径复算「靠检出率放行」那一条。

    不直接信任 summary 里的 ``via``：那是跑注释时用当次的 min_detect / min_contrast
    判的，标定时这两个数可能已经改过。用记下来的检出率重算，才是同一把尺子。
    """
    top = float(info.get("max_detect_rate") or 0.0)
    med = float(info.get("median_detect_rate") or 0.0)
    return top >= min_detect and top >= max(min_contrast * med, min_detect)


def marker_curve(detail: dict, grid: np.ndarray, min_markers: int,
                 min_detect: float, min_contrast: float) -> pd.DataFrame:
    """扫 ``min_marker_expr``：每个阈值下各谱系还剩几个可用 marker、还判得出几类。

    可用性对阈值单调不增，所以每类谱系都是一条台阶——台阶落在哪，就是这类谱系
    在本样本上的表达底线。台阶上下只差一个 marker，就可能整类变成「不可判定」，
    这才是这个阈值真正贵的地方：它不是连续地降低质量，而是断崖式地取消一类。
    """
    rows = []
    for th in grid:
        rec: dict = {"min_marker_expr": round(float(th), 4)}
        total = 0
        for ct, d in detail.items():
            mx = d.get("max_cluster_mean") or {}
            chk = d.get("marker_check") or {}
            n = sum(1 for g, v in mx.items()
                    if float(v) >= th or detect_pass(chk.get(g) or {}, min_detect, min_contrast))
            rec[f"usable:{ct}"] = n
            total += n
        assayable = [ct for ct in detail if rec[f"usable:{ct}"] >= min_markers]
        rec["n_types_assayable"] = len(assayable)
        rec["n_markers_usable"] = total
        rec["lost_types"] = ",".join(ct for ct in detail if rec[f"usable:{ct}"] < min_markers)
        rows.append(rec)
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


def calibrate_marker_expr(summary: dict, args, out: Path) -> dict:
    """用注释阶段的 marker_detail 离线标定 min_marker_expr。

    需要 summary 里逐 marker 记下的「簇间最大均值 / 最高检出率 / 中位检出率」——
    这三个数足以把闸门在原样本上重算一遍，不必再碰表达矩阵（所以还是秒级）。
    """
    detail = summary.get("marker_detail") or {}
    th = summary.get("thresholds") or {}
    if not detail:
        print("[info] summary 里没有 marker_detail，跳过 min_marker_expr 标定")
        return {}
    min_markers = int(th.get("min_markers") or 2)
    min_detect = float(th.get("min_marker_detect") or 0.05)
    min_contrast = float(th.get("min_contrast") or 3.0)
    cur = float(th.get("min_marker_expr") or args.current_marker_expr)

    # 网格必须盖住所有 marker 的最大均值：只扫到下界时，曲线右端会「凭空归零」，
    # 看起来像阈值再高也没代价——实际是那些 marker 早就掉下去了。
    all_mx = [float(v) for d in detail.values()
              for v in (d.get("max_cluster_mean") or {}).values()]
    top = max(all_mx) if all_mx else max(cur, 1.0)
    grid = np.arange(0.0, top * 1.05 + 1e-9, max(args.marker_step, 1e-3))
    curve = marker_curve(detail, grid, min_markers, min_detect, min_contrast)
    curve.to_csv(out / "calib_marker_expr.csv", index=False)

    def at(x: float) -> pd.Series:
        return curve.iloc[int(np.argmin(np.abs(curve["min_marker_expr"] - x)))]

    def lost_set(v) -> set[str]:
        # 读 CSV 时空串会变 NaN，内存里是空串：两种都当「没丢」
        return {s for s in str(v).split(",") if s and s not in ("nan", "None", "-")}

    now = at(cur)
    # 结论不变区间：把阈值往上推，直到第一次有谱系掉成「不可判定」为止。
    # 这个上限比「建议值」有用——它说明当前值还有多少余量，而不是换个数字。
    base = lost_set(now["lost_types"])
    ceiling, first_lost_above = cur, None
    for _, r in curve.iterrows():
        if r["min_marker_expr"] <= cur:
            continue
        if lost_set(r["lost_types"]) != base:
            first_lost_above = {"threshold": round(float(r["min_marker_expr"]), 4),
                                "types": sorted(lost_set(r["lost_types"]) - base)}
            break
        ceiling = float(r["min_marker_expr"])
    # 反方向：压低阈值能让哪些原本判不出的谱系重新进屋。live1 这类样本
    # （T_NK/B 全被表达门槛拦下）只有往低扫才看得出「差多少」。
    gains = []
    for ct in detail:
        if ct not in base:
            continue
        ok = curve[curve[f"usable:{ct}"] >= min_markers]
        if len(ok):
            hi = float(ok["min_marker_expr"].max())
            if hi < cur:
                gains.append({"type": ct, "becomes_assayable_at": round(hi, 4)})

    fig, axes = plt.subplots(1, 2, figsize=(10.6, 3.8))
    ax = axes[0]
    ax.step(curve["min_marker_expr"], curve["n_markers_usable"], where="post",
            color=SEQ(.6), lw=1.7, label="usable markers")
    ax.set_xlabel("min_marker_expr threshold")
    ax.set_ylabel("Usable markers (all lineages)")
    ax.axvline(cur, color=INK_2, lw=1.1, ls="--")
    # 只在真找到「再往上就掉类」的位置时画这条线。扫到网格上界都没掉过时，
    # 标一个数字会被读成临界值，可它其实只是「网格就到这儿」。
    if first_lost_above:
        ax.axvline(float(first_lost_above["threshold"]), color=WARM(.75), lw=1.3)
        ax.annotate(f" {first_lost_above['types'][0]} lost",
                    xy=(float(first_lost_above["threshold"]), ax.get_ylim()[1] * .5),
                    color=WARM(.75), fontsize=7.5, va="center", ha="right")
    ax2 = ax.twinx()
    ax2.step(curve["min_marker_expr"], curve["n_types_assayable"], where="post",
             color=SEQ(.35), lw=1.2, alpha=.85)
    ax2.set_ylabel("Assayable lineages", color=SEQ(.35), fontsize=9)
    ax2.tick_params(axis="y", colors=SEQ(.35), labelsize=8)
    ax2.set_yticks(range(int(curve["n_types_assayable"].min()),
                         int(curve["n_types_assayable"].max()) + 1))
    ax2.grid(False)
    for sp in ("top",):
        ax2.spines[sp].set_visible(False)
    ax.set_title(f"Marker gate · current {cur:g} keeps {int(now['n_types_assayable'])} lineages",
                 fontsize=10, loc="left")
    no_grid(ax)
    ax.grid(True, axis="y", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.text(cur, ax.get_ylim()[1] * .96, f" current {cur:g}", color=INK_2, fontsize=7.5, va="top")

    # 面板 B：每个 marker 一个点，按谱系分行。阈值竖线左边就是「被判为不可检出」的
    # 那批——比任何表格都直观地说明这个阈值切掉了谁。
    ax = axes[1]
    types = [ct for ct in detail if (detail[ct].get("max_cluster_mean") or {})]
    for i, ct in enumerate(types):
        mx = detail[ct]["max_cluster_mean"]
        chk = detail[ct].get("marker_check") or {}
        for g, v in mx.items():
            rescued = detect_pass(chk.get(g) or {}, min_detect, min_contrast)
            ax.scatter(float(v), i, s=34, zorder=3,
                       color=(SEQ(.62) if float(v) >= cur or rescued else MUTED),
                       marker=("D" if rescued and float(v) < cur else "o"),
                       edgecolors="#FFFFFF", linewidths=.7)
    ax.axvline(cur, color=INK_2, lw=1.1, ls="--")
    ax.set_yticks(range(len(types)))
    # 谱系名带下划线时比坐标轴还长，去掉下划线再看能省一大截左边距
    ax.set_yticklabels([t.replace("_", " ") for t in types], fontsize=7)
    ax.set_xlabel("Max cluster-mean expression per marker")
    ax.set_title("Which markers the gate removes · ◆ = rescued by detect rate",
                 fontsize=10, loc="left")
    no_grid(ax)
    ax.grid(True, axis="x", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    for a in (axes[0], axes[1]):
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    fig.tight_layout()
    # tight_layout 被右侧 twin 轴带偏，长谱系名会被画到画布外：留固定左边距兜住
    fig.subplots_adjust(left=0.135, right=0.885, wspace=0.62)
    _save(fig, out, "calib_marker_expr")
    plt.close(fig)

    print(f"[info] min_marker_expr {cur:g}：可用 marker {int(now['n_markers_usable'])} 个 · "
          f"可判定 {int(now['n_types_assayable'])} 类")
    if first_lost_above:
        print(f"[info] 上调到 {first_lost_above['threshold']:g} 时 "
              f"{'/'.join(first_lost_above['types'])} 会掉成不可判定")
    else:
        print(f"[info] 扫描区间 0–{ceiling:g} 内没有任何谱系掉出，阈值在中段基本不改变结论")
    for g in gains:
        print(f"[info] 把阈值降到 {g['becomes_assayable_at']:g} 及以下，{g['type']} 才会重新可判定")
    return {
        "current_min_marker_expr": cur,
        "min_markers": min_markers,
        "at_current": {"usable_markers": int(now["n_markers_usable"]),
                       "n_types_assayable": int(now["n_types_assayable"]),
                       "not_assayable": sorted(base)},
        "conclusion_ceiling": round(float(ceiling), 4),
        "headroom": round(float(ceiling) - cur, 4),
        # 扫描到上界都没掉过一类：这时 ceiling 是「网格边界」而不是真边界，
        # 报告里要说「区间内不变」，不能说成「4.9 是临界值」。
        "ceiling_is_scan_limit": first_lost_above is None,
        "first_lost_above": first_lost_above,
        "regain_below": gains,
        "marker_max_quantiles": {q: round(float(np.quantile(all_mx, q)), 3)
                                 for q in (0.05, 0.25, 0.5, 0.75, 0.95)} if all_mx else {},
        "method": ("replay the marker gate offline from annotation_summary.marker_detail: "
                   "absolute pass (max cluster mean ≥ threshold) or detect-rate rescue"),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", required=True,
                    help="注释阶段的 cluster_scores.csv")
    ap.add_argument("--out", default="runs/calib")
    ap.add_argument("--current", type=float, default=0.25,
                    help="当前使用的 min_margin（画竖线对照）")
    ap.add_argument("--grid-max", type=float, default=0.8)
    ap.add_argument("--grid-step", type=float, default=0.01)
    ap.add_argument("--summary", default="",
                    help="注释阶段的 annotation_summary.json；给了才做 min_marker_expr 标定")
    ap.add_argument("--current-marker-expr", type=float, default=1.0,
                    help="summary 里没有阈值时的兜底值，仅用于画对照线")
    ap.add_argument("--marker-step", type=float, default=0.05)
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

    # ---- min_marker_expr 标定：只要 summary 在，就把 marker 闸门也扫一遍。
    # 这一步失败不应该拖垮整份标定（margin 部分已经写盘了），所以单独兜住。
    if args.summary:
        sp = Path(args.summary)
        if not sp.exists():
            print(f"[info] 找不到 {sp.name}，跳过 min_marker_expr 标定")
        else:
            try:
                msum = json.loads(sp.read_text(encoding="utf-8"))
                marker = calibrate_marker_expr(msum, args, out)
            except Exception as exc:  # noqa: BLE001 - 附加标定，失败只记账
                print(f"[warn] min_marker_expr 标定跳过：{exc}")
                marker = {}
            if marker:
                summary["marker_expr"] = marker
                summary["files"] += ["calib_marker_expr.csv", "calib_marker_expr.png",
                                     "calib_marker_expr.pdf"]
    else:
        print("[info] 未提供 --summary，只标定 min_margin")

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
