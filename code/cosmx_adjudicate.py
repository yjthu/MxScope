#!/usr/bin/env python3
"""双方法裁决：marker 秩打分 + 参考图谱转移。

规则（保守优先）：
  1) marker 给出明确标签（margin ≥ 阈值）           -> 采用 marker，tier=high
  2) marker 为 Unresolved，但参考转移给出可判定谱系   -> 采用参考，tier=low
  3) 两法冲突（都明确且不同）                        -> 保留 marker，tier=conflict 并标记待查
  4) 两法都无法判定                                  -> Unresolved

产出最终簇标签、细胞构成与待查清单。
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd


def _figures(out: Path, res, comp, min_margin: float,
             transfer_used: bool = True) -> list[str]:
    """证据图 + 最终构成条形。

    参考转移通过质量门时画二维散点（margin × share，离群点=需复核的簇）；
    转移结果是噪声时（每簇 share 都不到 50%，纵轴只在 0.16–0.33 之间抖动）
    这张散点会假装有信息量，改画一维 lollipop：按 margin 排序、颜色即判定
    层级，直接回答「哪些簇判得稳」。
    """
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from plotstyle import save as _save, setup as _setup
    except Exception as exc:  # noqa: BLE001 - 没装 matplotlib 不影响裁决结果
        print(f"[warn] 跳过图（matplotlib 不可用：{exc}）", file=sys.stderr, flush=True)
        return []
    _setup()
    plt.rcParams["font.family"] = "DejaVu Sans"
    plt.rcParams["axes.unicode_minus"] = False
    import matplotlib.patheffects as _pe
    from plotstyle import BAD, OK, WARN, PALETTE, MUTED
    colors = {"high": OK, "medium": WARN, "conflict": BAD,
              "low": PALETTE[1], "none": MUTED}
    files: list[str] = []
    import numpy as _np

    share_max = float(res["transfer_share"].max()) if len(res) else 0.0
    informative = bool(transfer_used) and share_max >= 0.5

    if informative:
        fig, ax = plt.subplots(figsize=(6.4, 4.3), dpi=140)
        for tier, g in res.groupby("tier"):
            ax.scatter(g["marker_margin"], g["transfer_share"],
                       s=_np.clip(g["n"].astype(float) / 25, 30, 300),
                       color=colors.get(tier, "#888"), alpha=.75,
                       edgecolor="white", linewidth=.9, label=f"{tier} (n={len(g)})")
        for _, r in res.iterrows():
            ax.annotate(str(r["leiden"]),
                        (r["marker_margin"], r["transfer_share"]),
                        fontsize=6.5, ha="center", va="center", color="#1f1a26",
                        path_effects=[_pe.withStroke(linewidth=2.4, foreground="white")])
        ax.axvline(min_margin, ls="--", lw=1, color="#6b6577")
        ax.axhline(0.5, ls=":", lw=1, color="#6b6577")
        ax.text(0.99, 0.5, "share 0.5 ", transform=ax.get_yaxis_transform(),
                fontsize=6.5, color="#6b6577", ha="right", va="bottom")
        ax.set_xlabel("marker margin (top1 - top2 z-score)", fontsize=8)
        ax.set_ylabel("reference transfer share", fontsize=8)
        ax.set_title("Adjudication evidence per cluster (size = cells)", fontsize=9)
        ax.tick_params(labelsize=7)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.legend(fontsize=6.5, title="tier", title_fontsize=6.5, frameon=False,
                  loc="center left", bbox_to_anchor=(1.01, .5))
        fig.tight_layout()
    else:
        order = res.sort_values("marker_margin").reset_index(drop=True)
        n_c = len(order)
        fig, ax = plt.subplots(figsize=(7.4, max(2.4, .46 * n_c + 1.6)), dpi=140)
        y = _np.arange(n_c)
        ax.hlines(y, 0, order["marker_margin"], color="#DCD5E6", lw=1.3, zorder=1)
        for tier, g in order.groupby("tier"):
            idx = order.index[order["tier"] == tier]
            ax.scatter(order.loc[idx, "marker_margin"], idx,
                       s=_np.clip(order.loc[idx, "n"].astype(float) / 25, 34, 300),
                       color=colors.get(tier, "#888"), alpha=.85, zorder=3,
                       edgecolor="white", linewidth=1.0, label=f"{tier} ({len(idx)})")
        ax.axvline(min_margin, ls="--", lw=1.2, color=BAD)
        ax.text(min_margin, n_c - .35, " min margin", fontsize=7, color=BAD,
                va="top")
        ax.set_yticks(y)
        ax.set_yticklabels([f"{int(r['leiden'])} \u00b7 {r['final']}"
                            for _, r in order.iterrows()], fontsize=8)
        for i, r in order.iterrows():
            ax.annotate(f"{int(r['n']):,}", (r["marker_margin"], i),
                        xytext=(9, 0), textcoords="offset points",
                        va="center", fontsize=7, color="#3D3548")
        ax.set_xlim(0, float(order["marker_margin"].max()) * 1.22 or 1.0)
        ax.set_ylim(-.7, n_c - .3)
        ax.set_xlabel("marker margin (top1 - top2 z-score)", fontsize=8.5)
        ax.set_ylabel("Leiden cluster \u00b7 final label", fontsize=8.5)
        ax.set_title("Marker evidence per cluster \u00b7 size = cells\n"
                     "reference transfer not used (below confidence gate)",
                     fontsize=9, loc="left")
        ax.tick_params(labelsize=7.5)
        ax.grid(False, axis="y")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.legend(fontsize=7, title="tier", title_fontsize=7, frameon=False,
                  ncol=2, loc="upper left", bbox_to_anchor=(0, -.14),
                  handletextpad=.4, columnspacing=1.2)
        fig.tight_layout()
    _save(fig, out, "adjudication_evidence")
    plt.close(fig)
    files.append("adjudication_evidence.png")

    if len(comp):
        n = len(comp)
        fig, ax = plt.subplots(figsize=(6.0, 0.42 * n + 1.1), dpi=140)
        y = _np.arange(n)[::-1]
        ax.barh(y, comp["n"], color=PALETTE[0], alpha=.9, height=.62)
        ax.set_yticks(y)
        ax.set_yticklabels(comp["final"], fontsize=7.5)
        top = float(comp["n"].max()) or 1.0
        for yy, (cnt, pct) in zip(y, zip(comp["n"], comp["pct"])):
            ax.text(cnt + top * .015, yy, f"{int(cnt):,}  ({pct:.1f}%)",
                    va="center", fontsize=7)
        ax.set_xlim(0, top * 1.28)
        ax.set_xlabel("cells", fontsize=8)
        ax.set_title("Final composition after adjudication", fontsize=9)
        ax.tick_params(axis="x", labelsize=7)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.grid(axis="x", color="#eee9f2", lw=.8)
        ax.set_axisbelow(True)
        fig.tight_layout()
        _save(fig, out, "final_composition")
        plt.close(fig)
        files.append("final_composition.png")
    return files


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--marker", required=True, help="cluster_scores.csv")
    # 参考转移可以是「没跑」（没有可用的参考图谱、物种不匹配、纯离线部署）。
    # 这种情况不该让整条主线陪葬：没有转移证据就退回只用 marker 裁决。
    ap.add_argument("--transfer", default="",
                    help="labeltransfer_by_cluster.csv；为空=只用 marker 证据")
    ap.add_argument("--out", default="runs/adjudicated")
    ap.add_argument("--min-margin", type=float, default=0.25)
    # 这两个阈值以前只存在于平台参数面板里、脚本根本收不到（白名单把它们丢掉），
    # 等于两个假开关。这里补成真参数：
    #   strong-margin      marker 边距高到这个程度时，参考转移给出不同结论也不判「冲突」
    #   min-transfer-share 转移 share 低于该值视为「无信号」，不参与裁决
    ap.add_argument("--strong-margin", type=float, default=0.5,
                    help="marker 边距 ≥ 该值时视为强证据，与转移不一致也不判冲突")
    ap.add_argument("--min-transfer-share", type=float, default=0.25,
                    help="转移 share 低于该值视为无信号，不参与裁决")
    ap.add_argument("--types", default="",
                    help="逗号分隔，允许的谱系白名单；为空则不做限制")
    ap.add_argument("--marker-only", action="store_true",
                    help="显式声明「只做 marker 注释」：跳过参考转移与双方法裁决。"
                         "与「忘了传 --transfer」区分开，summary 里会记 mode")
    args = ap.parse_args()
    marker_only = bool(args.marker_only)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    mk = pd.read_csv(args.marker, index_col=0)
    mk.index = mk.index.astype(str)
    mk.index.name = "leiden"
    mk = mk.rename(columns={"label": "marker_label"})
    if args.transfer and Path(args.transfer).is_file():
        tr = pd.read_csv(args.transfer).astype({"leiden": str}).set_index("leiden")
        keep = [c for c in ["label", "share", "coarse", "agree", "reliable"]
                if c in tr.columns]
        tr = tr[keep].rename(
            columns={"label": "transfer_label", "share": "transfer_share",
                     "coarse": "transfer_coarse", "agree": "transfer_agree",
                     "reliable": "transfer_reliable"})
        if "transfer_reliable" not in tr.columns:
            tr["transfer_reliable"] = True
        # 转移结果没通过质量门时（panel 与参考重叠太少 / 组织不匹配），
        # 它的标签照样是噪声：不能拿它判类别，也不能拿它报 conflict。
        n_bad = int((~tr["transfer_reliable"].astype(bool)).sum())
        if n_bad == len(tr):
            print("[warn] 参考转移全部未通过质量门，裁决只用 marker 证据", flush=True)
        elif n_bad:
            print(f"[warn] {n_bad}/{len(tr)} 个簇的参考转移未通过质量门，这些簇忽略转移证据",
                  flush=True)
        transfer_used = bool(tr["transfer_reliable"].astype(bool).any())
    else:
        if marker_only:
            print("[info] 配置为 marker_only：跳过参考转移与双方法裁决，"
                  "最终标签直接采用 marker 注释", flush=True)
        else:
            print("[warn] 没有参考转移结果，裁决只用 marker 证据（tier 最高 high）", flush=True)
        tr = pd.DataFrame(index=pd.Index([], name="leiden"),
                          columns=["transfer_label", "transfer_share",
                                   "transfer_coarse", "transfer_agree",
                                   "transfer_reliable"])
        transfer_used = False

    df = mk.join(tr, how="outer")
    allowed = {t.strip() for t in args.types.split(",") if t.strip()} or None

    rows = []
    for g, r in df.iterrows():
        marker_label = str(r["marker_label"]) if pd.notna(r.get("marker_label")) else "Unresolved"
        margin = float(r.get("margin", 0.0)) if pd.notna(r.get("margin")) else 0.0
        tcoarse = str(r.get("transfer_coarse")) if pd.notna(r.get("transfer_coarse")) else "Other"
        tshare = float(r.get("transfer_share")) if pd.notna(r.get("transfer_share")) else 0.0
        if not bool(r.get("transfer_reliable", True)):
            tcoarse = "Other"
        # share 太低 = 参考图谱没给出明确信号：这种簇的转移标签不参与裁决，
        # 但数据仍留在表里，报告才能说明「为什么这一簇没采用转移结论」。
        elif tshare < args.min_transfer_share:
            tcoarse = "Other"
        if allowed and tcoarse not in allowed:
            tcoarse = "Other"

        if marker_label != "Unresolved" and margin >= args.min_margin:
            if tcoarse not in ("Other",) and tcoarse != marker_label:
                if margin >= args.strong_margin:
                    # 强证据优先：边距足够高时以 marker 为准，不再标成「冲突」
                    final, tier, note = (marker_label, "high",
                                         f"强证据 margin {margin:.2f}≥{args.strong_margin}；"
                                         f"transfer={tcoarse}")
                else:
                    final, tier, note = marker_label, "conflict", f"marker={marker_label} vs transfer={tcoarse}"
            else:
                final, tier, note = marker_label, "high", ""
        elif marker_label != "Unresolved":
            final, tier, note = marker_label, "medium", "margin 偏低"
        elif tcoarse not in ("Other", "Unresolved"):
            final, tier, note = tcoarse, "low", f"marker 未决，参考判为 {r.get('transfer_label')}"
        else:
            final, tier, note = "Unresolved", "none", "两法均无法判定"

        rows.append({"leiden": g, "n": int(r.get("n_cells", r.get("n", 0))),
                     "marker_label": marker_label, "marker_margin": round(margin, 3),
                     "transfer_label": r.get("transfer_label"),
                     "transfer_share": round(float(r.get("transfer_share", 0.0)), 4),
                     "final": final, "tier": tier, "note": note})

    res = pd.DataFrame(rows).sort_values("leiden", key=lambda s: s.astype(int))
    res.to_csv(out / "adjudication.csv", index=False)

    comp = res.groupby("final", as_index=False)["n"].sum().sort_values("n", ascending=False)
    comp["pct"] = (comp["n"] / comp["n"].sum() * 100).round(1)
    comp.to_csv(out / "final_composition.csv", index=False)

    tier_comp = res.groupby("tier", as_index=False)["n"].sum()
    figs = _figures(out, res, comp, args.min_margin, transfer_used)
    summary = {
        "figures": figs,
        "rules": {"min_margin": args.min_margin},
        # marker_only 是用户的选择（跳过 CellTypist），transfer_used=False 也可能是
        # 「图谱没跑成」。报告必须分得清这两件事，所以两个字段都写。
        "mode": "marker_only" if marker_only else "dual",
        "marker_only": marker_only,
        "transfer_used": transfer_used,
        "composition": comp.to_dict(orient="records"),
        "by_tier": tier_comp.to_dict(orient="records"),
        "conflicts": res[res["tier"] == "conflict"][["leiden", "note"]].to_dict(orient="records"),
    }
    with open(out / "adjudication_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    print("===== 裁决明细 =====")
    for _, r in res.iterrows():
        print(f"  {r['leiden']:>3} n={r['n']:>7,}  marker={r['marker_label']:<22s}"
              f"(m={r['marker_margin']:.2f})  transfer={str(r['transfer_label'])[:26]:<26s}"
              f"  -> {r['final']:<22s} [{r['tier']}] {r['note']}")
    print("\n===== 最终构成 =====")
    for _, r in comp.iterrows():
        print(f"  {r['final']:<24s} {r['n']:>8,}  {r['pct']:5.1f}%")
    print(f"\n[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
