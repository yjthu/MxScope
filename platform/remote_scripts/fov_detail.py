#!/usr/bin/env python3
"""单视野细查：把分析粒度从「全片」降到「某一个 FOV」。

前面两个 FOV 模块都是全量口径（拼接校验看所有视野的坐标一致性，低深度看所有
视野的占比分布）。实际排查时经常是反过来：先在总览里看到某个视野异常，然后想
只看它——这一个视野的细胞深度分布、面积、背景、以及它在全片里排第几。

参数 ``--fov`` 留空时不报错，而是自动挑「最可疑的若干视野」（低深度占比最高），
这样即使还不知道该看哪个视野也能直接跑。

口径（全部来自原始 metadata，不依赖聚类与注释）：
  * 低深度阈值：全片每细胞 nCount_RNA 的 P5
  * per-FOV：细胞数、深度中位数/四分位、低深度占比、背景（propNegativeCellAvg）、
    面积中位数、基因数中位数
  * 选中视野额外给出：在全部 FOV 中的排名与百分位、与全片中位数的比值

输出：
  fov_detail.csv       选中视野的逐项指标
  fov_vs_all.csv       选中视野 vs 全片中位数
  fov_all_fovs.csv     全部视野的指标（便于自己排序）
  fov_locate.png       全片细胞（灰）上高亮选中视野（紫）
  fov_zoom_<id>.png    选中视野内部，按测序深度着色
  fov_vs_all.png       选中视野与全片的深度分布对比
  fov_detail.json      摘要（前端读这个）
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import re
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
from plotstyle import BAD, INK_2, PALETTE, SEQ_NAME, WARN, no_grid  # noqa: E402
_setup()


# 图内文字统一英文，字体用 matplotlib 自带的 DejaVu Sans：
# 不依赖机器上装没装中文字体，Linux/Windows 出图一致。
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["axes.unicode_minus"] = False

MAX_ZOOM_FIGS = 4          # 最多为几个视野单独出图，避免产物爆炸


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


def _parse_fovs(raw: str) -> list[int]:
    """把 '14'、'14,15'、'F14 F15'、'fov_14' 统一解析成整数列表。"""
    if not raw:
        return []
    out: list[int] = []
    for tok in re.split(r"[,\s;，、]+", str(raw).strip()):
        if not tok:
            continue
        m = re.search(r"\d+", tok)
        if m:
            v = int(m.group())
            if v not in out:
                out.append(v)
    return out


def _per_fov(df: pd.DataFrame, cnt: str, area: str | None, negp: str | None,
             nfeat: str | None, thr: float) -> pd.DataFrame:
    df = df.copy()
    df["_low"] = df[cnt] < thr
    agg = {"n_cells": ("fov", "size"),
           "counts_med": (cnt, "median"),
           "counts_p25": (cnt, lambda s: s.quantile(.25)),
           "counts_p75": (cnt, lambda s: s.quantile(.75)),
           "low_frac": ("_low", "mean")}
    if area:
        agg["area_med"] = (area, "median")
    if negp:
        agg["neg_frac"] = (negp, "mean")
    if nfeat:
        agg["nfeature_med"] = (nfeat, "median")
    per = df.groupby("fov").agg(**agg).reset_index()
    per["low_frac"] = (per["low_frac"] * 100).round(2)
    return per


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True, help="原始数据目录（含 metadata_file.csv）")
    ap.add_argument("--out", required=True)
    ap.add_argument("--fov", default="", help="视野号，逗号分隔；留空=自动挑最可疑的 5 个")
    ap.add_argument("--top", type=int, default=5, help="自动挑选时的视野个数")
    ap.add_argument("--pct", type=float, default=5.0, help="低深度分位点（默认 P5）")
    ap.add_argument("--max_points", type=int, default=60000, help="总览散点抽稀上限")
    args = ap.parse_args()

    root = Path(args.dir).resolve()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    # 同一模块固定写到同一个目录，换视野重跑时旧的 fov_zoom_*.png 会残留，
    # 列表里就会同时出现两次运行的图，容易误读成「本次分析了这两个视野」。
    for stale in out.glob("fov_zoom_*.png"):
        stale.unlink(missing_ok=True)
    meta_p = _find(root, "metadata_file.csv")
    if not meta_p:
        print(f"[error] 未找到 metadata_file.csv（{root}）")
        return 2

    cols = pd.read_csv(meta_p, nrows=0).columns
    fcol = _pick(cols, "fov")
    cnt = _pick(cols, "nCount_RNA", "nCount")
    area = _pick(cols, "Area.um2", "Area")
    negp = _pick(cols, "propNegativeCellAvg")
    nfeat = _pick(cols, "nFeature_RNA", "nFeature")
    gx = _pick(cols, "CenterX_global_px", "CenterX_local_px")
    gy = _pick(cols, "CenterY_global_px", "CenterY_local_px")
    if not (fcol and cnt):
        print("[error] metadata 缺少 fov 或 nCount_RNA 列")
        return 3

    keep = [c for c in (fcol, cnt, area, negp, nfeat, gx, gy) if c]
    df = pd.read_csv(meta_p, usecols=keep, low_memory=False).rename(columns={fcol: "fov"})
    df["fov"] = pd.to_numeric(df["fov"], errors="coerce")
    df = df[df["fov"].notna()].copy()
    df["fov"] = df["fov"].astype(int)

    thr = float(df[cnt].quantile(args.pct / 100))
    per = _per_fov(df, cnt, area, negp, nfeat, thr).sort_values("counts_med").reset_index(drop=True)
    per.to_csv(out / "fov_all_fovs.csv", index=False)

    # 排名：深度从高到低（1=最深），低深度占比从低到高（1=最干净）
    per["rank_counts"] = per["counts_med"].rank(ascending=False, method="min").astype(int)
    per["rank_low"] = per["low_frac"].rank(ascending=True, method="min").astype(int)
    idx = per.set_index("fov")

    selected = _parse_fovs(args.fov)
    auto_pick = not selected
    all_fovs = [int(v) for v in per["fov"].tolist()]
    if auto_pick:
        selected = [int(v) for v in per.sort_values("low_frac", ascending=False)["fov"].head(args.top)]
    missing = [f for f in selected if f not in idx.index]
    selected = [f for f in selected if f in idx.index]
    if not selected:
        print(f"[error] 指定的视野都不在数据里（可用 {len(all_fovs)} 个：{all_fovs[:8]}…）")
        return 4

    g_counts = float(df[cnt].median())
    g_low = float(df[cnt].lt(thr).mean() * 100)

    items = []
    g_low_frac = g_low / 100.0 if g_low else 0.0
    for f in selected:
        r = idx.loc[f]
        low_frac = float(r["low_frac"])
        # 用「相对全片的倍数」判，不用固定的 10%：不同样本整体水平差很多，
        # 一刀切 10% 会把 9.5%（是全局 2 倍多）误判成「与全片相当」。
        ratio_low = (low_frac / 100.0 / g_low_frac) if g_low_frac > 0 else 0.0
        verdict = []
        if ratio_low >= 2 and float(r["counts_med"]) < g_counts * 0.8:
            verdict.append("overall low (depth and low-depth share both worse)")
        elif ratio_low >= 2:
            verdict.append("locally low (a few cells drag the field down)")
        elif ratio_low >= 1.4:
            verdict.append("slightly below the slide average")
        if negp and float(r.get("neg_frac", 0)) > 0.02:
            verdict.append("high background (elevated negative-probe share)")
        if float(r["n_cells"]) < per["n_cells"].median() * 0.5:
            verdict.append("few cells (field edge or missing tissue)")
        items.append({
            "fov": f,
            "n_cells": int(r["n_cells"]),
            "counts_med": round(float(r["counts_med"]), 1),
            "counts_p25": round(float(r["counts_p25"]), 1),
            "counts_p75": round(float(r["counts_p75"]), 1),
            "low_frac": round(low_frac, 2),
            "low_ratio": round(ratio_low, 2),
            "neg_frac": round(float(r["neg_frac"]), 4) if negp else None,
            "area_med": round(float(r["area_med"]), 1) if area else None,
            "nfeature_med": round(float(r["nfeature_med"]), 1) if nfeat else None,
            "rank_counts": int(r["rank_counts"]),
            "rank_low": int(r["rank_low"]),
            "vs_all_counts": round(float(r["counts_med"]) / g_counts, 2) if g_counts else None,
            "verdict": "；".join(verdict) if verdict else "comparable to the whole slide",
        })

    pd.DataFrame(items).to_csv(out / "fov_detail.csv", index=False)
    pd.DataFrame([{
        "fov": "All FOVs", "n_cells": int(len(df)), "counts_med": round(g_counts, 1),
        "low_frac": round(g_low, 2),
        "neg_frac": round(float(df[negp].mean()), 4) if negp else None,
        "area_med": round(float(df[area].median()), 1) if area else None,
    }] + items).to_csv(out / "fov_vs_all.csv", index=False)

    # ---- 图 1：全片视野定位（灰=其它细胞，紫=选中视野）----
    try:
        if gx and gy:
            step = max(1, len(df) // max(1, args.max_points))
            s = df.iloc[::step]
            sel_mask = s["fov"].isin(selected)
            dx = float(df[gx].max() - df[gx].min()) or 1.0
            dy = float(df[gy].max() - df[gy].min()) or 1.0
            fig_w = 5.6
            fig_h = min(9.4, max(3.0, fig_w * dy / dx))
            fig, ax = plt.subplots(figsize=(fig_w, fig_h))
            ax.scatter(s.loc[~sel_mask, gx], s.loc[~sel_mask, gy], s=1.0,
                       c="#DED8E6", linewidths=0, label="other FOVs",
                       rasterized=True)
            ax.scatter(s.loc[sel_mask, gx], s.loc[sel_mask, gy], s=5.5,
                       c=PALETTE[0], linewidths=0, zorder=5,
                       label="selected FOV", rasterized=True)
            # 用虚线框圈出选中视野的范围，标号放在框上方（1/80 的点太小，不加框看不出来）
            pad = max(dx, dy) * 0.012
            for f in selected[:12]:
                sub = df[df["fov"] == f]
                if not len(sub):
                    continue
                x0, x1 = float(sub[gx].min()), float(sub[gx].max())
                y0, y1 = float(sub[gy].min()), float(sub[gy].max())
                ax.add_patch(plt.Rectangle((x0 - pad, y0 - pad), (x1 - x0) + 2 * pad,
                                           (y1 - y0) + 2 * pad, fill=False,
                                           ec=PALETTE[0], lw=1.1, ls="--", zorder=4))
                ax.annotate(f"F{f}", ((x0 + x1) / 2, y0 - 2.2 * pad), fontsize=8,
                            color=PALETTE[0], ha="center", va="bottom", zorder=6,
                            fontweight="bold")
            no_grid(ax)
            ax.invert_yaxis()
            ax.set_aspect("equal")
            x_lo, x_hi = float(df[gx].min()), float(df[gx].max())
            y_lo, y_hi = float(df[gy].min()), float(df[gy].max())
            ax.set_xlim(x_lo - .02 * dx, x_hi + .02 * dx)
            ax.set_ylim(y_hi + .02 * dy, y_lo - .02 * dy)
            ax.set_title(f"Selected FOV {', '.join('F%d' % f for f in selected[:4])}"
                         f" within the slide")
            ax.set_xlabel("global x (px)")
            ax.set_ylabel("global y (px)")
            ax.set_xticks(ax.get_xticks()[::2])
            # 图例放两块组织之间的空白处，压在细胞点上会看不清
            ax.legend(frameon=False, fontsize=8, markerscale=4,
                      loc="center right", labelcolor=INK_2)
            _save(fig, out, "fov_locate")
            plt.close(fig)
    except Exception as exc:  # noqa: BLE001
        print(f"[warn] 定位图跳过：{exc}", flush=True)

    # ---- 图 2：单个视野内部（按深度着色）----
    for f in selected[:MAX_ZOOM_FIGS]:
        try:
            sub = df[df["fov"] == f]
            if not (gx and gy) or len(sub) < 10:
                continue
            sx = float(sub[gx].max() - sub[gx].min()) or 1.0
            sy = float(sub[gy].max() - sub[gy].min()) or 1.0
            side = 4.6
            fig, ax = plt.subplots(figsize=(side, max(3.2, min(6.4, side * sy / sx))))
            vmax = float(np.nanpercentile(sub[cnt], 99)) or 1.0
            sc = ax.scatter(sub[gx], sub[gy], c=sub[cnt], s=7, cmap=SEQ_NAME,
                            linewidths=0, vmin=0, vmax=vmax, alpha=.9)
            no_grid(ax)
            ax.invert_yaxis()
            ax.set_aspect("equal")
            ax.set_title(f"FOV {f} · {len(sub):,} cells · median "
                         f"{sub[cnt].median():.0f} transcripts")
            ax.set_xlabel("global x (px)")
            ax.set_ylabel("global y (px)")
            cb = fig.colorbar(sc, ax=ax, shrink=.72, pad=.02)
            cb.set_label("nCount_RNA", fontsize=9)
            cb.outline.set_visible(False)
            cb.ax.tick_params(labelsize=8, length=2.5)
            _save(fig, out, f"fov_zoom_{f}.png")
            plt.close(fig)
        except Exception as exc:  # noqa: BLE001
            print(f"[warn] FOV {f} 内部图跳过：{exc}", flush=True)

    # ---- 图 3：选中视野 vs 全片的深度分布 ----
    try:
        fig, ax = plt.subplots(figsize=(7.4, 3.5))
        top = np.nanpercentile(df[cnt], 99.5) or 1.0
        bins = np.linspace(0, top, 60)
        ax.hist(np.clip(df[cnt], 0, top), bins=bins, density=True,
                color="#E2DCE9",
                label=f"whole slide (median {g_counts:.0f})")
        colors = PALETTE
        for i, f in enumerate(selected[:4]):
            sub = df[df["fov"] == f]
            ax.hist(np.clip(sub[cnt], 0, top), bins=bins, density=True, histtype="step",
                    lw=1.5, color=colors[i % len(colors)],
                    label=f"FOV {f} (median {sub[cnt].median():.0f})")
        ax.axvline(thr, color=BAD, ls=(0, (4, 3)), lw=1.2,
                   label=f"low-depth cutoff {thr:.0f}")
        ax.set_xlabel("nCount_RNA per cell (clipped at slide P99.5)")
        ax.set_ylabel("Density")
        # 一次讲清「这一视野比全片差多少」，读者不用自己对两个中位数
        ratios = [df.loc[df["fov"] == f, cnt].median() / max(g_counts, 1)
                  for f in selected[:4] if (df["fov"] == f).any()]
        sub_t = (" · FOV depth = "
                 + ", ".join(f"{r:.2f}\u00d7" for r in ratios) + " of slide"
                 if ratios else "")
        ax.set_title(f"Depth distribution · selected FOV vs whole slide{sub_t}",
                     fontsize=11)
        ax.legend(frameon=False, fontsize=8, labelcolor=INK_2)
        fig.tight_layout()
        _save(fig, out, "fov_vs_all")
        plt.close(fig)
    except Exception as exc:  # noqa: BLE001
        print(f"[warn] 深度对比图跳过：{exc}", flush=True)

    report = {
        "selected_fovs": selected,
        "auto_pick": auto_pick,
        "missing_fovs": missing,
        "n_fov_total": int(len(all_fovs)),
        "n_cells": int(len(df)),
        "low_threshold": round(thr, 1),
        "low_pct": args.pct,
        "global": {"counts_med": round(g_counts, 1), "low_frac": round(g_low, 2)},
        "items": items,
        "worst_fovs": [{"fov": int(r["fov"]), "low_frac": float(r["low_frac"]),
                        "counts_med": float(r["counts_med"])}
                       for _, r in per.sort_values("low_frac", ascending=False).head(5).iterrows()],
        "files": sorted(p.name for p in out.glob("*")),
    }
    with open(out / "fov_detail.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, ensure_ascii=False, indent=1)
    print(f"[ok] {'自动挑选' if auto_pick else '指定'}视野 {selected} · "
          f"全片中位深度 {g_counts:.0f} · 输出 {out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
