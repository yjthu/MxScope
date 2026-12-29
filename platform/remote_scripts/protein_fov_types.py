#!/usr/bin/env python3
"""FOV 级视野分型：这片组织里有多少种「视野」，各自什么组成。

为什么不是细胞级

niche 回答的是「一个细胞的邻居是什么」，视野分型回答的是「这一块视野整体
长什么样」。多切片/TMA 上常看到三类区域：肿瘤实性区（上皮为主、免疫少）、
间质区（基质/内皮为主）、免疫浸润区（免疫占比高）。把每个视野的区室组成
聚成几类，才能按「视野类型」去比较切片之间、处理之间的差异。

FOV 可能非常多（几百到上千），所以

* 逐视野计算，复杂度只与视野内细胞数相关，不做跨视野的两两距离；
* 默认按细胞数取前 ``--max-fov`` 个（稀疏视野既算不准也没什么可说）；
* 支持 ``--fovs`` 只算指定视野（逗号分隔），其余视野原样跳过。

用法::

    python protein_fov_types.py --dir <样本目录> --out <输出目录> [--fovs 3,7,12]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cosmx_platform.services import protein, protein_style as PS  # noqa: E402

# 一个视野的组成向量：各区室占比 + 总密度（相对全片）
FEATURES = ["Epithelial", "Immune", "Stromal", "Endothelial", "Other"]


def analyse(bundle: protein.ProteinBundle, k_fov_type: int = 3,
            min_cells: int = 40, max_fov: int = 200,
            pos_pct: float = 80.0, thr_mode: str = "percentile",
            fovs: set[str] | None = None, seed: int = 0
            ) -> tuple[dict, pd.DataFrame]:
    if not {"x_local", "y_local"} <= set(bundle.cells.columns):
        raise ValueError("缺少细胞坐标，算不了视野分型。")

    lab, avail = protein.assign_compartments(bundle, thr_mode, pos_pct)
    cell = bundle.cells.reset_index(drop=True)
    fov_s = cell["fov"].astype(str).to_numpy()

    fov_total = int(pd.unique(fov_s).size)
    if fovs:
        keep = np.isin(fov_s, np.array(sorted(fovs), dtype=object))
        if not keep.any():
            raise ValueError(f"指定的 FOV 在导出里一个都找不到：{sorted(fovs)[:6]}…")
        cell = cell.loc[keep].reset_index(drop=True)
        lab = lab[keep]
        fov_s = fov_s[keep]

    counts = pd.Series(fov_s).value_counts()
    picked = [str(f) for f in counts.index if counts[f] >= min_cells][:max_fov]
    if not picked:
        raise ValueError(f"没有 ≥{min_cells} 个细胞的视野。")

    rows = []
    for f in picked:
        sel = np.flatnonzero(fov_s == f)
        sub = lab[sel]
        row = {"fov": f, "n_cells": int(len(sel))}
        for c in FEATURES:
            row[c] = round(float((sub == c).mean()), 4) if c in avail or c == "Other" else 0.0
        rows.append(row)
    fov_df = pd.DataFrame(rows)
    if fov_df["n_cells"].sum() < 200:
        raise ValueError("入选视野的细胞总数太少，无法做视野分型。")

    # 特征：组成向量（和=1）+ 密度（细胞/视野，取对数后 z）
    # 密度单独作为一维：两个同样「上皮为主」的视野，一个 200 个细胞、一个 20000
    # 个细胞，生物学含义完全不同，不放进特征里就会被当成同一类。
    feat = fov_df[FEATURES].to_numpy(float)
    dens = np.log10(fov_df["n_cells"].to_numpy(float))
    z = (feat - feat.mean(axis=0)) / np.where(feat.std(axis=0) > 1e-9, feat.std(axis=0), 1)
    dz = (dens - dens.mean()) / (dens.std() or 1)
    X = np.hstack([z * 0.8, dz.reshape(-1, 1) * 0.6])   # 组成权重略高

    from sklearn.cluster import KMeans
    # 视野太少时聚类没有意义：2 个点也能被 k-means 硬分成 2 类，
    # 但那就是「每个视野一类」，看不出类型结构，反而误导
    enough = len(fov_df) >= 8
    kk = int(max(1, min(k_fov_type, len(fov_df)))) if enough else 1
    km = KMeans(n_clusters=kk, n_init=20, random_state=seed).fit(X)
    fov_df["type"] = km.labels_
    fov_df["density"] = np.round(fov_df["n_cells"] / (fov_df["n_cells"].mean() or 1), 3)

    types = []
    for c in range(kk):
        sel = fov_df["type"] == c
        mix = fov_df.loc[sel, FEATURES].mean().sort_values(ascending=False)
        types.append({
            "type": int(c),
            "n_fov": int(sel.sum()),
            "n_cells": int(fov_df.loc[sel, "n_cells"].sum()),
            "median_cells": int(fov_df.loc[sel, "n_cells"].median()),
            "dominant": str(mix.index[0]),
            "dominant_frac": round(float(mix.iloc[0]), 3),
            "mix": {b: round(float(v), 3) for b, v in mix.items()},
        })
    types.sort(key=lambda t: -t["n_cells"])
    top = types[0]
    summary = {
        "synthetic": False,
        "status": "OK",
        "n_fov_total": fov_total,
        "n_fov_used": int(len(fov_df)),
        "n_cells": int(fov_df["n_cells"].sum()),
        "k_fov_type": kk,
        "fov_types": types,
        "top_type": (f"{top['dominant']} 主导的视野（{top['n_fov']} 个视野，"
                     f"{top['n_cells']} 个细胞）"),
        "top_type_en": (f"FOVs dominated by {top['dominant']} "
                        f"({top['n_fov']} FOVs, {top['n_cells']} cells)"),
        "min_cells_per_fov": min_cells,
        "max_fov": max_fov,
        "fov_selection": ("user-specified" if fovs else "top by cell count"),
        "clustered": bool(enough),
        "note": ("" if enough else
                 f"视野只有 {len(fov_df)} 个（少于 8 个），不做视野分型；"
                 "左图改为逐视野组成，需要类型划分请放宽视野过滤或调低最少细胞数。"),
        "note_en": ("" if enough else
                    f"Only {len(fov_df)} FOVs (fewer than 8): FOV types are not "
                    "clustered. The figure shows per-FOV composition instead."),
        "method": ("per-FOV compartment composition + log density → z → k-means "
                   "over FOVs"),
        "caveat": "视野类型是组成上的相似，不是病理分区；视野是固定大小的取景框，"
                  "一个类型可能横跨解剖结构边界。",
        "caveat_en": "FOV types are composition-based similarity, not pathological "
                     "regions; a tile is a fixed field of view and can straddle "
                     "anatomical boundaries.",
    }
    return summary, fov_df


def _plot(fov_df: pd.DataFrame, summary: dict, out: Path) -> list[Path]:
    order = {t["type"]: i for i, t in enumerate(summary["fov_types"])}
    colors = {t: PS.PALETTE[i % len(PS.PALETTE)] for t, i in order.items()}
    k = summary["k_fov_type"]
    fig = plt.figure(figsize=(10.4, 4.2), dpi=170)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1])

    # 左：组成空间里每个点是一个视野（点大小=细胞数）。三类能不能分开，
    # 看这一张就够了；直接按视野编号画条形说明不了「类型」是什么。
    ax = fig.add_subplot(gs[0])
    if not summary.get("clustered", True):
        # 视野太少：散点只剩两三个点，看不出结构；改成逐视野堆叠组成
        bottom = np.zeros(len(fov_df))
        xs = np.arange(len(fov_df))
        for f in FEATURES:
            vals = fov_df[f].to_numpy(float)
            ax.bar(xs, vals, bottom=bottom, width=0.7, linewidth=0,
                   color={"Epithelial": PS.PALETTE[0], "Immune": PS.PALETTE[1],
                          "Stromal": PS.PALETTE[2], "Endothelial": PS.PALETTE[3],
                          "Other": "#D8D4CE"}[f], label=f)
            bottom += vals
        ax.set_xticks(xs)
        ax.set_xticklabels([f"{f}\n{fov_df['n_cells'].iloc[i]:,}"
                            for i, f in enumerate(fov_df["fov"].astype(str))],
                           fontsize=6.5)
        ax.set_ylabel("compartment share", fontsize=7.5)
        ax.set_ylim(0, 1)
        ax.set_title(f"Per-FOV composition · only {len(fov_df)} FOVs "
                     "(no type clustering)", fontsize=9, loc="left")
        ax.legend(fontsize=6, frameon=False, ncol=3, loc="upper center",
                  bbox_to_anchor=(0.5, -0.22))
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        fig.tight_layout()
        png, pdf = out / "fov_types.png", out / "fov_types.pdf"
        fig.savefig(png, bbox_inches="tight"); fig.savefig(pdf, bbox_inches="tight")
        plt.close(fig)
        return [png, pdf]
    for t in summary["fov_types"]:
        sel = fov_df["type"] == t["type"]
        ax.scatter(fov_df.loc[sel, "Epithelial"], fov_df.loc[sel, "Immune"],
                   s=np.sqrt(fov_df.loc[sel, "n_cells"]) * 0.9,
                   color=colors[t["type"]], alpha=0.75, linewidths=0,
                   label=f"T{t['type']} · {t['dominant']} ({t['n_fov']} FOVs)")
    ax.set_xlabel("epithelial share", fontsize=7.5)
    ax.set_ylabel("immune share", fontsize=7.5)
    ax.set_title(f"FOVs in composition space · {summary['n_fov_used']} of "
                 f"{summary['n_fov_total']} FOVs", fontsize=9, loc="left")
    ax.legend(fontsize=6.2, frameon=False, loc="upper right")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(labelsize=6.8)

    ax = fig.add_subplot(gs[1])
    bottom = np.zeros(k)
    xs = np.arange(k)
    for f in FEATURES:
        vals = np.array([t["mix"][f] for t in summary["fov_types"]])
        ax.bar(xs, vals, bottom=bottom, width=0.62, linewidth=0,
               color={"Epithelial": PS.PALETTE[0], "Immune": PS.PALETTE[1],
                      "Stromal": PS.PALETTE[2], "Endothelial": PS.PALETTE[3],
                      "Other": "#D8D4CE"}[f], label=f)
        bottom += vals
    ax.set_xticks(xs)
    ax.set_xticklabels([f"T{t['type']}\n{n_short(t['n_fov'])} FOVs"
                        for t in summary["fov_types"]], fontsize=7)
    ax.set_ylim(0, 1)
    ax.set_ylabel("compartment share", fontsize=7.5)
    ax.set_title("Compartment mix per FOV type", fontsize=9, loc="left")
    ax.legend(fontsize=6.2, frameon=False, ncol=3, loc="upper center",
              bbox_to_anchor=(0.5, -0.16))
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(labelsize=6.8)
    fig.tight_layout()
    png, pdf = out / "fov_types.png", out / "fov_types.pdf"
    fig.savefig(png, bbox_inches="tight"); fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def n_short(n: int) -> str:
    return f"{n:,}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--k", type=int, default=3, help="视野类型数")
    ap.add_argument("--min-cells", type=int, default=40, help="视野至少这么多细胞才参与")
    ap.add_argument("--max-fov", type=int, default=200)
    ap.add_argument("--pos-pct", type=float, default=80.0)
    ap.add_argument("--thr-mode", default="percentile",
                    choices=("percentile", "isotype"))
    ap.add_argument("--fovs", default="",
                    help="只算这些视野（逗号分隔）；留空 = 全部（按细胞数取前 --max-fov）")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-cells", type=int, default=0)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        bundle = protein.load_bundle(args.dir, max_cells=args.max_cells)
        summary, fov_df = analyse(
            bundle, args.k, args.min_cells, args.max_fov, args.pos_pct,
            args.thr_mode,
            fovs={x.strip() for x in args.fovs.split(",") if x.strip()} or None,
            seed=args.seed)
    except (FileNotFoundError, ValueError) as exc:
        (out / "fov_types_summary.json").write_text(
            json.dumps({"error": str(exc), "status": "UNAVAILABLE"},
                       ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"[error] {exc}", flush=True)
        return 2

    PS.apply()
    fov_df.to_csv(out / "fov_types.csv", index=False)
    figs = _plot(fov_df, summary, out)
    summary["files"] = ["fov_types.csv"] + [p.name for p in figs]
    (out / "fov_types_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] fov={summary['n_fov_used']}/{summary['n_fov_total']} "
          f"types={summary['k_fov_type']} top={summary['top_type']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
