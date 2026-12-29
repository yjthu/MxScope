#!/usr/bin/env python3
"""蛋白层空间邻域（niche）：细胞周围的邻居都是些什么。

为什么不用聚类结果

蛋白聚类是另一条任务，跨任务取标签会让这个模块变成「依赖某个 job」。这里改用
**抗体阳性直接定义区室**（上皮 / 免疫 / 基质 / 其他），只读一份导出就能算，
口径也更稳：区室来自 marker 而不是聚类编号，换一次聚类不会让数字全变。

三个问题

1. 每个细胞的邻域里，各「区室」占多少（k 近邻、FOV 内、不跨视野）；
2. 把这些邻域组成聚类成若干 **niche**（k-means），并画出代表视野的空间图；
3. **免疫排斥**：上皮细胞的邻居里免疫细胞占比 —— 低值区就是「免疫进不去」。

用法::

    python protein_niche.py --dir <样本目录> --out <输出目录>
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

# 区室规则与阳性判定已收进 services.protein.assign_compartments——
# niche 与「视野分型」必须对同一个细胞给出同一个区室，不能各写一份。


def analyse(bundle: protein.ProteinBundle, k: int = 15, k_niche: int = 4,
            min_cells_per_fov: int = 40, max_fov: int = 60,
            min_markers: int = 1, thr_mode: str = "percentile",
            pos_pct: float = 80.0, seed: int = 0,
            fovs: set[str] | None = None, n_perm: int = 30
            ) -> tuple[dict, pd.DataFrame, pd.DataFrame, np.ndarray]:
    if "x_local" not in bundle.cells.columns or bundle.cells["x_local"].isna().all():
        raise ValueError("缺少细胞坐标（metadata 的 CenterX/Y_local_px），算不了空间邻域。")

    if not bundle.isotypes:
        raise ValueError("没有同型对照列，无法定阳性阈值；空间区室需要它。")
    iso = bundle.matrix[bundle.isotypes].to_numpy(float)
    iso_thr = float(np.nanpercentile(iso, 99))

    cell = bundle.cells.reset_index(drop=True)
    # 区室划分与「视野分型」共用一份规则（services.protein.assign_compartments），
    # 两个模块对同一个细胞必须给出同一个区室，否则并列看会互相打架
    lab, avail = protein.assign_compartments(bundle, thr_mode, pos_pct)

    # FOV 可能上百上千个：先按「用户选的 / 细胞最多的」定下要算哪些视野，
    # 再逐视野算；坐标只在视野内可比，不跨视野。
    fov_series = cell["fov"].astype(str).to_numpy()
    fov_total = int(pd.unique(fov_series).size)
    if fovs:
        keep_rows = np.isin(fov_series, np.array(sorted(fovs), dtype=object))
        if not keep_rows.any():
            raise ValueError(f"指定的 FOV 在导出里一个都找不到：{sorted(fovs)[:6]}…")
        cell = cell.loc[keep_rows].reset_index(drop=True)
        lab = lab[keep_rows]
        fov_series = fov_series[keep_rows]
    counts_by_fov = pd.Series(fov_series).value_counts()
    # 上限按细胞数保留：视野多的时候，稀疏视野既算不准也没什么可说
    order = [str(f) for f in counts_by_fov.index[:max_fov]]

    from sklearn.neighbors import NearestNeighbors

    frames = []
    per_fov: list[dict] = []
    for f in order:
        sel = np.flatnonzero(fov_series == f)
        if len(sel) < min_cells_per_fov:
            continue
        P = np.vstack([cell["x_local"].to_numpy(float)[sel],
                       cell["y_local"].to_numpy(float)[sel]]).T
        ok = np.isfinite(P).all(axis=1)
        if ok.sum() < min_cells_per_fov:
            continue
        P, idx = P[ok], sel[ok]
        kk = int(min(k, len(P) - 1))
        nn = NearestNeighbors(n_neighbors=kk + 1).fit(P)
        _, ind = nn.kneighbors(P)
        ind = ind[:, 1:]                                  # 去掉自身
        sub_lab = lab[idx]
        comp = np.zeros((len(P), len(avail)))
        for j, name in enumerate(avail):
            comp[:, j] = (sub_lab[ind] == name).mean(axis=1)
        frames.append(pd.DataFrame(comp, index=idx, columns=avail))
        per_fov.append({"fov": f, "ind": ind, "lab": sub_lab})
    if not frames:
        raise ValueError("没有足够细胞的视野（检查 min_cells_per_fov 或坐标）。")
    comp_df = pd.concat(frames)
    used_fov = len(per_fov)

    # niche：对邻域组成做 k-means
    from sklearn.cluster import KMeans

    km = KMeans(n_clusters=min(k_niche, len(comp_df)), n_init=10,
                random_state=seed).fit(comp_df.to_numpy())
    niche = pd.Series(km.labels_, index=comp_df.index)

    rows = []
    for c in range(km.n_clusters):
        sel = comp_df.index[niche == c]
        mix = comp_df.loc[sel].mean()
        top = mix.sort_values(ascending=False)
        rows.append({
            "niche": int(c),
            "n_cells": int(len(sel)),
            "dominant": str(top.index[0]),
            "dominant_frac": round(float(top.iloc[0]), 3),
            "mix": {k2: round(float(v), 3) for k2, v in top.items()},
        })
    niches = pd.DataFrame(rows).sort_values("n_cells", ascending=False)

    # 免疫排斥：上皮细胞邻域里 Immune 的比例
    epi_idx = comp_df.index[lab[comp_df.index] == "Epithelial"]
    immune_frac = float(comp_df.loc[epi_idx, "Immune"].mean()) if len(epi_idx) and "Immune" in comp_df else None
    low = int((comp_df.loc[epi_idx, "Immune"] < 0.1).sum()) if len(epi_idx) and "Immune" in comp_df else 0

    # 免疫排斥定量：上皮细胞的邻居里免疫细胞占多少，与「同视野随机打乱区室」
    # 的零分布比较。只报到占比是不够的——24.5% 是高还是低，得有个参照。
    rng = np.random.default_rng(seed)
    oe_stats: dict[str, float | None] = {"immune_oe": None, "immune_oe_z": None,
                                         "immune_oe_p": None}
    fov_oe: list[dict] = []
    if "Immune" in avail and "Epithelial" in avail:
        obs_sum = exp_sum = 0.0
        n_epi = 0
        for rec in per_fov:
            lab_f, ind = rec["lab"], rec["ind"]
            epi = lab_f == "Epithelial"
            if not epi.any():
                continue
            obs = float((lab_f[ind][epi] == "Immune").mean())
            perm_lab = rng.permutation(lab_f)
            exp = float((perm_lab[ind][epi] == "Immune").mean())
            n_f = int(epi.sum())
            obs_sum += obs * n_f
            exp_sum += exp * n_f
            n_epi += n_f
            fov_oe.append({"fov": rec["fov"], "n_epi": n_f, "obs": obs, "exp": exp})
        if n_epi:
            obs_rate = obs_sum / n_epi
            exp_rate = exp_sum / n_epi
            null = []
            for _ in range(max(1, n_perm)):
                s_sum = 0.0
                for rec in per_fov:
                    lab_f, ind = rec["lab"], rec["ind"]
                    epi = lab_f == "Epithelial"
                    if not epi.any():
                        continue
                    perm_lab = rng.permutation(lab_f)
                    s_sum += float((perm_lab[ind][epi] == "Immune").mean()) * int(epi.sum())
                null.append(s_sum / n_epi)
            null_a = np.array(null)
            sd = float(null_a.std(ddof=1)) if len(null_a) > 1 else 0.0
            oe_stats = {
                "immune_oe": round(float(obs_rate / exp_rate), 3) if exp_rate > 0 else None,
                "immune_oe_z": round(float((obs_rate - null_a.mean()) / sd), 2) if sd > 1e-9 else None,
                # 排斥关心的是「比随机更低」这一侧，所以取左尾；置换次数有限时
                # 最小 p 就是 1/(n_perm+1)
                "immune_oe_p": round(float((null_a <= obs_rate).mean()), 4),
                "immune_oe_dir": "excluded" if obs_rate < exp_rate else "enriched",
                "n_epithelial_cells": int(n_epi),
                "immune_obs_rate": round(float(obs_rate), 4),
                "immune_exp_rate": round(float(exp_rate), 4),
            }

    cells_out = pd.DataFrame({
        "cell_key": cell["cell_key"].to_numpy()[comp_df.index],
        "fov": cell["fov"].to_numpy()[comp_df.index],
        "x_local": cell["x_local"].to_numpy()[comp_df.index],
        "y_local": cell["y_local"].to_numpy()[comp_df.index],
        "compartment": lab[comp_df.index],
        "niche": niche.to_numpy(),
    })

    summary = {
        "synthetic": False,
        "status": "OK",
        "n_cells": int(len(comp_df)),
        "n_fov_used": int(used_fov),
        "k_neighbors": int(min(k, max(2, comp_df.shape[0] - 1))),
        "k_niche": int(km.n_clusters),
        "compartments": avail,
        "positivity_rule": (f"per-antibody top {100 - pos_pct:.0f}%"
                            if thr_mode != "isotype"
                            else f"raw > isotype p99 ({round(iso_thr, 2)})"),
        "thr_mode": thr_mode,
        "min_positive_markers": min_markers,
        "compartment_counts": {c: int((lab == c).sum()) for c in list(avail) + ["Other"]},
        "niches": rows,
        "epithelial_immune_neighbour_frac": None if immune_frac is None else round(immune_frac, 4),
        "n_epithelial_immune_excluded": int(low),
        **oe_stats,
        "fov_oe": fov_oe[:200],
        "n_fov_total": int(fov_total),
        "n_permutations": int(max(1, n_perm)),
        "method": ("per-FOV kNN compartment composition → k-means niches；"
                   "免疫排斥 = 上皮邻居中免疫占比，对照「同视野随机打乱区室」的零分布"),
        "caveat": "区室由抗体阳性规则给出，不等于病理学上的细胞类型；"
                  "邻域只在 FOV 内计算（跨视野边界处会低估邻域）。",
        "caveat_en": "Compartments come from antibody positivity rules, not from "
                     "pathological cell types; neighbourhoods are computed within "
                     "each FOV, so they are underestimated at tile borders.",
    }
    return summary, cells_out, niches, km


def _plot(cells_out: pd.DataFrame, summary: dict, out: Path,
          niche_label: dict[int, str] | None = None) -> list[Path]:
    if cells_out.empty:
        return []
    PS.apply()
    fovs = (cells_out.groupby("fov").size().sort_values(ascending=False)
            .head(4).index.tolist())
    ncol = min(2, len(fovs))
    nrow = int(np.ceil(len(fovs) / max(ncol, 1)))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.6 * ncol, 3.4 * nrow),
                             dpi=170, squeeze=False)
    for ax in axes.ravel():
        ax.axis("off")
    # 画 niche 而不是逐细胞区室：niche 是「邻域组成」聚类出来的，本身平滑，
    # 才能看出组织区块；逐细胞区室受荧光噪声影响，看起来必然像棋盘
    cells_out = cells_out.copy()
    cells_out["niche_lbl"] = cells_out["niche"].map(
        lambda c: f"N{c} {niche_label.get(c, '')}" if niche_label else f"N{c}")
    names = list(dict.fromkeys(cells_out["niche_lbl"]))
    cmap = {n: PS.lineage_color(n, names) for n in names}
    for ax, f in zip(axes.ravel(), fovs):
        sub = cells_out[cells_out["fov"] == f]
        for n in names:
            m = (sub["niche_lbl"] == n).to_numpy()
            if not m.any():
                continue
            ax.scatter(sub["x_local"].to_numpy()[m], sub["y_local"].to_numpy()[m],
                       s=1.4, alpha=0.65, linewidths=0, color=cmap[n])
        ax.set_title(f"FOV {f} · n={len(sub)}", fontsize=7.5)
        ax.invert_yaxis()
        ax.set_aspect("equal", adjustable="datalim")
        ax.grid(False)
        ax.set_xticks([])
        ax.set_yticks([])
    handles = [plt.Line2D([], [], marker="o", ls="", ms=4.5, color=cmap[n],
                          markeredgewidth=0, label=n) for n in names]
    fig.legend(handles=handles, fontsize=6.5, frameon=False, ncol=min(4, len(names)),
               loc="lower center", bbox_to_anchor=(0.5, -0.01))
    fig.suptitle(f"Niches (k={summary['k_niche']}) · colour = neighbourhood "
                 f"composition cluster", fontsize=9.5, x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0.05, 1, 0.96))
    png, pdf = out / "niche_map.png", out / "niche_map.pdf"
    fig.savefig(png, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def _plot_exclusion(fov_oe: list[dict], summary: dict, out: Path) -> list[Path]:
    """两联图：左=各视野的 observed/expected，右=零分布与实测。

    单看「上皮邻居里免疫占 24.5%」没有参照；这里把「同视野随机摆放区室」的
    期望一起画出来，低多少、是不是超出随机波动，一眼能判断。
    """
    if not fov_oe or summary.get("immune_oe") is None:
        return []
    PS.apply()
    oe = [(r["obs"] / r["exp"]) if r["exp"] > 0 else np.nan for r in fov_oe]
    order = np.argsort(oe)
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8), dpi=170,
                             gridspec_kw={"width_ratios": [1.5, 1]})
    ax = axes[0]
    ax.bar(range(len(order)), np.array(oe)[order],
           color=[PS.TEAL if v < 1 else PS.GOLD for v in np.array(oe)[order]],
           width=0.85, linewidth=0)
    ax.axhline(1.0, color=PS.MUTED, lw=0.8, ls="--")
    ax.set_xticks([])
    ax.set_ylabel("observed / expected")
    ax.set_title(f"Immune neighbours of epithelial cells · {len(oe)} FOVs",
                 fontsize=8.8, loc="left")
    ax.text(0.99, 0.04, "expected = compartment labels shuffled within the FOV",
            transform=ax.transAxes, ha="right", fontsize=6.2, color=PS.MUTED)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)

    ax = axes[1]
    obs = summary.get("immune_obs_rate") or 0
    exp = summary.get("immune_exp_rate") or 0
    ax.bar([0, 1], [exp, obs], color=[PS.GRAY, PS.TEAL], width=0.55, linewidth=0)
    for x, v in ((0, exp), (1, obs)):
        ax.text(x, v, f"{v*100:.1f}%", ha="center", va="bottom", fontsize=7.4)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["random", "observed"], fontsize=7)
    ax.set_ylim(0, max(exp, obs) * 1.25 or 1)
    ax.set_ylabel("immune share among neighbours")
    z = summary.get("immune_oe_z")
    p = summary.get("immune_oe_p")
    ax.set_title(f"OE {summary['immune_oe']:.2f} · z={z if z is not None else '-'} · "
                 f"p={p if p is not None else '-'}", fontsize=8.8, loc="left")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    png, pdf = out / "niche_exclusion.png", out / "niche_exclusion.pdf"
    fig.savefig(png, bbox_inches="tight"); fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--k", type=int, default=15)
    ap.add_argument("--k-niche", type=int, default=4)
    ap.add_argument("--min-cells-per-fov", type=int, default=40)
    ap.add_argument("--max-fov", type=int, default=60)
    ap.add_argument("--max-cells", type=int, default=0)
    ap.add_argument("--thr-mode", default="percentile",
                    choices=("percentile", "isotype"),
                    help="percentile=逐抗体相对阳性（默认，抗亮度差）；isotype=绝对阈值")
    ap.add_argument("--pos-pct", type=float, default=80.0,
                    help="percentile 模式下，高于该分位的细胞算阳性")
    ap.add_argument("--min-markers", type=int, default=1,
                    help="至少几个 marker 阳性才算进入某区室；1 = 任一阳性即可")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--fovs", default="",
                    help="只算这些视野（逗号分隔）；留空 = 全部，按细胞数取前 --max-fov 个")
    ap.add_argument("--n-perm", type=int, default=30,
                    help="免疫排斥零分布的置换次数（视野多时调低）")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        bundle = protein.load_bundle(args.dir, max_cells=args.max_cells)
        summary, cells_out, niches, _km = analyse(
            bundle, args.k, args.k_niche, args.min_cells_per_fov, args.max_fov,
            args.min_markers, args.thr_mode, args.pos_pct, args.seed,
            fovs={x.strip() for x in args.fovs.split(",") if x.strip()} or None,
            n_perm=args.n_perm)
    except (FileNotFoundError, ValueError) as exc:
        (out / "niche_summary.json").write_text(
            json.dumps({"error": str(exc), "status": "UNAVAILABLE"},
                       ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"[error] {exc}", flush=True)
        return 2

    cells_out.to_csv(out / "niche_cells.csv", index=False)
    niches.to_csv(out / "niche_summary.csv", index=False)
    niche_label = {int(n["niche"]): str(n["dominant"]) for n in summary["niches"]}
    figs = _plot(cells_out, summary, out, niche_label)
    figs += _plot_exclusion(summary.get("fov_oe") or [], summary, out)
    summary["files"] = ["niche_cells.csv", "niche_summary.csv"] + [p.name for p in figs]
    (out / "niche_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] cells={summary['n_cells']} fov={summary['n_fov_used']} "
          f"niches={summary['k_niche']} epi_immune="
          f"{summary['epithelial_immune_neighbour_frac']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
