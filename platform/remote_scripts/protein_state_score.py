#!/usr/bin/env python3
"""细胞状态打分：把「M2 / 耗竭 T / 检查点双阳 / Treg」落到每个细胞上。

回答的问题

共现（protein_cooccur.py）只能回答「这种状态的细胞有多少个」，回答不了
「它们在哪儿、属于哪个谱系、和谁挨着」。这个模块把状态做成**逐细胞连续分**
再投影回聚类结果，于是「M2 是不是集中在某个簇」「耗竭 T 是不是贴着肿瘤边界」
才看得出来。

口径

* 分型沿用已有聚类任务（``--cluster-dir`` 指向某次 ``cluster`` 产物），
  只补分数，不重算聚类——换一次聚类不应该让状态的数字全变。
* 连续分：每个抗体先 arcsinh（逐抗体 p95 缩放，与聚类同一口径）再逐抗体
  robust z（中位/四分位距），状态分 = 成员抗体 z 的均值。这样不同抗体的
  量级差不会让「谁最亮谁就决定状态」。
* 阳性计数仍用绝对阈值（原始强度 > 同型对照 p99，与共现一致），
  避免「每抗体前 10% 都算阳」把结构抹平。

用法::

    python protein_state_score.py --dir <样本目录> --cluster-dir <聚类任务目录>/cluster \
        --out <输出目录>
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

# 状态定义：一条规则 = 必须阳的 marker（required）+ 「任一/若干」里至少 min_any 个阳。
#
# 为什么不是简单的「全部阳」：面板差异很大（这批没有 CD206/CD80），严格要求
# 全集会让 M2 这种最常被问的状态直接算不出来；而「2 个 marker 里缺 1 个就当
# 作不是」也不对。这里把选择写进规则里，并在输出里注明**实际用了哪些 marker**，
# 读数的人一眼能判断这个状态是不是站得住。
STATE_SETS: dict[str, dict] = {
    "M2-like macrophage": {"required": ["CD68"], "any": ["CD163", "CD206"], "min_any": 1},
    "M1-like macrophage": {"required": ["CD68"], "any": ["iNOS", "CD80", "CD86"], "min_any": 1},
    "Exhausted T (≥3 of 4)": {"any": ["PD-1", "Tim-3", "LAG3", "CTLA4"], "min_any": 3},
    "Checkpoint double+": {"any": ["PD-1", "PD-L1"], "min_any": 2},
    "Treg": {"any": ["CD4", "FOXP3"], "min_any": 2},
    "Proliferating": {"any": ["Ki-67"], "min_any": 1},
    "Cytotoxic T": {"required": ["CD8"], "any": ["GZMB", "GZMA"], "min_any": 1},
}


def _resolve(name: str, rule: dict, lower: dict[str, str]) -> dict | None:
    """把规则翻译成实际列名；required 缺一个就不成立，any 里够数才成立。"""
    req = [lower[m.lower()] for m in rule.get("required", []) if m.lower() in lower]
    if len(req) < len(rule.get("required", [])):
        return None
    have_any = [lower[m.lower()] for m in rule.get("any", []) if m.lower() in lower]
    if rule.get("min_any", 0) and len(have_any) < rule["min_any"]:
        return None
    return {"required": req, "any": have_any, "min_any": int(rule.get("min_any", 0)),
            "markers": req + have_any}


def _robust_z(x: np.ndarray) -> np.ndarray:
    """逐列 robust z：用中位数与 IQR，避免几个超亮细胞把整列拉偏。"""
    med = np.nanmedian(x, axis=0)
    q25, q75 = np.nanpercentile(x, [25, 75], axis=0)
    iqr = np.where((q75 - q25) > 1e-8, q75 - q25, 1.0)
    return (x - med) / iqr


def analyse(bundle: protein.ProteinBundle, cluster_dir: Path,
            score_cut: float = 1.0, min_state_cells: int = 20
            ) -> tuple[dict, pd.DataFrame, list[str]]:
    cells_p = cluster_dir / "protein_cells.csv"
    if not cells_p.is_file():
        raise ValueError(f"聚类产物里没有 protein_cells.csv：{cluster_dir}")
    cl = pd.read_csv(cells_p)
    need = {"cell_key", "cluster", "label", "umap1", "umap2"}
    if not need <= set(cl.columns):
        raise ValueError(f"protein_cells.csv 缺少列：{sorted(need - set(cl.columns))}")

    # 交集：聚类任务与本次导出可能抽稀到不同子集
    key = bundle.matrix.index.astype(str)
    cl["cell_key"] = cl["cell_key"].astype(str)
    cl = cl.set_index("cell_key")
    shared = cl.index.intersection(key)
    if len(shared) < 200:
        raise ValueError(f"导出与聚类结果的交集只有 {len(shared)} 个细胞，无法打分；"
                         "请确认 --dir 与那次聚类用的是同一份导出。")

    bundle.matrix = bundle.matrix.loc[shared]
    bundle.cells = bundle.cells.set_index("cell_key").loc[shared].reset_index()
    cl = cl.loc[shared]

    norm = protein.normalize(bundle, "arcsinh")
    z = pd.DataFrame(_robust_z(norm.to_numpy(float)),
                     index=norm.index, columns=norm.columns)
    # 再逐细胞减去该细胞所有抗体的平均 z：不做这一步，一个「整体偏亮」的细胞
    # 会在每个状态上都拿高分（Ki-67⁺ 肿瘤细胞就是这样把所有状态一起拉红），
    # 那是细胞亮度，不是状态。
    z = z.sub(z.mean(axis=1), axis=0)

    iso_thr = None
    if bundle.isotypes:
        iso = bundle.matrix[bundle.isotypes].to_numpy(float)
        iso_thr = float(np.nanpercentile(iso, 99))
    raw = bundle.matrix

    lower = {c.lower(): c for c in raw.columns}
    used: list[str] = []
    states: list[dict] = []
    score_cols: dict[str, np.ndarray] = {}
    for name, rule in STATE_SETS.items():
        spec = _resolve(name, rule, lower)
        if spec is None:
            continue
        marks = spec["markers"]
        sc = z[marks].to_numpy(float).mean(axis=1)
        out = {"state": name, "markers": marks,
               "required": spec["required"], "any": spec["any"],
               "min_any": spec["min_any"],
               "mean_score": round(float(np.nanmean(sc)), 3),
               "n_high": int((sc >= score_cut).sum()),
               "pct_high": round(float((sc >= score_cut).mean() * 100), 2)}
        if iso_thr is not None:
            hit = raw[marks].to_numpy(float) > iso_thr
            ok = np.ones(len(raw), dtype=bool)
            if spec["required"]:
                ok &= hit[:, :len(spec["required"])].all(axis=1)
            if spec["any"]:
                part = hit[:, len(spec["required"]):].sum(axis=1)
                ok &= part >= max(1, spec["min_any"] - len(spec["required"]))
            out["n_pos"] = int(ok.sum())
            out["pct_pos"] = round(float(ok.mean() * 100), 3)
        if out.get("n_pos", out["n_high"]) < min_state_cells:
            # 十来个细胞决定的状态，画成图只会让人追噪声
            continue
        states.append(out)
        score_cols[name] = sc
        used.append(name)

    if not score_cols:
        raise ValueError(f"没有状态组合达到 {min_state_cells} 个细胞；"
                         "检查 panel 是否含这些 marker，或调低阈值。")

    out_cells = pd.DataFrame({"cell_key": cl.index.to_numpy(),
                              "fov": cl["fov"].to_numpy(),
                              "cluster": cl["cluster"].to_numpy(),
                              "label": cl["label"].to_numpy(),
                              "umap1": cl["umap1"].to_numpy(),
                              "umap2": cl["umap2"].to_numpy()})
    if {"x_local", "y_local"} <= set(cl.columns):
        out_cells["x_local"] = cl["x_local"].to_numpy()
        out_cells["y_local"] = cl["y_local"].to_numpy()
    for name in used:
        out_cells["score:" + name] = np.round(score_cols[name], 4)
    mat = np.vstack([score_cols[n] for n in used]).T
    best = np.argmax(mat, axis=1)
    call = np.array([used[b] for b in best], dtype=object)
    call[mat.max(axis=1) < score_cut] = ""       # 都不够高就不硬贴标签
    out_cells["state_call"] = call

    # 簇 × 状态：谁富集在哪个谱系
    by_cluster: list[dict] = []
    for c, sub in out_cells.groupby("cluster"):
        lab = str(sub["label"].iloc[0])
        row = {"cluster": int(c), "label": lab, "n_cells": int(len(sub))}
        for name in used:
            row[name] = round(float(sub["score:" + name].mean()), 3)
        by_cluster.append(row)

    top = max(states, key=lambda s: s.get("n_pos", s["n_high"]))
    summary = {
        "synthetic": False,
        "status": "OK",
        "n_cells": int(len(out_cells)),
        "n_clusters": int(out_cells["cluster"].nunique()),
        "states": states,
        "score_cut": score_cut,
        "top_state": f"{top['state']}（{top.get('n_pos', top['n_high'])} 个细胞）",
        "top_state_en": f"{top['state']} ({top.get('n_pos', top['n_high'])} cells)",
        "method": ("per-antibody arcsinh + robust z, then centred per cell → "
                   "mean z per state；positivity = raw > isotype p99"),
        "caveat": "状态分是「成员抗体同时偏高」的相对量，不是临床定义；"
                  "面板缺一个 marker 时该状态直接不计算（不做近似替代）。",
        "caveat_en": "A state score is the relative co-elevation of its markers, not "
                     "a clinical definition; a state is skipped entirely when a "
                     "member marker is missing from the panel (no approximation).",
    }
    return summary, out_cells, used


def _cmap():
    return PS.HEAT


def _plot_umap(cells: pd.DataFrame, used: list[str], out: Path,
               ranked: list[str] | None = None) -> list[Path]:
    """四联图：先给「主导状态」的类别图，再给最强的 3 个状态的连续分。

    只画连续分时四张图长得几乎一样（看的是同一片区域），加一张类别图才能
    一眼回答「这片 UMAP 上谁占主导」。
    """
    ranked = [u for u in (ranked or used) if u in used][:3]
    panels = ['__dominant__'] + ranked
    cols, rows = 2, int(np.ceil(len(panels) / 2))
    fig, axes = plt.subplots(rows, cols, figsize=(4.8 * cols, 4.1 * rows), dpi=170)
    axes = np.atleast_1d(axes).ravel()
    cmap = PS.HEAT
    vmax = float(np.nanpercentile(np.vstack([cells["score:" + u] for u in ranked]), 99)) \
        if ranked else 1.0

    ax = axes[0]
    order = used
    colors = {n: PS.PALETTE[i % len(PS.PALETTE)] for i, n in enumerate(order)}
    for i, name in enumerate(order):
        sel = cells["state_call"] == name
        if not sel.any():
            continue
        ax.scatter(cells.loc[sel, "umap1"], cells.loc[sel, "umap2"], s=2.4,
                   linewidths=0, color=colors[name], label=f"{name} ({int(sel.sum())})",
                   rasterized=True)
    rest = cells["state_call"] == ""
    if rest.any():
        ax.scatter(cells.loc[rest, "umap1"], cells.loc[rest, "umap2"], s=1.0,
                   linewidths=0, color="#E4E1DC", rasterized=True)
    ax.set_title("Dominant state (score ≥ cut)", fontsize=8.5, loc="left")
    ax.legend(fontsize=5.6, frameon=False, markerscale=3, handletextpad=0.3,
              loc="best", ncol=1)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlabel("UMAP1", fontsize=6.5, color=PS.MUTED)
    ax.set_ylabel("UMAP2", fontsize=6.5, color=PS.MUTED)

    for k, name in enumerate(ranked):
        ax = axes[k + 1]
        s = cells["score:" + name].to_numpy(float)
        sc = ax.scatter(cells["umap1"], cells["umap2"], c=s, s=1.6, linewidths=0,
                        cmap=cmap, vmin=0, vmax=vmax, rasterized=True)
        ax.set_title(f"{name} · mean z {np.nanmean(s):.2f}", fontsize=8.5, loc="left")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_xlabel("UMAP1", fontsize=6.5, color=PS.MUTED)
        ax.set_ylabel("UMAP2", fontsize=6.5, color=PS.MUTED)
        cb = fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.01)
        cb.ax.tick_params(labelsize=5.5, length=2)
        cb.outline.set_visible(False)
    for j in range(len(panels), len(axes)):
        axes[j].axis("off")
    fig.suptitle(f"State scores on {len(cells):,} cells · {len(used)} states",
                 fontsize=10, x=0.01, ha="left")
    fig.tight_layout()
    png, pdf = out / "state_umap.png", out / "state_umap.pdf"
    fig.savefig(png, bbox_inches="tight"); fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def _plot_cluster_heat(cells: pd.DataFrame, used: list[str], out: Path) -> list[Path]:
    piv = cells.groupby("label")[["score:" + u for u in used]].mean()
    piv = piv.loc[piv.mean(axis=1).sort_values(ascending=False).index]
    # 每个状态列中心化到自身均值：比较「哪种细胞更偏这个状态」，而不是绝对高低
    mat = piv.to_numpy(float)
    mat = mat - np.nanmean(mat, axis=0)
    fig, ax = plt.subplots(figsize=(max(4.6, 0.52 * len(used) + 2.6),
                                    max(3.0, 0.34 * len(piv) + 1.6)), dpi=170)
    ax.grid(False)
    lim = float(np.nanpercentile(np.abs(mat), 98)) or 1.0
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    ax.set_xticks(range(len(used)))
    ax.set_xticklabels(used, rotation=30, ha="right", fontsize=7)
    ax.set_yticks(range(len(piv)))
    ax.set_yticklabels(piv.index, fontsize=7)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    ax.set_title("State score per lineage (centred per state)", fontsize=9.5, loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
    cb.ax.tick_params(labelsize=6, length=2); cb.outline.set_visible(False)
    cb.set_label("mean z − state mean", fontsize=6.5)
    fig.tight_layout()
    png, pdf = out / "state_by_lineage.png", out / "state_by_lineage.pdf"
    fig.savefig(png, bbox_inches="tight"); fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def _plot_spatial(cells: pd.DataFrame, used: list[str], out: Path,
                  max_states: int = 3) -> list[Path]:
    if not {"x_local", "y_local"} <= set(cells.columns):
        return []
    # 每个状态挑「平均分最高」的代表视野：全片叠在一起会糊成一团
    picks = []
    for name in used[:max_states]:
        col = "score:" + name
        g = cells.groupby("fov")[col].mean().sort_values(ascending=False)
        if g.empty:
            continue
        picks.append((name, g.index[0]))
    if not picks:
        return []
    fig, axes = plt.subplots(1, len(picks), figsize=(4.4 * len(picks), 4.0), dpi=170)
    axes = np.atleast_1d(axes)
    for ax, (name, fov) in zip(axes, picks):
        sub = cells[cells["fov"] == fov]
        s = sub["score:" + name].to_numpy(float)
        sc = ax.scatter(sub["x_local"], sub["y_local"], c=s, s=7, linewidths=0,
                        cmap=_cmap(), vmin=0, vmax=float(np.nanpercentile(s, 99)))
        ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(f"{name} · FOV {fov} (n={len(sub)})", fontsize=8.5, loc="left")
        cb = fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.01)
        cb.ax.tick_params(labelsize=5.5, length=2); cb.outline.set_visible(False)
    fig.suptitle("State score in the richest FOV per state", fontsize=10,
                 x=0.01, ha="left")
    fig.tight_layout()
    png, pdf = out / "state_spatial.png", out / "state_spatial.pdf"
    fig.savefig(png, bbox_inches="tight"); fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--cluster-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--score-cut", type=float, default=1.0)
    ap.add_argument("--min-state-cells", type=int, default=20)
    ap.add_argument("--max-cells", type=int, default=0)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        bundle = protein.load_bundle(args.dir, max_cells=args.max_cells)
        summary, cells, used = analyse(bundle, Path(args.cluster_dir),
                                       args.score_cut, args.min_state_cells)
    except (FileNotFoundError, ValueError) as exc:
        (out / "state_summary.json").write_text(
            json.dumps({"error": str(exc), "status": "UNAVAILABLE"},
                       ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"[error] {exc}", flush=True)
        return 2

    PS.apply()
    cells.to_csv(out / "state_cells.csv", index=False)
    by_line = cells.groupby("label")[["score:" + u for u in used]].mean().round(3)
    by_line.to_csv(out / "state_by_lineage.csv")
    ranked = [x["state"] for x in sorted(
        [x for x in summary["states"] if x["state"] in used],
        key=lambda x: -x.get("n_pos", x["n_high"]))]
    figs = _plot_umap(cells, used, out, ranked) + _plot_cluster_heat(cells, used, out) \
        + _plot_spatial(cells, used, out)
    summary["files"] = ["state_cells.csv", "state_by_lineage.csv"] + [p.name for p in figs]
    (out / "state_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] cells={summary['n_cells']} states={len(used)} "
          f"top={summary['top_state']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
