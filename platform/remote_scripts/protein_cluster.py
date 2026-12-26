#!/usr/bin/env python3
"""蛋白单模态：归一化 → 聚类 → 规则分型 → 出图。

独立于 RNA 主线：不读 h5ad、不产生任务、不写数据库。

用法::

    python protein_cluster.py --dir <蛋白导出目录> --out <输出目录> \
        [--max-cells 30000] [--resolution 1.0] [--method clr]

输出::

    protein_cells.csv        逐细胞：细胞键、FOV、坐标、簇号、谱系名
    protein_clusters.csv     逐簇：细胞数、谱系名、前两名打分与边距、所用 marker
    protein_cluster_summary.json  汇总（参数、簇数、未定类占比、PCA 方差）
    protein_umap.png/.pdf    UMAP 按谱系着色
    protein_heatmap.png/.pdf 簇 × 抗体 的平均 z 分数（检验分型是否站得住）
    protein_spatial.png/.pdf 若干代表视野的空间分布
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

PALETTE = PS.PALETTE


def _plot_umap(umap: pd.DataFrame, labels: pd.Series, out: Path) -> list[Path]:
    PS.apply()
    fig, ax = plt.subplots(figsize=(5.4, 4.8), dpi=170)
    names = sorted(labels.unique())
    for i, nm in enumerate(names):
        m = (labels == nm).to_numpy()
        ax.scatter(umap["umap1"].to_numpy()[m], umap["umap2"].to_numpy()[m],
                   s=1.4, alpha=0.45, linewidths=0,
                   color=PS.lineage_color(nm, names), label=f"{nm} (n={int(m.sum())})")
    # UMAP 坐标没有物理含义：连轴线/网格一起关掉，只留点云与图例
    ax.set_axis_off()
    ax.set_title("Protein clustering (UMAP)", fontsize=9.5)
    ax.legend(fontsize=6.4, markerscale=4, frameon=False, loc="best")
    fig.tight_layout()
    png, pdf = out / "protein_umap.png", out / "protein_umap.pdf"
    fig.savefig(png, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def _plot_heatmap(z: pd.DataFrame, clusters: pd.Series, out: Path,
                  top: int = 30) -> list[Path]:
    """簇 × 抗体 平均 z 分数：分型对不对，一眼能看出来。"""
    cen = z.groupby(clusters).mean()
    # 挑方差最大的抗体，避免 62 行图糊成一片
    var = cen.var(axis=0).sort_values(ascending=False)
    cols = list(var.index[:top])
    cen = cen[cols]
    order = cen.max(axis=1).sort_values(ascending=False).index
    cen = cen.loc[order]

    PS.apply()
    fig, ax = plt.subplots(figsize=(max(6.2, 0.24 * len(cols) + 2.6),
                                    max(3.2, 0.34 * len(cen) + 1.6)), dpi=170)
    ax.grid(False)
    im = ax.imshow(cen.to_numpy(), aspect="auto", cmap=PS.HEAT,
                   vmin=-2.5, vmax=2.5)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=90, fontsize=6)
    ax.set_yticks(range(len(cen)))
    ax.set_yticklabels([f"c{i}" for i in cen.index], fontsize=7)
    ax.set_title("Mean z-score per cluster (top variable antibodies)", fontsize=9.5)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
    cb.ax.tick_params(labelsize=6)
    fig.tight_layout()
    png, pdf = out / "protein_heatmap.png", out / "protein_heatmap.pdf"
    fig.savefig(png, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def _plot_spatial(cells: pd.DataFrame, labels: pd.Series, out: Path,
                  max_fov: int = 6) -> list[Path]:
    """若干代表视野的空间图：坐标是 FOV 内局部像素，所以按视野分面画。"""
    if "x_local" not in cells.columns or cells["x_local"].isna().all():
        return []
    df = cells.copy()
    # cells 是 RangeIndex，labels 的索引是 cell_key：必须按 cell_key 对齐，
    # 直接 reindex(df.index) 会整列变 NaN（图例拿到 0 项，legend 直接报错）
    if "cell_key" in df.columns:
        df["label"] = labels.reindex(pd.Index(df["cell_key"])).to_numpy()
    else:
        df["label"] = labels.reindex(df.index).to_numpy()
    # 选细胞数最多的几个视野，避免挑到空视野
    fovs = (df.groupby("fov").size().sort_values(ascending=False)
            .head(max_fov).index.tolist())
    ncol = min(3, len(fovs))
    nrow = int(np.ceil(len(fovs) / max(ncol, 1)))
    PS.apply()
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.1 * ncol, 3.1 * nrow),
                             dpi=170, squeeze=False)
    names = sorted(df["label"].dropna().unique())
    if not names:
        return []
    cmap = {nm: PS.lineage_color(nm, names) for nm in names}
    for ax in axes.ravel():
        ax.axis("off")
    for ax, f in zip(axes.ravel(), fovs):
        sub = df[df["fov"] == f]
        for nm in names:
            m = (sub["label"] == nm).to_numpy()
            if not m.any():
                continue
            ax.scatter(sub["x_local"].to_numpy()[m], sub["y_local"].to_numpy()[m],
                       s=1.2, alpha=0.6, linewidths=0, color=cmap[nm],
                       label=nm if f == fovs[0] else None)
        ax.set_title(f"FOV {f}  n={len(sub)}", fontsize=7)
        ax.invert_yaxis()   # 图像坐标 y 向下
        ax.set_aspect("equal", adjustable="datalim")
        ax.tick_params(labelsize=5)
        ax.grid(False)
    handles = [plt.Line2D([], [], marker="o", ls="", ms=4.5, color=cmap[n],
                          markeredgewidth=0, label=n) for n in names]
    fig.legend(handles=handles, fontsize=6.4, frameon=False, ncol=min(4, len(names)),
               loc="lower center", bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    png, pdf = out / "protein_spatial.png", out / "protein_spatial.pdf"
    fig.savefig(png, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-cells", type=int, default=30000)
    ap.add_argument("--resolution", type=float, default=1.0)
    ap.add_argument("--n-pcs", type=int, default=20)
    ap.add_argument("--method", default="arcsinh", choices=("arcsinh", "clr"),
                    help="成像蛋白默认 arcsinh（逐抗体缩放）；CLR 适合抗体少、量级接近的 panel")
    ap.add_argument("--min-score", type=float, default=0.3)
    ap.add_argument("--min-abs-score", type=float, default=0.2)
    ap.add_argument("--min-margin", type=float, default=0.15)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        bundle = protein.load_bundle(args.dir, max_cells=args.max_cells)
    except (FileNotFoundError, ValueError) as exc:
        (out / "protein_cluster_summary.json").write_text(
            json.dumps({"error": str(exc), "status": "NO_PROTEIN_DATA"},
                       ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"[error] {exc}", flush=True)
        return 2

    norm = protein.normalize(bundle, method=args.method)
    cl = protein.cluster(norm, resolution=args.resolution, n_pcs=args.n_pcs,
                         seed=args.seed)
    ph = protein.phenotype(norm, cl["clusters"], min_score=args.min_score,
                           min_margin=args.min_margin,
                           min_abs_score=args.min_abs_score)

    label_of = {r["cluster"]: r["label"] for r in ph["clusters"]}
    labels = cl["clusters"].map(label_of).fillna("Unresolved")

    cells = bundle.cells.copy()
    idx = pd.Index(bundle.matrix.index)
    cells["cluster"] = cl["clusters"].reindex(idx).to_numpy()
    cells["label"] = labels.reindex(idx).to_numpy()
    # 嵌入坐标一起落盘：前端要画交互散点（Plotly），没有坐标就只能给你一张 PNG
    cells["umap1"] = cl["umap"]["umap1"].reindex(idx).round(3).to_numpy()
    cells["umap2"] = cl["umap"]["umap2"].reindex(idx).round(3).to_numpy()
    cells[["cell_key", "fov", "x_local", "y_local", "cluster", "label",
           "umap1", "umap2"]].to_csv(out / "protein_cells.csv", index=False)

    rows = []
    for r in ph["clusters"]:
        row = {k: v for k, v in r.items() if k != "scores"}
        row["top_scores"] = "; ".join(
            f"{k}={v:.2f}" for k, v in sorted((r.get("scores") or {}).items(),
                                              key=lambda kv: kv[1], reverse=True)[:3])
        rows.append(row)
    pd.DataFrame(rows).to_csv(out / "protein_clusters.csv", index=False)

    z = (norm - norm.mean()) / norm.std(ddof=0).replace(0, 1)
    figs = []
    figs += _plot_umap(cl["umap"], labels, out)
    figs += _plot_heatmap(z, cl["clusters"], out)
    figs += _plot_spatial(cells, labels, out)

    summary = {
        "synthetic": False,
        "status": "OK",
        "n_cells": int(len(norm)),
        "n_analytes": len(bundle.analytes),
        "n_fov": int(bundle.n_fov),
        "params": {"method": args.method, "resolution": args.resolution,
                   "n_pcs": args.n_pcs, "seed": args.seed,
                   "min_cells": args.max_cells},
        "n_clusters": cl["n_clusters"],
        "pca_var_explained": cl["pca_var"],
        "n_labelled_clusters": ph["n_labelled"],
        "unassigned_frac": ph["unassigned_frac"],
        "label_counts": {k: int(v) for k, v in labels.value_counts().items()},
        "thresholds": ph["params"],
        "caveat": "蛋白谱系名由签名打分给出（argmax + 边距），不是金标准；"
                  "Unresolved 表示该簇的证据不够，不做强行归类。",
        "files": ["protein_cells.csv", "protein_clusters.csv"]
                 + [p.name for p in figs],
        "source": bundle.source,
        "warnings": bundle.warnings,
    }
    (out / "protein_cluster_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] cells={summary['n_cells']} clusters={summary['n_clusters']} "
          f"labelled={summary['n_labelled_clusters']} "
          f"unassigned={summary['unassigned_frac']:.2%} "
          f"pca_var={summary['pca_var_explained']:.2f}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
