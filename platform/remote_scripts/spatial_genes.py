#!/usr/bin/env python3
"""空间可变基因（spatially variable genes, SVG）：哪些基因有空间格局。

和 ``gene_expr`` 模块的分工：

* ``gene_expr`` 是「你点名几个基因，我画它们长在哪」——先有假设再看图；
* 本模块是「不点名，把 1000 个基因按空间自相关排个序」——先看谁有格局，再挑。
  两个模块配合用：这里排第一的基因，点开就是 gene_expr 的空间图。

统计量用 Moran's I（squidpy ``sq.gr.spatial_autocorr`` 的同一套）：

* 权重 W 取 kNN 图的**行标准化**形式，于是 S0 = n，I = xᵀWx / xᵀx（x 已中心化）；
* 显著性用正态近似（Cliff–Ord 的 S1/S2 修正），不做置换检验——1000 个基因 ×
  上千次置换在单机上太慢，而正态近似在 n > 1e4 时与置换结果几乎一致；
* 多重比较用 Benjamini–Hochberg 校正，界面看 q 值而不是裸 p。

表达量先按每细胞总 counts 归一化再 log1p：不归一化的话，高表达基因的 I 会被
「表达量本身的空间梯度（=测序深度梯度）」带偏，低深度区域会伪造出空间格局。
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
from scipy.stats import norm

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_SYS = sys
_SYS.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import (INK_2, MUTED, SEQ, halo_texts, no_grid,  # noqa: E402
                       save as _save, setup as _setup)

_setup()


from modutil import as_dense as _dense, expr_matrix, row_sums


def _bh(p: np.ndarray) -> np.ndarray:
    """Benjamini–Hochberg 校正。"""
    n = p.size
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.clip(q, 0, 1)
    return out


def build_weights(xy: np.ndarray, k: int) -> csr_matrix:
    """kNN 权重，行标准化。含自身会让 I 被「自己和自己相邻」抬高，故排除自身。"""
    n = xy.shape[0]
    kk = int(min(max(k, 1), n - 1))
    tree = cKDTree(xy)
    dist, idx = tree.query(xy, k=kk + 1)
    idx = np.atleast_2d(idx)[:, 1:]          # 第 0 列是自己
    rows = np.repeat(np.arange(n), kk)
    cols = idx.ravel()
    data = np.ones(rows.size, dtype=np.float64)
    w = csr_matrix((data, (rows, cols)), shape=(n, n))
    # 不对称的 kNN 会让 I 的方差公式失效，这里对称化（w_ij = max(w_ij, w_ji)）
    w = w.maximum(w.T)
    deg = np.asarray(w.sum(axis=1)).ravel()
    deg[deg == 0] = 1.0
    return csr_matrix(w.multiply(1.0 / deg[:, None]))


def moran_stats(w: csr_matrix) -> tuple[float, float, float]:
    """返回 (S0, S1, S2)，用于正态近似的期望与方差。"""
    s0 = float(w.sum())
    wt = w.T.tocsr()
    # S1 = 1/2 * Σ (w_ij + w_ji)²
    s1 = float(0.5 * (w + wt).multiply(w + wt).sum())
    row = np.asarray(w.sum(axis=1)).ravel()
    col = np.asarray(w.sum(axis=0)).ravel()
    s2 = float(((row + col) ** 2).sum())
    return s0, s1, s2


def moran_i_block(z: np.ndarray, w: csr_matrix) -> np.ndarray:
    """一行一个基因的 Moran's I。z 需已中心化（均值 0）。"""
    num = np.asarray((z * (w @ z)).sum(axis=0)).ravel()
    den = np.asarray((z * z).sum(axis=0)).ravel()
    den[den == 0] = np.nan
    return num / den


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--adj", default="", help="未使用，保持与其它模块一致的接口")
    ap.add_argument("--out", default="runs/spatial_gene")
    ap.add_argument("--k", type=int, default=6, help="空间邻接的最近邻数")
    ap.add_argument("--min-cells", type=int, default=30,
                    help="至少在多少个细胞里检出才参与统计")
    ap.add_argument("--top", type=int, default=20, help="条形图列出多少个基因")
    ap.add_argument("--block", type=int, default=128, help="按基因分块计算，控制内存")
    args = ap.parse_args()

    import anndata as ad

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    a = ad.read_h5ad(args.h5ad, backed="r")
    if "spatial" not in a.obsm:
        print("[error] h5ad 里没有 obsm['spatial']，无法计算空间自相关",
              file=sys.stderr)
        raise SystemExit(3)
    xy = np.asarray(a.obsm["spatial"], dtype=float)[:, :2]
    n = xy.shape[0]
    genes_all = np.asarray(a.var_names, dtype=str)
    print(f"[info] {n:,} 细胞 × {len(genes_all):,} 基因")

    # 每细胞总 counts：优先用 obs 里现成的，没有就从矩阵求
    if "nCount_RNA" in a.obs:
        tot = np.asarray(a.obs["nCount_RNA"], dtype=float)
    else:
        tot = np.zeros(n, dtype=float)
    w = build_weights(xy, args.k)
    s0, s1, s2 = moran_stats(w)
    print(f"[info] k={args.k} 邻接，S0={s0:,.0f}")

    # 主对象可能是 log-normalized 的 X（单样本）或 z-score 的 X + counts 层（整合）
    X = expr_matrix(a)
    if tot.sum() == 0:
        # backed 读出来的 X 是 h5py Dataset，没有 .sum()（实测就在这一行崩）。
        # 分块求行和：整块 np.asarray 在 WTx 规模上会把内存吃光。
        tot = row_sums(X)
    tot[tot <= 0] = 1.0
    scale = 1e4 / tot

    rows: list[dict] = []
    n_gene = X.shape[1]
    for start in range(0, n_gene, args.block):
        blk = X[:, start:start + args.block]
        dense = np.asarray(_dense(blk), dtype=np.float64) * scale[:, None]
        nz = (dense > 0).sum(axis=0)                   # 检出细胞数
        means = dense.mean(axis=0)
        z = np.log1p(dense)
        z -= z.mean(axis=0, keepdims=True)             # 中心化
        i_vals = moran_i_block(z, w)
        for j in range(dense.shape[1]):
            gi = start + j
            rows.append({"gene": str(genes_all[gi]),
                         "moran_i": float(i_vals[j]),
                         "n_cells": int(nz[j]),
                         "mean_log": float(np.log1p(dense[:, j]).mean()),
                         "pct_expressed": float(nz[j] / n * 100)})

    df = pd.DataFrame(rows)
    df = df[df["n_cells"] >= args.min_cells].copy()
    if df.empty:
        print(f"[error] 没有基因在 ≥{args.min_cells} 个细胞里检出，无法统计",
              file=sys.stderr)
        raise SystemExit(3)

    # ---- 正态近似的期望/方差（Cliff & Ord）
    e_i = -1.0 / (n - 1) if n > 1 else 0.0
    var_i = (n * n * s1 - n * s2 + 3 * s0 * s0) / ((n * n - 1) * s0 * s0) - e_i ** 2
    var_i = max(var_i, 1e-12)
    zs = (df["moran_i"].to_numpy() - e_i) / np.sqrt(var_i)
    df["z"] = zs
    df["pval"] = 2.0 * norm.sf(np.abs(zs))
    df["qval"] = _bh(df["pval"].to_numpy())
    df = df.sort_values("moran_i", ascending=False).reset_index(drop=True)
    df["rank"] = np.arange(1, len(df) + 1)

    # 导出的表要能直接贴进补充材料：I 留 3 位，z 留 1 位，q 用科学计数法
    # （正态近似下 z 能到 100 量级，裸浮点会写成 0.0 甚至 300 位小数）
    exp = df[["rank", "gene", "n_cells"]].copy()
    exp["moran_i"] = df["moran_i"].round(3)
    exp["z"] = df["z"].round(1)
    exp["qval"] = df["qval"].map(lambda v: "<1e-300" if v <= 0 else f"{v:.2e}")
    exp["pct_expressed"] = df["pct_expressed"].round(1)
    exp["mean_log"] = df["mean_log"].round(2)
    exp.to_csv(out / "spatial_genes.csv", index=False)
    n_sig = int((df["qval"] < 0.05).sum())
    print(f"[info] {len(df):,} 个基因参与统计，q<0.05 的 {n_sig:,} 个")
    for _, r in df.head(8).iterrows():
        print(f"        {r['gene']:<10s} I={r['moran_i']:.3f}  q={r['qval']:.1e}")

    # ---- 图 1：Moran's I 排名（前 top 个）
    top = df.head(args.top).iloc[::-1]
    fig, ax = plt.subplots(figsize=(6.2, max(2.6, .26 * len(top) + 1.4)))
    yy = np.arange(len(top))
    ax.barh(yy, top["moran_i"], height=.66, linewidth=0,
            color=SEQ(0.55 + 0.4 * (top["moran_i"] / max(top["moran_i"].max(), 1e-9))))
    ax.set_yticks(yy)
    ax.set_yticklabels(top["gene"], fontsize=8)
    ax.set_xlabel("Moran's I (spatial autocorrelation)")
    ax.set_title(f"Spatially variable genes \u00b7 top {len(top)} of {len(df):,}")
    no_grid(ax)
    ax.grid(True, axis="x", color="#EAE6F1", lw=.7)
    ax.set_axisbelow(True)
    for y0, v in zip(yy, top["moran_i"]):
        ax.text(v + top["moran_i"].max() * .012, y0, f"{v:.2f}",
                va="center", fontsize=7, color=MUTED)
    ax.set_xlim(0, top["moran_i"].max() * 1.14)
    fig.tight_layout()
    _save(fig, out, "svg_rank")
    plt.close(fig)

    # ---- 图 2：表达量 × 空间自相关（找「表达够高且有格局」的基因）
    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    hi = df[df["qval"] < 0.05]
    lo = df[df["qval"] >= 0.05]
    ax.scatter(lo["mean_log"], lo["moran_i"], s=7, c="#DCD5E6", linewidths=0,
               label=f"q \u2265 0.05 (n={len(lo):,})")
    ax.scatter(hi["mean_log"], hi["moran_i"], s=9, color=SEQ(0.62), linewidths=0,
               alpha=.85, label=f"q < 0.05 (n={len(hi):,})")
    ax.axhline(e_i, color=MUTED, lw=.8, ls="--")
    ax.text(ax.get_xlim()[0], e_i, " E[I]", fontsize=7, color=MUTED, va="bottom")
    lab = df.head(6)
    halo_texts(ax, lw=2.4, size=7.5)
    for _, r in lab.iterrows():
        ax.annotate(r["gene"], (r["mean_log"], r["moran_i"]),
                    xytext=(4, 3), textcoords="offset points", fontsize=7.5,
                    color=INK_2)
    ax.set_xlabel("mean log1p expression")
    ax.set_ylabel("Moran's I")
    ax.set_title("Expression level vs spatial autocorrelation")
    no_grid(ax)
    ax.grid(True, color="#F1EEF5", lw=.7)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=7.5, labelcolor=INK_2, loc="upper left")
    fig.tight_layout()
    _save(fig, out, "svg_scatter")
    plt.close(fig)

    # ---- 图 3：排名前 6 基因的空间表达图（一格一个基因）
    show = df.head(6)["gene"].tolist()
    if show:
        gi = {g: int(np.where(genes_all == g)[0][0]) for g in show}
        ncol = 3
        nrow = int(np.ceil(len(show) / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(3.7 * ncol, 3.4 * nrow))
        axes = np.atleast_2d(axes)
        rng = np.random.default_rng(0)
        sub = np.arange(n)
        if n > 120000:
            sub = rng.choice(n, 120000, replace=False)
        for k, g in enumerate(show):
            ax = axes[k // ncol][k % ncol]
            col = X[:, gi[g]]
            # 画 log1p(CPM)：线性色标下 99 分位被少数极高值拉满，中间梯度全糊在一起
            v = np.log1p(np.asarray(_dense(col)).ravel().astype(float) * scale)
            vmax = float(np.percentile(v[v > 0], 99)) if (v > 0).any() else 1.0
            order = np.argsort(v[sub])            # 高表达的画在上层
            sc = ax.scatter(xy[sub][order, 0], xy[sub][order, 1], c=v[sub][order],
                            s=.55, cmap=SEQ, vmin=0, vmax=max(vmax, 1e-9),
                            linewidths=0, rasterized=True)
            q = float(df.loc[df["gene"] == g, "qval"].iloc[0])
            i_val = float(df.loc[df["gene"] == g, "moran_i"].iloc[0])
            ax.set_title(f"{g}  I={i_val:.2f}  q={q:.1e}", fontsize=9)
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_color("#DCD5E6")
            cb = fig.colorbar(sc, ax=ax, fraction=.032, pad=.012)
            cb.ax.tick_params(labelsize=6, length=2)
            cb.outline.set_linewidth(.5)
        for k in range(len(show), nrow * ncol):
            axes[k // ncol][k % ncol].axis("off")
        fig.suptitle("Top spatially variable genes \u00b7 log1p CPM",
                     fontsize=10)
        fig.tight_layout()
        _save(fig, out, "svg_maps")
        plt.close(fig)

    files = ["svg_rank.png", "svg_rank.pdf", "svg_scatter.png",
             "svg_scatter.pdf", "svg_maps.png", "svg_maps.pdf",
             "spatial_genes.csv"]
    summary = {
        "n_genes": int(len(df)),
        "n_significant": n_sig,
        "k_neighbors": int(args.k),
        "min_cells": int(args.min_cells),
        "n_cells": int(n),
        "expected_i": round(float(e_i), 4),
        "method": "morans_I_knn_row_normalized + normal approximation + BH",
        "top_genes": [{"gene": r["gene"], "moran_i": round(float(r["moran_i"]), 3),
                       "qval": float(f"{r['qval']:.3g}")}
                      for _, r in df.head(10).iterrows()],
        "top_gene": str(df["gene"].iloc[0]),
        "files": files,
    }
    (out / "svg_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
