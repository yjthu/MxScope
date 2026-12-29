#!/usr/bin/env python3
"""差异表达分析：传统「组 vs 其余」+ 空间感知的「界面 vs 内部」。

为什么要分成两套

* **传统差异**回答「这个细胞类型的特征基因是什么」——把所有该类型的细胞当成
  一个整体，和其余细胞比。它有个隐含假设：同类型细胞在空间上是等价的。
* 但在组织里，同一群细胞常常分成「贴着别人长的」和「被同类包住的」两种状态：
  肿瘤边界的上皮、被成纤维包围的免疫细胞、靠近坏死的细胞。这些差异不会出现
  在传统分析里——它们被整体平均掉了。**空间感知差异**把每群细胞按邻域组成
  拆成「界面 / 内部」两组再比，回答的是「长在哪里改变了它的表达」。

统计口径

* 表达量：按每细胞总 counts 归一化到 1e4 后 log1p（`nCount_RNA` 优先）。
* 传统：双侧 Wilcoxon 秩和检验（正态近似），Benjamini–Hochberg 校正；
  logFC = 组内均值 − 组外均值（log1p 尺度），并给出两组检出率。
* 界面：以 kNN 邻域里目标类型的占比划分——≥ `--interface-share` 记为界面，
  ≤ `--interior-share` 记为内部，中间地带不参与（既不贴边也不在内部的细胞
  混进来会把两组的差别冲淡）。仍是 Wilcoxon + BH。
* 空间自相关：对传统差异的 top 基因算 Moran's I（行标准化 kNN 权重），
  用来区分「有空间格局的差异」和「到处都有的差异」——前者更适合做空间图。

输出（前端与报告都按文件名取）

    de_genes.csv        焦点细胞类型的完整差异结果（每行一个 基因×组）
    de_groups.csv       每个焦点组的汇总（细胞数、上下调基因数、top 基因）
    de_interface.csv    界面 vs 内部差异（每行一个 基因×细胞类型×邻居类型）
    de_volcano.png/pdf  火山图（最多 4 个焦点组）
    de_heatmap.png/pdf  各焦点组 top 基因的均值表达热图
    de_interface.png/pdf 界面差异条形图
    de_spatial.png/pdf  界面细胞的空间位置 + 最强界面基因的表达
    de_summary.json     汇总（前端 KPI 用）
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
from scipy.stats import mannwhitneyu

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_SYS = sys
_SYS.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import (BAD, GRID, INK_2, MUTED, OK, PALETTE, SEQ,  # noqa: E402
                       no_grid, palette, save as _save, setup as _setup)
from modutil import expr_matrix  # noqa: E402

_setup()

UP_COLOR = BAD          # 上调：与全站「涨=红」的约定一致
DOWN_COLOR = "#2F5AA8"  # 下调：蓝
SKIP_LABELS = {"", "Unassigned", "Unresolved", "Unknown", "nan", "None"}


def _bh(p: np.ndarray) -> np.ndarray:
    """Benjamini–Hochberg 校正（与 spatial_genes 用同一套实现）。"""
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
    """kNN 权重（行标准化、对称化、不含自身），供 Moran's I 使用。"""
    n = xy.shape[0]
    kk = int(min(max(k, 1), n - 1))
    tree = cKDTree(xy)
    _, idx = tree.query(xy, k=kk + 1)
    idx = np.atleast_2d(idx)[:, 1:]
    rows = np.repeat(np.arange(n), kk)
    w = csr_matrix((np.ones(rows.size), (rows, idx.ravel())), shape=(n, n))
    w = w.maximum(w.T)
    deg = np.asarray(w.sum(axis=1)).ravel()
    deg[deg == 0] = 1.0
    return csr_matrix(w.multiply(1.0 / deg[:, None]))


def neighbour_composition(idx: np.ndarray, labels: np.ndarray,
                          groups: list[str]) -> np.ndarray:
    """每细胞的邻域组成：返回 (n_cells, n_groups) 的占比矩阵。

    用 one-hot 矩阵乘「邻居索引」的方式算，比逐细胞 Counter 快一个量级
    （3 万细胞 × 8 邻居逐个数要几秒，向量化后几十毫秒）。
    """
    n = labels.shape[0]
    pos = {g: i for i, g in enumerate(groups)}
    code = np.array([pos.get(x, -1) for x in labels])
    valid = code >= 0
    k = idx.shape[1]
    # 邻居的类型编码 → one-hot 累加
    nb = code[idx]                       # (n, k)，-1 表示该邻居不属于焦点组
    ok = nb >= 0
    flat = np.zeros((n * k, len(groups)), dtype=np.float32)
    flat[np.arange(n * k)[ok.ravel()], nb.ravel()[ok.ravel()]] = 1.0
    comp = flat.reshape(n, k, len(groups)).sum(axis=1)
    comp /= float(k)                      # 用全部邻居做分母：占比=「周围有多少」
    # 未定类邻居也占名额，否则占比会被系统性放大
    del valid
    return comp


def _wilcox(x: np.ndarray, y: np.ndarray) -> float:
    """双侧 Wilcoxon 秩和 p 值；任一组全同值时返回 1。"""
    if x.size < 3 or y.size < 3:
        return 1.0
    if np.allclose(x, x[0]) and np.allclose(y, y[0]) and np.isclose(x[0], y[0]):
        return 1.0
    try:
        return float(mannwhitneyu(x, y, alternative="two-sided",
                                  method="asymptotic").pvalue)
    except ValueError:
        return 1.0


def moran_i_block(z: np.ndarray, w: csr_matrix) -> np.ndarray:
    num = np.asarray((z * (w @ z)).sum(axis=0)).ravel()
    den = np.asarray((z * z).sum(axis=0)).ravel()
    den[den == 0] = np.nan
    return num / den


def _delong_label(g: str, maxlen: int = 22) -> str:
    return g if len(g) <= maxlen else g[: maxlen - 1] + "…"


def main() -> int:  # noqa: C901 - 分析主线，按步骤读下来比拆碎好
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--adj", default="")
    ap.add_argument("--out", default="runs/diff_expr")
    ap.add_argument("--focus", default="",
                    help="焦点细胞类型，逗号分隔；留空=按细胞数自动取前几个")
    ap.add_argument("--n-focus", type=int, default=4, help="自动挑选的组数")
    ap.add_argument("--k", type=int, default=8, help="邻域邻居数")
    ap.add_argument("--min-pct", type=float, default=10.0,
                    help="任一组内检出率低于该值(%%)的基因不参与检验")
    ap.add_argument("--min-cells", type=int, default=30, help="组内最少细胞数")
    ap.add_argument("--lfc", type=float, default=0.5, help="|logFC| 阈值（标记用）")
    ap.add_argument("--interface-share", type=float, default=0.5,
                    help="邻域里该项目标类型占比 ≥ 该值算「界面」")
    ap.add_argument("--interior-share", type=float, default=0.2,
                    help="邻域里该项目标类型占比 ≤ 该值算「内部」")
    ap.add_argument("--top", type=int, default=20, help="表与图列出前多少基因")
    ap.add_argument("--max-cells", type=int, default=120000,
                    help="绘图抽稀上限，统计仍用全部细胞")
    args = ap.parse_args()

    import anndata as ad

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    a = ad.read_h5ad(args.h5ad, backed="r")
    n_cells = a.n_obs
    genes = np.asarray(a.var_names, dtype=str)
    print(f"[info] {n_cells:,} 细胞 × {len(genes):,} 基因")

    # 分组口径：优先裁决后的 celltype，其次平滑标签，最后退回 Leiden 簇
    key = next((c for c in ("celltype", "celltype_smoothed", "leiden")
                if c in a.obs), "")
    if not key:
        print("[error] h5ad 里没有 celltype / celltype_smoothed / leiden，无法分组",
              file=sys.stderr)
        raise SystemExit(3)
    labels = np.asarray(a.obs[key].astype(str), dtype=object)
    print(f"[info] 分组字段：{key}")

    if "spatial" not in a.obsm:
        print("[error] 缺少 obsm['spatial']，空间感知差异无法进行", file=sys.stderr)
        raise SystemExit(3)
    xy = np.asarray(a.obsm["spatial"], dtype=float)[:, :2]

    # 表达矩阵：稀疏 → 稠密 float32；1000 基因 × 3 万细胞约 130 MB，
    # 靶向 panel 都不会超；超过 6e7 个元素就按基因分块，避免大 sample 换平台时爆内存。
    X = expr_matrix(a)
    tot = (np.asarray(a.obs["nCount_RNA"], dtype=float) if "nCount_RNA" in a.obs
           else np.asarray(X.sum(axis=1)).ravel().astype(float))
    tot[tot <= 0] = 1.0
    scale = (1e4 / tot).astype(np.float32)
    dense = np.empty((n_cells, len(genes)), dtype=np.float32)
    step = max(1, int(6e7 // max(n_cells, 1)))
    for s in range(0, len(genes), step):
        blk = X[:, s:s + step]
        arr = np.asarray(blk.todense(), dtype=np.float32) if not isinstance(blk, np.ndarray) \
            else np.asarray(blk, dtype=np.float32)
        dense[:, s:s + step] = np.log1p(arr * scale[:, None])
    del X

    vc = pd.Series(labels).value_counts()
    valid = [g for g in vc.index if str(g) not in SKIP_LABELS and vc[g] >= args.min_cells]
    if args.focus.strip():
        want = [x.strip() for x in args.focus.split(",") if x.strip()]
        focus = [g for g in want if g in set(valid)]
        missing = [g for g in want if g not in focus]
        if missing:
            print(f"[warn] 这些组不存在或细胞数 < {args.min_cells}：{'、'.join(missing)}")
    else:
        focus = valid[: args.n_focus]
    if not focus:
        print("[error] 没有可分析的组", file=sys.stderr)
        raise SystemExit(3)
    print(f"[info] 焦点组：{'、'.join(focus)}")

    # ---- 1. 传统差异：组 vs 其余 -------------------------------------------
    pct_all = (dense > 0).mean(axis=0) * 100
    de_rows: list[dict] = []
    group_rows: list[dict] = []
    for g in focus:
        m = labels == g
        n_in = int(m.sum())
        xg, xr = dense[m], dense[~m]
        pct_in = (xg > 0).mean(axis=0) * 100
        pct_out = (xr > 0).mean(axis=0) * 100
        keep = (pct_in >= args.min_pct) | (pct_out >= args.min_pct)
        gi = np.where(keep)[0]
        mean_in, mean_out = xg.mean(axis=0), xr.mean(axis=0)
        ps = np.array([_wilcox(xg[:, j], xr[:, j]) for j in gi])
        qs = _bh(ps)
        sub = pd.DataFrame({
            "gene": genes[gi],
            "group": g,
            "n_in": n_in,
            "n_out": int((~m).sum()),
            "mean_in": mean_in[gi].round(4),
            "mean_out": mean_out[gi].round(4),
            "logFC": (mean_in - mean_out)[gi].round(4),
            "pct_in": pct_in[gi].round(2),
            "pct_out": pct_out[gi].round(2),
            "pval": ps,
            "qval": qs,
        })
        sub = sub.sort_values(["qval", "logFC"], ascending=[True, False])
        sig = sub[(sub["qval"] < 0.05) & (sub["logFC"].abs() >= args.lfc)]
        up = int((sig["logFC"] > 0).sum())
        down = int((sig["logFC"] < 0).sum())
        print(f"[info] {g}: {n_in:,} 细胞，q<0.05 且 |logFC|≥{args.lfc} 的基因 {len(sig)}"
              f"（上调 {up} / 下调 {down}）")
        group_rows.append({"group": g, "n_cells": n_in,
                           "n_sig_up": up, "n_sig_down": down,
                           "n_tested": int(len(sub)),
                           "top_up": ", ".join(sig[sig["logFC"] > 0]["gene"].head(5))
                           or "—",
                           "top_down": ", ".join(sig[sig["logFC"] < 0]
                                                 .sort_values("logFC")["gene"].head(5))
                           or "—"})
        # 全表太占地方（1000 行 × 组数），每组留 top 200 足够下游取用
        de_rows.append(sub.head(200))

    de = pd.concat(de_rows, ignore_index=True)

    # ---- 2. 空间感知差异：界面 vs 内部 --------------------------------------
    tree = cKDTree(xy)
    kk = int(min(max(args.k, 2), n_cells - 1))
    _, nbr = tree.query(xy, k=kk + 1)
    nbr = np.atleast_2d(nbr)[:, 1:]
    all_groups = [g for g in valid]
    comp = neighbour_composition(nbr, labels, all_groups)
    gpos = {g: i for i, g in enumerate(all_groups)}

    iface_rows: list[dict] = []
    iface_pairs: list[dict] = []
    for g in focus:
        if g not in gpos:
            continue
        m = labels == g
        # 该组细胞最常见的「异型邻居」：不能拿自己跟自己比
        prof = comp[m].mean(axis=0)
        prof[gpos[g]] = -1.0
        partners = np.argsort(-prof)[:2]
        for pi in partners:
            if prof[pi] <= 0:
                continue
            h = all_groups[pi]
            share = comp[m, pi]
            is_if = share >= args.interface_share
            is_in = share <= args.interior_share
            if is_if.sum() < args.min_cells or is_in.sum() < args.min_cells:
                continue
            sub_m = m.copy()
            idx_cells = np.where(sub_m)[0]
            a_idx = idx_cells[is_if]
            b_idx = idx_cells[is_in]
            xa, xb = dense[a_idx], dense[b_idx]
            pct_a = (xa > 0).mean(axis=0) * 100
            pct_b = (xb > 0).mean(axis=0) * 100
            keep = (pct_a >= args.min_pct) | (pct_b >= args.min_pct)
            gi = np.where(keep)[0]
            ma, mb = xa.mean(axis=0), xb.mean(axis=0)
            ps = np.array([_wilcox(xa[:, j], xb[:, j]) for j in gi])
            qs = _bh(ps)
            sub = pd.DataFrame({
                "group": g, "partner": h, "gene": genes[gi],
                "n_interface": int(is_if.sum()), "n_interior": int(is_in.sum()),
                "mean_interface": ma[gi].round(4), "mean_interior": mb[gi].round(4),
                "logFC": (ma - mb)[gi].round(4),
                "pct_interface": pct_a[gi].round(2), "pct_interior": pct_b[gi].round(2),
                "pval": ps, "qval": qs,
            }).sort_values(["qval", "logFC"], ascending=[True, False])
            sig = sub[(sub["qval"] < 0.05) & (sub["logFC"].abs() >= args.lfc)]
            print(f"[info] 界面 {g}↔{h}: 界面 {int(is_if.sum()):,} / 内部 "
                  f"{int(is_in.sum()):,}，差异基因 {len(sig)}")
            iface_pairs.append({
                "group": g, "partner": h,
                "n_interface": int(is_if.sum()), "n_interior": int(is_in.sum()),
                "n_sig": int(len(sig)),
                "top_gene": str(sig["gene"].iloc[0]) if len(sig) else "",
                "top_logfc": float(sig["logFC"].iloc[0]) if len(sig) else 0.0,
            })
            iface_rows.append(sub.head(120))

    iface = (pd.concat(iface_rows, ignore_index=True) if iface_rows
             else pd.DataFrame(columns=["group", "partner", "gene", "logFC", "qval"]))

    # ---- 3. top 差异基因的空间自相关 ---------------------------------------
    w = build_weights(xy, max(3, min(args.k, 12)))
    top_genes = (de[de["qval"] < 0.05]
                 .assign(rank=lambda d: d.groupby("group")["qval"].rank(method="first"))
                 .query("rank <= 8")["gene"].drop_duplicates().tolist())
    gi = {g: int(np.where(genes == g)[0][0]) for g in top_genes}
    if top_genes:
        z = dense[:, [gi[g] for g in top_genes]].copy()
        z -= z.mean(axis=0, keepdims=True)
        iv = moran_i_block(z, w)
    else:
        iv = np.array([])
    moran = pd.DataFrame({"gene": top_genes, "moran_i": np.round(iv, 3)})

    # ---- 导出 CSV -----------------------------------------------------------
    de_exp = de.copy()
    de_exp["pval"] = de_exp["pval"].map(lambda v: f"{v:.2e}")
    de_exp["qval"] = de_exp["qval"].map(lambda v: f"{v:.2e}")
    de_exp.to_csv(out / "de_genes.csv", index=False)
    pd.DataFrame(group_rows).to_csv(out / "de_groups.csv", index=False)
    if len(iface):
        ie = iface.copy()
        ie["pval"] = ie["pval"].map(lambda v: f"{v:.2e}")
        ie["qval"] = ie["qval"].map(lambda v: f"{v:.2e}")
        ie.to_csv(out / "de_interface.csv", index=False)
    moran.to_csv(out / "de_moran.csv", index=False)

    # ---- 图 1：火山图（最多 4 个焦点组）------------------------------------
    # q 值在这类数据上能到 1e-300（3 万细胞比两组的极小差异）：直接画会把所有
    # 显著点压在图顶一条线上，中间全空。统一在 1e-100 截断，并在轴标签里写明。
    Q_FLOOR = 1e-100
    show = [g for g in focus if (de["group"] == g).any()][:4]
    if show:
        ncol = min(2, len(show))
        nrow = int(np.ceil(len(show) / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(4.9 * ncol, 4.1 * nrow),
                                 squeeze=False)
        for i, g in enumerate(show):
            ax = axes[i // ncol][i % ncol]
            d = de[de["group"] == g]
            lfc, q = d["logFC"].to_numpy(), d["qval"].to_numpy()
            nlp = -np.log10(np.clip(q, Q_FLOOR, 1))
            sig = (q < 0.05) & (np.abs(lfc) >= args.lfc)
            ax.scatter(lfc[~sig], nlp[~sig], s=4, c="#DCD5E6", linewidths=0)
            up = sig & (lfc > 0)
            dn = sig & (lfc < 0)
            ax.scatter(lfc[up], nlp[up], s=7, color=UP_COLOR, linewidths=0, alpha=.9)
            ax.scatter(lfc[dn], nlp[dn], s=7, color=DOWN_COLOR, linewidths=0, alpha=.9)
            ax.axhline(-np.log10(0.05), color=MUTED, lw=.8, ls="--")
            ax.axvline(args.lfc, color=MUTED, lw=.8, ls="--")
            ax.axvline(-args.lfc, color=MUTED, lw=.8, ls="--")
            # 基因名不标在点上（显著点挤在同一高度，文字必然重叠），改成标题下方
            # 一行小字列出最强的几个；读者要看具体位置时对照 CSV 即可。
            top_up = d[up].nlargest(3, "logFC")["gene"].tolist() if up.any() else []
            top_dn = d[dn].nsmallest(3, "logFC")["gene"].tolist() if dn.any() else []
            ax.set_title(f"{_delong_label(g)} vs rest  (n={int((labels == g).sum()):,})\n"
                         f"{int(up.sum())} up / {int(dn.sum())} down",
                         fontsize=9.2, linespacing=1.5)
            bits = []
            if top_up:
                bits.append("up: " + ", ".join(top_up))
            if top_dn:
                bits.append("down: " + ", ".join(top_dn))
            if bits:
                ax.text(0, 1.005, "  ·  ".join(bits), transform=ax.transAxes,
                        fontsize=6.8, color=MUTED, va="bottom", ha="left",
                        clip_on=False)
            ax.set_xlabel("logFC (log1p)")
            ax.set_ylabel(f"−log10 q  (clipped at {Q_FLOOR:.0e})")
            no_grid(ax)
            ax.grid(True, color=GRID, lw=.6)
            ax.set_axisbelow(True)
        for j in range(len(show), nrow * ncol):
            axes[j // ncol][j % ncol].axis("off")
        fig.suptitle("Differential expression · each group vs the rest",
                     fontsize=10.5)
        fig.tight_layout()
        _save(fig, out, "de_volcano")
        plt.close(fig)

    # ---- 图 2：各焦点组 top 基因的均值表达热图 -----------------------------
    heat_genes: list[str] = []
    for g in show:
        d = de[(de["group"] == g) & (de["qval"] < 0.05)]
        heat_genes += d.head(4)["gene"].tolist()
    heat_genes = list(dict.fromkeys(heat_genes))[:24]
    if heat_genes and show:
        mat = np.zeros((len(heat_genes), len(show)))
        for k, g in enumerate(show):
            m = labels == g
            for i, gene in enumerate(heat_genes):
                mat[i, k] = dense[m, int(np.where(genes == gene)[0][0])].mean()
        # 按基因跨组标准化：绝对表达差异会把热图压成两色，看不出组间特异性
        zs = (mat - mat.mean(axis=1, keepdims=True)) / np.clip(
            mat.std(axis=1, keepdims=True), 1e-9, None)
        fig, ax = plt.subplots(figsize=(1.5 + 0.95 * len(show),
                                        max(3.0, .24 * len(heat_genes) + 1.2)))
        vmax = float(np.abs(zs).max()) or 1.0
        im = ax.imshow(zs, cmap="cosmx_div", vmin=-vmax, vmax=vmax, aspect="auto")
        ax.set_xticks(np.arange(len(show)))
        ax.set_xticklabels([_delong_label(g, 14) for g in show], fontsize=8,
                           rotation=28, ha="right")
        ax.set_yticks(np.arange(len(heat_genes)))
        ax.set_yticklabels(heat_genes, fontsize=7.5)
        for i in range(len(heat_genes)):
            for k in range(len(show)):
                ax.text(k, i, f"{mat[i, k]:.1f}", ha="center", va="center",
                        fontsize=6.2, color="#4A3D52")
        ax.set_title("Top differential genes · mean log1p (colour = row z-score)",
                     fontsize=9.5)
        cb = fig.colorbar(im, ax=ax, fraction=.035, pad=.02)
        cb.ax.tick_params(labelsize=6.5, length=2)
        cb.outline.set_linewidth(.5)
        fig.tight_layout()
        _save(fig, out, "de_heatmap")
        plt.close(fig)

    # ---- 图 3：界面差异条形图 ----------------------------------------------
    if len(iface):
        best = sorted(iface_pairs, key=lambda d: -d["n_sig"])[:3]
        fig, axes = plt.subplots(1, len(best), figsize=(4.6 * len(best), 3.9),
                                 squeeze=False)
        for i, pr in enumerate(best):
            ax = axes[0][i]
            d = iface[(iface["group"] == pr["group"]) &
                      (iface["partner"] == pr["partner"]) & (iface["qval"] < 0.05)]
            d = pd.concat([d.nlargest(args.top // 2, "logFC"),
                           d.nsmallest(args.top // 2, "logFC")])
            d = d.sort_values("logFC")
            if d.empty:
                ax.axis("off")
                continue
            colors = [UP_COLOR if v > 0 else DOWN_COLOR for v in d["logFC"]]
            ax.barh(np.arange(len(d)), d["logFC"], color=colors, height=.7,
                    linewidth=0)
            ax.set_yticks(np.arange(len(d)))
            ax.set_yticklabels(d["gene"], fontsize=7)
            ax.axvline(0, color=MUTED, lw=.8)
            ax.set_xlabel("logFC (interface − interior)")
            ax.set_title(f"{_delong_label(pr['group'], 16)}\n"
                         f"interface with {_delong_label(pr['partner'], 16)}",
                         fontsize=8.6)
            no_grid(ax)
            ax.grid(True, axis="x", color=GRID, lw=.6)
            ax.set_axisbelow(True)
        fig.suptitle("Spatially-aware DE · boundary vs interior cells of the same type",
                     fontsize=10.5)
        fig.tight_layout()
        _save(fig, out, "de_interface")
        plt.close(fig)

    # ---- 图 4：界面细胞在切片上的位置 + 最强界面基因表达 -------------------
    if iface_pairs:
        pr = max(iface_pairs, key=lambda d: d["n_sig"])
        if pr["n_sig"] > 0:
            g, h = pr["group"], pr["partner"]
            m = labels == g
            share = comp[m, gpos[h]]
            cells = np.where(m)[0]
            is_if, is_in = share >= args.interface_share, share <= args.interior_share
            rng = np.random.default_rng(0)
            pick = np.arange(n_cells)
            if n_cells > args.max_cells:
                pick = rng.choice(n_cells, args.max_cells, replace=False)
            in_pick = np.zeros(n_cells, dtype=bool)
            in_pick[pick] = True

            fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.4))
            ax = axes[0]
            ax.scatter(xy[pick, 0], xy[pick, 1], s=.5, c="#EFEAF4", linewidths=0,
                       rasterized=True)
            sel_out = cells[~is_if & ~is_in]
            sel_out = sel_out[in_pick[sel_out]]
            if sel_out.size:
                ax.scatter(xy[sel_out, 0], xy[sel_out, 1], s=.8, c="#C9BFD6",
                           linewidths=0, label=f"other {_delong_label(g, 14)}",
                           rasterized=True)
            sel_in = cells[is_in & in_pick[cells]]
            if sel_in.size:
                ax.scatter(xy[sel_in, 0], xy[sel_in, 1], s=1.6, c="#2F5AA8",
                           linewidths=0, alpha=.8, label="interior", rasterized=True)
            sel_if = cells[is_if & in_pick[cells]]
            if sel_if.size:
                ax.scatter(xy[sel_if, 0], xy[sel_if, 1], s=2.2, c=BAD,
                           linewidths=0, alpha=.85, label="interface", rasterized=True)
            ax.set_title(f"{_delong_label(g, 20)} · interface with {_delong_label(h, 18)}",
                         fontsize=9.5)
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_color("#DCD5E6")
            ax.legend(frameon=False, fontsize=7.5, markerscale=6, labelcolor=INK_2,
                      loc="upper right")

            ax = axes[1]
            gi_top = int(np.where(genes == pr["top_gene"])[0][0])
            v = dense[:, gi_top]
            order = np.argsort(v[pick])
            sc = ax.scatter(xy[pick][order, 0], xy[pick][order, 1], c=v[pick][order],
                            s=.7, cmap=SEQ, linewidths=0, rasterized=True)
            ax.set_title(f"{pr['top_gene']} · log1p CPM (all cells)", fontsize=9.5)
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_color("#DCD5E6")
            cb = fig.colorbar(sc, ax=ax, fraction=.036, pad=.012)
            cb.ax.tick_params(labelsize=6.5, length=2)
            cb.outline.set_linewidth(.5)
            fig.suptitle("Where the interface cells sit, and what the top boundary gene looks like",
                         fontsize=10)
            fig.tight_layout()
            _save(fig, out, "de_spatial")
            plt.close(fig)

    # ---- summary ------------------------------------------------------------
    files = [p.name for p in sorted(out.glob("*"))
             if p.suffix in (".png", ".pdf", ".csv", ".json")]
    top_overall = (de[(de["qval"] < 0.05) & (de["logFC"] > 0)]
                   .sort_values("logFC", ascending=False).head(6)["gene"].tolist())
    summary = {
        "group_key": key,
        "n_cells": int(n_cells),
        "n_genes": int(len(genes)),
        "focus_groups": show,
        "n_groups_analysed": len(group_rows),
        "n_sig_up": int(sum(r["n_sig_up"] for r in group_rows)),
        "n_sig_down": int(sum(r["n_sig_down"] for r in group_rows)),
        "lfc_threshold": args.lfc,
        "min_pct": args.min_pct,
        "k_neighbors": kk,
        "interface_share": args.interface_share,
        "interior_share": args.interior_share,
        "n_interface_pairs": len(iface_pairs),
        "n_interface_sig": int(sum(p["n_sig"] for p in iface_pairs)),
        "top_up_genes": top_overall,
        "groups": group_rows,
        "interface_pairs": iface_pairs,
        "spatial_top": [{"gene": r["gene"], "moran_i": float(r["moran_i"])}
                        for _, r in moran.head(8).iterrows()],
        "method": "wilcoxon rank-sum + BH; interface = kNN neighbourhood share",
        "files": files,
    }
    (out / "de_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] {out} · 差异基因 {summary['n_sig_up']}↑/{summary['n_sig_down']}↓ · "
          f"界面比较 {len(iface_pairs)} 对")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
