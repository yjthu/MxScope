#!/usr/bin/env python3
"""细胞通讯：谁在和谁"说话"（配体-受体，ligand-receptor）。

和 ``niche`` / 邻域富集的分工：

* 邻域富集回答「哪些细胞挨得近」——**物理**邻近；
* 本模块回答「哪些细胞之间有成对的配体-受体表达」——**分子**层面的通讯可能。

方法（与 squidpy ``sq.gr.ligrec`` 同一套思路，不引入新依赖）：

1. 谱系取裁决结果（``adjudication.csv``），未定类不参与；
2. 对每个（配体, 受体）对与每个（发送谱系 A, 接收谱系 B）组合，打分
   ``score = mean(L in A) × mean(R in B)``；
3. 置换检验：把谱系标签打乱 N 次重算，得到零分布，取右尾 p 值，BH 校正；
4. 只报 A≠B 且 p<0.05 的组合：自分泌（A→A）在数值上普遍最高，会把所有跨谱系
   结果挤出前几名，所以这一版不纳入；矩阵的对角线因此留空。

局限（写进结果里，不藏着）：本模块只证明「配体在 A、受体在 B 有表达」，
**不等于**细胞间真的发生了信号传导；也没有做空间距离加权（那是邻域富集/共现的活）。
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

_SYS = sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import (GRID, INK, INK_2, MUTED, SEQ, WARM, no_grid,  # noqa: E402
                       palette, save as _save, setup as _setup)
from modutil import expr_matrix  # noqa: E402

_setup()

# 内置精选配体-受体库：只收本平台常见 panel（免疫-肿瘤 1000 基因）里能测到的轴。
# 不是全库（OmniPath 有上万对），但都是文献里反复验证、且能对上细胞类型故事的轴。
LR_LIB: list[tuple[str, str, str]] = [
    # 趋化因子轴：免疫细胞募集
    ("CXCL9", "CXCR3", "chemokine"), ("CXCL10", "CXCR3", "chemokine"),
    ("CXCL12", "CXCR4", "chemokine"), ("CXCL13", "CXCR5", "chemokine"),
    ("CXCL16", "CXCR6", "chemokine"), ("CCL2", "CCR2", "chemokine"),
    ("CCL5", "CCR5", "chemokine"), ("CCL19", "CCR7", "chemokine"),
    ("CCL21", "CCR7", "chemokine"),
    # 细胞因子轴：炎症与免疫抑制
    ("IL6", "IL6R", "cytokine"), ("IL1B", "IL1R1", "cytokine"),
    ("IL15", "IL2RB", "cytokine"), ("IL2", "IL2RB", "cytokine"),
    ("IL7", "IL7R", "cytokine"), ("IL10", "IL10RA", "cytokine"),
    ("IL10", "IL10RB", "cytokine"), ("TGFB1", "TGFBR1", "cytokine"),
    ("TGFB1", "TGFBR2", "cytokine"), ("TNF", "TNFRSF1A", "cytokine"),
    ("IFNG", "IFNGR1", "cytokine"), ("IFNG", "IFNGR2", "cytokine"),
    # 生长因子轴：血管、间质、上皮
    ("VEGFA", "KDR", "growth"), ("VEGFA", "FLT1", "growth"),
    ("VEGFB", "FLT1", "growth"), ("PDGFA", "PDGFRA", "growth"),
    ("PDGFB", "PDGFRB", "growth"), ("EGF", "EGFR", "growth"),
    ("AREG", "EGFR", "growth"), ("HGF", "MET", "growth"),
    ("FGF2", "FGFR1", "growth"),
    # 基质与吞噬
    ("SPP1", "CD44", "matrix"), ("FN1", "ITGB1", "matrix"),
    ("COL1A1", "ITGB1", "matrix"), ("COL1A2", "ITGB1", "matrix"),
    ("LGALS9", "HAVCR2", "checkpoint"), ("MIF", "CD74", "cytokine"),
    ("MIF", "CXCR4", "chemokine"), ("APP", "CD74", "other"),
    # 共刺激 / 共抑制
    ("CD80", "CD28", "checkpoint"), ("CD86", "CD28", "checkpoint"),
    ("CD80", "CTLA4", "checkpoint"), ("CD86", "CTLA4", "checkpoint"),
    ("CD274", "PDCD1", "checkpoint"), ("PDCD1LG2", "PDCD1", "checkpoint"),
]


def load_labels(h5ad: Path, adj: Path | None) -> tuple[np.ndarray, str]:
    import anndata as ad

    a = ad.read_h5ad(h5ad, backed="r")
    obs = a.obs
    if "leiden" not in obs:
        print("[error] h5ad 里没有 leiden 列", file=sys.stderr)
        raise SystemExit(3)
    leiden = obs["leiden"].astype(str).to_numpy()
    if adj and adj.is_file():
        t = pd.read_csv(adj, dtype={"leiden": str})
        if {"leiden", "final"} <= set(t.columns):
            m = dict(zip(t["leiden"].astype(str), t["final"].astype(str)))
            print(f"[info] 谱系取自 {adj.name}（{len(m)} 个簇）")
            return np.array([m.get(g, "Unresolved") for g in leiden], dtype=str), "adjudication"
    if "celltype" in obs:
        print("[info] 没有裁决结果，退回 h5ad 的 celltype 列"
              "（注意：细胞级标签噪声较大，结论要看簇级一致性）")
        _col = "celltype_cluster" if "celltype_cluster" in obs else "celltype"
        return obs[_col].astype(str).to_numpy(), _col
    return leiden, "leiden"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--adj", default="")
    ap.add_argument("--out", default="runs/lr_comm")
    ap.add_argument("--perms", type=int, default=200, help="置换次数")
    ap.add_argument("--min-pct", type=float, default=5.0,
                    help="配体/受体在该谱系至少多少比例的细胞里检出（%）")
    ap.add_argument("--top", type=int, default=20)
    args = ap.parse_args()

    import anndata as ad

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    lab, src = load_labels(Path(args.h5ad), Path(args.adj) if args.adj else None)
    a = ad.read_h5ad(args.h5ad, backed="r")
    genes = list(map(str, a.var_names))
    gi = {g: i for i, g in enumerate(genes)}

    need = sorted({g for lg, rc, _ in LR_LIB for g in (lg, rc) if g in gi})
    print(f"[info] 内置 {len(LR_LIB)} 对，其中 {sum(1 for lg, rc, _ in LR_LIB if lg in gi and rc in gi)} 对"
          f"两边基因都在本 panel 内")

    keep = lab != "Unresolved"
    names = sorted({v for v in lab[keep]})
    if len(names) < 2:
        print("[error] 可用谱系不足 2 种，无法计算通讯", file=sys.stderr)
        raise SystemExit(3)
    code = np.zeros(len(lab), dtype=np.int32)
    lut = {n: i for i, n in enumerate(names)}
    code[keep] = np.array([lut[v] for v in lab[keep]])
    n = len(lab)
    k = len(names)

    X = expr_matrix(a[:, need])
    Xd = np.asarray(X.todense(), dtype=np.float32)
    mean_all = Xd.mean(axis=0)
    pct_all = (Xd > 0).mean(axis=0) * 100

    def group_stats(codes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """每个谱系的均值表达与检出率，(k × g)。"""
        M = np.zeros((k, Xd.shape[1]), dtype=np.float64)
        P = np.zeros((k, Xd.shape[1]), dtype=np.float64)
        cnt = np.zeros(k, dtype=np.float64)
        for c in range(k):
            m = codes == c
            cnt[c] = max(m.sum(), 1)
            if m.any():
                sub = Xd[m]
                M[c] = sub.mean(axis=0, dtype=np.float64)
                P[c] = (sub > 0).mean(axis=0) * 100
        return M, P

    M, P = group_stats(code)
    col = {g: i for i, g in enumerate(need)}

    # ---- 观测值
    rows: list[dict] = []
    for lg, rc, fam in LR_LIB:
        if lg not in gi or rc not in gi:
            continue
        li, ri = col[lg], col[rc]
        for ia in range(k):
            for ib in range(k):
                if ia == ib:
                    continue
                if P[ia, li] < args.min_pct or P[ib, ri] < args.min_pct:
                    continue
                rows.append({"ligand": lg, "receptor": rc, "family": fam,
                             "sender": names[ia], "receiver": names[ib],
                             "score": float(M[ia, li] * M[ib, ri]),
                             "pct_ligand": round(float(P[ia, li]), 1),
                             "pct_receptor": round(float(P[ib, ri]), 1)})
    obs = pd.DataFrame(rows)
    if obs.empty:
        print("[error] 没有配体-受体对通过检出率门槛，无法检验", file=sys.stderr)
        raise SystemExit(3)

    # ---- 置换：打乱谱系标签，重算同一批组合的分数
    obs_idx = obs.apply(lambda r: (r["ligand"], r["receptor"], r["sender"], r["receiver"]), axis=1)
    null = np.zeros((args.perms, len(obs)), dtype=np.float32)
    rng = np.random.default_rng(0)
    for t in range(args.perms):
        perm = code.copy()
        rng.shuffle(perm[keep] if keep.any() else perm)
        Mp, _ = group_stats(perm)
        for j, (lg, rc, sa, sb) in enumerate(obs_idx):
            null[t, j] = Mp[lut[sa], col[lg]] * Mp[lut[sb], col[rc]]
    pval = ((null >= obs["score"].to_numpy()[None, :]).sum(axis=0) + 1) / (args.perms + 1)

    # BH
    order = np.argsort(pval)
    q = pval[order] * len(pval) / (np.arange(len(pval)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    qv = np.empty_like(q)
    qv[order] = np.clip(q, 0, 1)

    obs["pval"] = pval
    obs["qval"] = qv
    obs = obs.sort_values("score", ascending=False).reset_index(drop=True)
    sig = obs[(obs["qval"] < 0.05) & (obs["score"] > 0)].copy()
    # 导出的表要能直接进补充材料：分数留 3 位，p/q 用科学计数法
    exp = sig.copy()
    exp["score"] = exp["score"].round(3)
    exp["pval"] = exp["pval"].map(lambda v: f"{v:.2e}")
    exp["qval"] = exp["qval"].map(lambda v: f"{v:.2e}")
    exp.to_csv(out / "lr_pairs.csv", index=False)
    print(f"[info] 通过检出率门槛的组合 {len(obs)}，q<0.05 的 {len(sig)}")

    top = sig.head(args.top)
    if top.empty:
        top = obs.head(args.top)

    # ---- 图 1：最强的前若干对
    fig, ax = plt.subplots(figsize=(7.6, max(2.6, .30 * len(top) + 1.5)))
    yy = np.arange(len(top))[::-1]
    vals = top["score"].to_numpy()
    ax.barh(yy, vals, height=.62, linewidth=0, color=SEQ(.6))
    ax.set_yticks(yy)
    ax.set_yticklabels([f"{r.ligand} → {r.receptor}   {r.sender}→{r.receiver}"
                        for r in top.itertuples()], fontsize=7.6)
    ax.set_xlabel("Interaction score (mean ligand × mean receptor)")
    ax.set_title(f"Top ligand-receptor interactions · {len(sig)} significant pairs "
                 f"· {args.perms} permutations")
    no_grid(ax)
    ax.grid(True, axis="x", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.set_xlim(0, vals.max() * 1.16)
    for y0, v in zip(yy, vals):
        ax.text(v + vals.max() * .012, y0, f"{v:.2f}", va="center",
                fontsize=6.8, color=MUTED)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    _save(fig, out, "lr_top_pairs")
    plt.close(fig)

    # ---- 图 2：发送 → 接收 的总强度矩阵（含自分泌对角线）
    # 一张图讲不完「谁跟谁说话」：矩阵给数值，网络图给拓扑（谁是枢纽、是否存在小团体），
    # 堆叠图给「这条边靠哪几条轴撑着」。三者共用同一份 use/mat，口径不会互相打架。
    use = sig if not sig.empty else obs.head(max(args.top, 10))
    note = "" if not sig.empty else f" · no pair at q<0.05, top {len(use)} by score"
    mat = np.zeros((k, k))
    for r in use.itertuples():
        mat[names.index(r.sender), names.index(r.receiver)] += r.score
    fig, ax = plt.subplots(figsize=(4.8, 4.2))
    vmax = mat.max() if mat.max() > 0 else 1.0
    im = ax.imshow(mat, cmap=SEQ, vmin=0, vmax=vmax)
    ax.set_xticks(range(k)); ax.set_yticks(range(k))
    ax.set_xticklabels(names, rotation=32, ha="right", fontsize=8)
    ax.set_yticklabels(names, fontsize=8)
    ax.set_xlabel("Receiver"); ax.set_ylabel("Sender")
    ax.set_title("Signalling strength between lineages\n(autocrine A\u2192A excluded)" + note,
                 fontsize=10)
    for i in range(k):
        for j in range(k):
            if mat[i, j] <= 0:
                continue
            ax.text(j, i, f"{mat[i, j]:.1f}", ha="center", va="center", fontsize=7,
                    color="#fff" if mat[i, j] > vmax * .55 else INK_2)
    cb = fig.colorbar(im, ax=ax, fraction=.045, pad=.02)
    cb.set_label("summed score", fontsize=7)
    cb.ax.tick_params(labelsize=6)
    fig.tight_layout()
    _save(fig, out, "lr_matrix")
    plt.close(fig)

    # ---- 逐边汇总：一对谱系之间可能由好几条轴撑着，网络图与堆叠图都要这个口径
    edges: list[dict] = []
    for i in range(k):
        for j in range(k):
            if i == j or mat[i, j] <= 0:
                continue
            sub = use[(use["sender"] == names[i]) & (use["receiver"] == names[j])]
            best = sub.loc[sub["score"].idxmax()] if len(sub) else None
            edges.append({
                "sender": names[i], "receiver": names[j],
                "weight": float(mat[i, j]), "n_axes": int(len(sub)),
                "top_axis": f"{best['ligand']}\u2192{best['receptor']}" if best is not None else "",
                "top_family": str(best["family"]) if best is not None else "",
            })
    edges.sort(key=lambda e: -e["weight"])

    # ---- 图 3：通讯网络（圆形布局，箭头=方向，线宽=强度，点大小=该谱系参与的总强度）
    # 为什么用圆：谱系数量常是 5~12，圆形布局没有坐标轴含义、不会暗示「距离」，
    # 且标签沿圆周排开不打架。边的弧度按是否有反向通讯决定——双向的走两条弧，
    # 一眼能看出「是互惠还是一头热」。
    out_str = mat.sum(axis=1)
    in_str = mat.sum(axis=0)
    total = out_str + in_str
    ang = np.pi / 2 - np.arange(k) * 2 * np.pi / k
    pos = np.column_stack([np.cos(ang), np.sin(ang)])
    tmax = max(float(total.max()), 1e-9)
    smax = max(float(mat.max()), 1e-9)
    area = 150 + 1750 * np.sqrt(total / tmax)
    colr = palette(max(k, 3))

    fig, ax = plt.subplots(figsize=(6.6, 6.6))
    ax.set_aspect("equal")
    ax.set_xlim(-1.45, 1.45); ax.set_ylim(-1.62, 1.30)
    ax.axis("off")
    from matplotlib.patches import FancyArrowPatch
    from matplotlib.lines import Line2D
    import matplotlib.patheffects as pe
    both = {(e["sender"], e["receiver"]) for e in edges}

    def arc_rad(sa: str, sb: str) -> float:
        """双向通讯走两条弧（一正一负），单向往一侧鼓，一眼看出是不是互惠。"""
        return 0.22 if (sb, sa) in both else 0.11

    def arc_mid(p0, p1, rad: float):
        """arc3 的贝塞尔中点——直接拿弦中点当锚点会把标签甩到别处去。"""
        mx, my = (p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2
        dx, dy = p1[0] - p0[0], p1[1] - p0[1]
        c = np.array([mx + rad * dy, my - rad * dx])
        return 0.25 * np.asarray(p0) + 0.5 * c + 0.25 * np.asarray(p1)

    rad_pt = np.sqrt(area / np.pi)  # scatter 的 s 是面积(pt²)，半径 = sqrt(s/π)
    for e in sorted(edges, key=lambda e: e["weight"]):  # 弱的先画，强的压在上面
        i, j = names.index(e["sender"]), names.index(e["receiver"])
        w = float(np.sqrt(e["weight"] / smax))
        ax.add_patch(FancyArrowPatch(
            pos[i], pos[j], connectionstyle=f"arc3,rad={arc_rad(e['sender'], e['receiver'])}",
            arrowstyle="-|>,head_length=0.62,head_width=0.30",
            mutation_scale=8 + 6 * w, lw=0.8 + 3.6 * w, color=SEQ(0.5),
            alpha=0.30 + 0.55 * w,
            shrinkA=rad_pt[i] + 1.5, shrinkB=rad_pt[j] + 1.0,
            zorder=2, joinstyle="miter"))
    ax.scatter(pos[:, 0], pos[:, 1], s=area, c=colr, edgecolors="#FFFFFF",
               linewidths=1.8, zorder=3)
    # 标签沿半径向外推，按左右半圆对齐，避免压住圆弧
    for t, (x, y) in zip(names, pos):
        ha = "left" if x > 0.02 else ("right" if x < -0.02 else "center")
        ax.text(x * 1.20, y * 1.20, t, ha=ha, va="center", fontsize=8.8,
                color=INK, zorder=4)
    # 只给最强的几条边标轴名：标多了会糊成一团，细节留给矩阵图与 lr_pairs.csv。
    # 同一条轴常出现在好几条边上（MIF→CD74 尤其常见），重复标注只会让人以为画重了。
    labeled: set[str] = set()
    for e in edges:
        if e["top_axis"] in labeled:
            continue
        if len(labeled) >= 3:
            break
        labeled.add(e["top_axis"])
        i, j = names.index(e["sender"]), names.index(e["receiver"])
        m = arc_mid(pos[i], pos[j], arc_rad(e["sender"], e["receiver"]))
        ax.text(m[0], m[1], e["top_axis"], fontsize=6.8, color=INK_2,
                ha="center", va="center", zorder=5,
                path_effects=[pe.withStroke(linewidth=2.8, foreground="#FFFFFF")])
    ax.set_title(f"Communication network \u00b7 {len(edges)} directed edges \u00b7 "
                 f"{len(use)} interactions" + note, fontsize=10, pad=10)
    # 图例只讲编码方式（点大小/线宽都相对最强那条边），不写任何样本相关的数字说明
    frac = (0.22, 0.5, 1.0)
    handles = [Line2D([], [], marker="o", ls="", markerfacecolor=MUTED,
                      markeredgecolor="#FFFFFF", markersize=4.5 + 3.6 * f)
               for f in frac]
    handles += [Line2D([], [], color=SEQ(0.5), lw=0.9 + 3.4 * f) for f in frac]
    ax.legend(handles=handles, labels=[""] * len(handles), frameon=False,
              ncol=2, loc="lower center", bbox_to_anchor=(0.5, 0.0),
              title="node size = total strength \u00b7 line width = edge weight",
              title_fontsize=6.8, handletextpad=0.6, columnspacing=1.8,
              borderpad=0.15, labelspacing=0.35)
    fig.tight_layout()
    _save(fig, out, "lr_network")
    plt.close(fig)

    # ---- 图 4：前若干条边由哪些轴撑着（堆叠条，按家族着色）
    # 网络图只能告诉你「A 和 B 有通讯」，这张图回答「靠的是哪几条轴」——
    # 同一对谱系既可能靠趋化因子募集，也可能靠检查点抑制，落点完全不同。
    top_edges = edges[:12]
    if top_edges:
        detail = []
        for e in top_edges:
            sub = use[(use["sender"] == e["sender"]) & (use["receiver"] == e["receiver"])]
            detail.append((e, sub.groupby("family")["score"].sum()))
        # 家族顺序**全图统一**（按总量降序）：每行色块顺序一致，读者才能横向比较；
        # 若各行各自排序，同样的颜色在不同行代表不同位置，图就没法看了。
        fam_total: dict[str, float] = {}
        for _, by in detail:
            for fam, v in by.items():
                fam_total[fam] = fam_total.get(fam, 0.0) + float(v)
        fams = sorted(fam_total, key=lambda f: -fam_total[f])
        fam_color = dict(zip(fams, palette(max(len(fams), 3))))
        fig, ax = plt.subplots(figsize=(7.6, max(2.4, .42 * len(detail) + 2.1)))
        yy = np.arange(len(detail))[::-1]
        xmax = max(e["weight"] for e, _ in detail) * 1.18
        for y0, (e, by) in zip(yy, detail):
            left = 0.0
            for fam in fams:
                v = float(by.get(fam, 0.0))
                if v <= 0:
                    continue
                ax.barh(y0, v, left=left, height=.62, linewidth=0,
                        color=fam_color[fam])
                left += v
            ax.text(left + xmax * .015, y0, f"{e['n_axes']} axes",
                    va="center", ha="left", fontsize=6.6, color=MUTED)
        ax.set_yticks(yy)
        ax.set_yticklabels([f"{e['sender']} \u2192 {e['receiver']}" for e, _ in detail],
                           fontsize=7.6)
        ax.set_xlabel("Summed interaction score")
        ax.set_title("What carries each edge \u00b7 stacked by ligand family", fontsize=10)
        no_grid(ax)
        ax.grid(True, axis="x", color=GRID, lw=.7)
        ax.set_axisbelow(True)
        ax.set_xlim(0, xmax)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.legend(handles=[Line2D([], [], color=fam_color[f], lw=6, label=f) for f in fams],
                  frameon=False, fontsize=6.6, ncol=min(len(fams), 4),
                  loc="upper center", bbox_to_anchor=(0.5, -0.13), handlelength=1.1,
                  columnspacing=1.2, handletextpad=0.5)
        fig.tight_layout()
        _save(fig, out, "lr_family")
        plt.close(fig)

    # 节点表：枢纽谱系与「净发送/净接收」倾向，报告里可直接引用
    nodes = pd.DataFrame([{
        "lineage": names[i],
        "out_strength": round(float(out_str[i]), 3),
        "in_strength": round(float(in_str[i]), 3),
        "total_strength": round(float(total[i]), 3),
        "n_out_edges": int((mat[i] > 0).sum()),
        "n_in_edges": int((mat[:, i] > 0).sum()),
        "balance": round(float((out_str[i] - in_str[i]) / total[i]), 3) if total[i] > 0 else 0.0,
        "top_partner": (max(((names[j], mat[i, j] + mat[j, i]) for j in range(k)
                             if j != i), key=lambda t: t[1])[0] if k > 1 else ""),
    } for i in range(k)]).sort_values("total_strength", ascending=False)
    nodes.to_csv(out / "lr_nodes.csv", index=False)
    hub_out = str(nodes.iloc[0]["lineage"]) if len(nodes) else ""
    hub_in = (str(nodes.sort_values("in_strength", ascending=False).iloc[0]["lineage"])
              if len(nodes) else "")

    files = ["lr_top_pairs.png", "lr_top_pairs.pdf", "lr_matrix.png",
             "lr_matrix.pdf", "lr_network.png", "lr_network.pdf",
             "lr_family.png", "lr_family.pdf", "lr_pairs.csv", "lr_nodes.csv"]

    summary = {
        "n_cells": int(n),
        "n_cells_used": int(keep.sum()),
        "n_lineages": k,
        "lineages": names,
        "label_source": src,
        "n_library_pairs": len(LR_LIB),
        "n_assayable_pairs": int(sum(1 for lg, rc, _ in LR_LIB if lg in gi and rc in gi)),
        "n_tested": int(len(obs)),
        "n_significant": int(len(sig)),
        "n_permutations": int(args.perms),
        "min_pct": float(args.min_pct),
        "method": "mean ligand x mean receptor + label permutation + BH",
        # 网络口径：边=有显著互作的（发送,接收）有序对；强度=该边上所有轴的分数和
        "n_edges": int(len(edges)),
        "hub_sender": hub_out,
        "hub_receiver": hub_in,
        "n_bidirectional_pairs": int(sum(1 for (s, r) in both if (r, s) in both) // 2),
        "top_edges": [{"from": e["sender"], "to": e["receiver"],
                       "weight": round(e["weight"], 3), "n_axes": e["n_axes"],
                       "top_axis": e["top_axis"]} for e in edges[:6]],
        "top_pairs": [{"lr": f"{r.ligand}->{r.receptor}", "sender": r.sender,
                       "receiver": r.receiver, "score": round(float(r.score), 3),
                       "qval": float(f"{r.qval:.2g}")}
                      for r in top.head(10).itertuples()],
        "top_axis": (f"{top.iloc[0].ligand}->{top.iloc[0].receptor}" if len(top) else ""),
        "files": files,
    }
    (out / "lr_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
