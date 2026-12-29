#!/usr/bin/env python3
"""空间生态位（spatial niche）：把每个细胞的「邻居组成」聚成几种微环境。

和主线的空间邻域分析不是一回事：

* 邻域富集（``cosmx_spatial_neighborhood``）回答「哪种细胞爱挨着哪种细胞」，
  输出的是谱系两两之间的 log2 富集；
* 本模块回答「这片组织由几种微环境组成、每种各由什么细胞撑起来」，输出的是
  每个细胞一个 niche 标签 + 每个 niche 的谱系构成。

做法是标准的三步：kNN 邻域 → 邻域组成的谱系比例向量 → 对比例向量聚类。比例
向量只依赖「谁在我周围」，与测序深度、表达量无关，所以低深度区域不会因为
表达弱而被单独划成一类。

输入为任务产物（``p1/adata_p1.h5ad`` 的 ``obsm['spatial']`` 与 leiden，
以及 ``adjudicate/adjudication.csv`` 的最终谱系）；不需要原始数据。
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter, MaxNLocator
from scipy.spatial import cKDTree

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_SYS = sys
_SYS.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import (BAD, INK_2, MUTED, PALETTE, halo_texts,  # noqa: E402
                       no_grid, save as _save, setup as _setup)

_setup()


def load_cells(h5ad: Path, adj: Path | None):
    """取坐标与谱系标签。

    标签优先用裁决结果（adjudication.csv 的 leiden → final），没有裁决结果时
    退回 h5ad 自带的 ``celltype``；两者都没有就把 leiden 当标签用——虽然粒度
    更细，但至少每个细胞都有归属。
    """
    import anndata as ad

    a = ad.read_h5ad(h5ad, backed="r")
    if "spatial" not in a.obsm:
        print("[error] h5ad 里没有 obsm['spatial']，无法做空间生态位",
              file=sys.stderr)
        raise SystemExit(3)
    xy = np.asarray(a.obsm["spatial"], dtype=float)[:, :2]
    obs = a.obs
    leiden = obs["leiden"].astype(str).to_numpy() if "leiden" in obs else None
    if leiden is None:
        print("[error] h5ad 里没有 leiden 列（任务可能没跑到聚类阶段）",
              file=sys.stderr)
        raise SystemExit(3)

    lab = None
    if adj and Path(adj).is_file():
        t = pd.read_csv(adj, dtype={"leiden": str})
        if {"leiden", "final"} <= set(t.columns):
            m = dict(zip(t["leiden"].astype(str), t["final"].astype(str)))
            lab = np.array([m.get(g, "Unresolved") for g in leiden])
            print(f"[info] 谱系取自 {Path(adj).name}（{len(m)} 个簇）")
    if lab is None and "celltype" in obs:
        _col = "celltype_cluster" if "celltype_cluster" in obs else "celltype"
        lab = obs[_col].astype(str).to_numpy()
        print("[info] 谱系取自 h5ad 的 celltype 列")
    if lab is None:
        lab = leiden
        print("[info] 没有谱系标签，退回用 leiden 簇号当类别")
    return xy, np.asarray(lab, dtype=str), np.asarray(leiden)


def neighborhood_composition(xy: np.ndarray, code: np.ndarray, k: int) -> np.ndarray:
    """每个细胞的 k 邻居（含自己）在各谱系上的占比。

    用 kNN 而不是固定半径：CosMx 的细胞密度在肿瘤区和间质区能差好几倍，
    固定半径会让致密区取到上百个邻居、稀疏区只有两三个，组成向量的噪声
    差别掩盖真实差异。
    """
    n = xy.shape[0]
    kk = int(min(max(k, 3), n))
    tree = cKDTree(xy)
    _, idx = tree.query(xy, k=kk)
    idx = np.atleast_2d(idx)
    labs = code[idx]                      # (n, kk)
    nl = int(code.max()) + 1
    comp = np.zeros((n, nl), dtype=np.float32)
    for j in range(kk):
        comp[np.arange(n), labs[:, j]] += 1.0
    comp /= comp.sum(axis=1, keepdims=True)
    return comp


def cluster_niches(comp: np.ndarray, k: int) -> tuple[np.ndarray, float]:
    """对邻域组成做 KMeans；返回标签与轮廓系数（子采样估计）。"""
    from sklearn.cluster import KMeans
    from sklearn.metrics import silhouette_score

    n = comp.shape[0]
    k = int(max(2, min(k, n - 1)))
    km = KMeans(n_clusters=k, n_init=10, random_state=0).fit(comp)
    labels = km.labels_
    rng = np.random.default_rng(0)
    sub = np.arange(n) if n <= 5000 else rng.choice(n, 5000, replace=False)
    try:
        sil = float(silhouette_score(comp[sub], labels[sub]))
    except Exception:  # noqa: BLE001 - 某类只剩 1 个点时 silhouette 会报错
        sil = float("nan")
    return labels, sil


def name_niches(labels: np.ndarray, lab: np.ndarray, order: list[str]) -> list[dict]:
    """按细胞数从多到少排序，并给每个 niche 起一个「主导谱系」名字。"""
    out = []
    for c in np.unique(labels):
        m = labels == c
        n = int(m.sum())
        vc = pd.Series(lab[m]).value_counts()
        top = str(vc.index[0])
        share = float(vc.iloc[0] / n)
        second = str(vc.index[1]) if len(vc) > 1 else ""
        share2 = float(vc.iloc[1] / n) if len(vc) > 1 else 0.0
        # 命名规则：主导到 3/4 以上才叫「xx-rich」；否则写「A + B」，把第二谱系
        # 也带上——否则三个上皮主导但配比不同的 niche 会得到三个一样的名字，
        # 图上根本分不出谁是谁。
        if share >= 0.75:
            name = f"{top}-rich"
        elif second:
            name = f"{top} + {second}"
        else:
            name = top
        out.append({"raw": int(c), "n": n, "top": top, "top_share": share,
                    "second": second, "second_share": share2,
                    "name": name, "counts": vc.to_dict()})
    # 同名的（比如两个都是「Epithelial + Myeloid」但配比不同）加主导占比区分，
    # 否则图例里会出现两行一模一样的字，读者无法对应到颜色。
    base = pd.Series([d["name"] for d in out])
    dup = set(base[base.duplicated(keep=False)])
    for d in out:
        if d["name"] in dup:
            d["name"] = f"{d['name']} ({d['top_share'] * 100:.0f}%)"
    out.sort(key=lambda d: -d["n"])
    for i, d in enumerate(out, 1):
        d["niche"] = i
    return out


def draw_map(out: Path, xy: np.ndarray, labels: np.ndarray, meta: list[dict],
             stem: str, title: str) -> None:
    """全片按 niche 着色。两万多个点用不着抽稀，rasterized 保证 PDF 不臃肿。"""
    x0, x1 = float(xy[:, 0].min()), float(xy[:, 0].max())
    y0, y1 = float(xy[:, 1].min()), float(xy[:, 1].max())
    w_, h_ = max(x1 - x0, 1.0), max(y1 - y0, 1.0)
    fw = min(8.4, max(4.6, 6.6 * w_ / h_))
    fig, ax = plt.subplots(figsize=(fw, 6.6))
    total = len(labels)
    for i, d in enumerate(meta):
        m = labels == d["raw"]
        if not m.any():
            continue
        num = d.get("niche")
        prefix = f"{num} \u00b7 " if num not in ("", None) else ""
        ax.scatter(xy[m, 0], xy[m, 1], s=1.8, linewidths=0,
                   color=PALETTE[i % len(PALETTE)], rasterized=True,
                   label=f"{prefix}{d['name']} ({d['n']:,} \u00b7 "
                         f"{d['n'] / total * 100:.0f}%)")
    no_grid(ax)
    ax.invert_yaxis()
    ax.set_aspect("equal")
    # 同一张玻片上常有多个取材块，中间隔着几毫米空白；不标注的话会被当成
    # 「这块切片没测到」。用最大 y 间隔判定，和 spatial_map 同一套做法。
    ys = np.sort(xy[:, 1])
    if len(ys) > 2:
        gaps = np.diff(ys)
        gi = int(np.argmax(gaps))
        if float(gaps[gi]) > 0.12 * h_:
            gx = x0 + 0.5 * w_
            ax.annotate("", xy=(gx, ys[gi]), xytext=(gx, ys[gi + 1]),
                        arrowprops=dict(arrowstyle="<->", color=MUTED, lw=1.0,
                                        shrinkA=0, shrinkB=0))
            ax.text(gx + 0.03 * w_, (ys[gi] + ys[gi + 1]) / 2,
                    f"no tissue \u00b7 gap {gaps[gi]:,.0f} px",
                    rotation=90, va="center", ha="left", fontsize=8,
                    color=MUTED)
    ax.set_xlim(x0 - .02 * w_, x1 + .02 * w_)
    ax.set_ylim(y1 + .02 * h_, y0 - .02 * h_)
    # 图幅比数据窄时默认刻度会挤在一起（10000 与 11000 直接叠字），
    # 限死刻度个数并加千分位
    ax.xaxis.set_major_locator(MaxNLocator(5, integer=True))
    ax.yaxis.set_major_locator(MaxNLocator(6, integer=True))
    # 坐标是 px，五位数直接写出来在窄图上会挤成「1000011000」；
    # 换成 k px 后标签只有 3 个字符，怎么缩都不会叠
    fmt = FuncFormatter(lambda v, _: f"{v / 1000:,.0f}k")
    ax.xaxis.set_major_formatter(fmt)
    ax.yaxis.set_major_formatter(fmt)
    ax.set_xlabel("global x (k px)")
    ax.set_ylabel("global y (k px)")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=8, markerscale=4,
              loc="upper left", bbox_to_anchor=(1.01, 1.0),
              labelcolor=INK_2, handletextpad=.4)
    fig.tight_layout()
    _save(fig, out, stem)
    plt.close(fig)


def draw_composition(out: Path, meta: list[dict], lineages: list[str],
                     stem: str) -> None:
    """每个 niche 的谱系构成（100% 堆叠横条）。

    堆叠条比饼图好读：同一谱系在各 niche 之间是同一段位置、同一种颜色，
    扫一眼就能看出「这个谱系只出现在某几种微环境里」。
    """
    k = len(meta)
    fig, ax = plt.subplots(figsize=(8.4, max(2.4, .52 * k + 1.5)))
    y = np.arange(k)[::-1]
    left = np.zeros(k)
    for i, lin in enumerate(lineages):
        vals = np.array([d["counts"].get(lin, 0) / d["n"] * 100 for d in meta])
        if vals.sum() == 0:
            continue
        ax.barh(y, vals, left=left, height=.62, linewidth=0,
                color=PALETTE[i % len(PALETTE)], label=lin)
        for yy, lf, v in zip(y, left, vals):
            if v >= 11:      # 太窄的段写字会压到邻居上，留白比标数清楚
                ax.text(lf + v / 2, yy, f"{v:.0f}", ha="center", va="center",
                        fontsize=7, color="white", fontweight="bold")
        left += vals
    ax.set_yticks(y)
    ax.set_yticklabels([f"{d['niche']} \u00b7 {d['name']}" for d in meta],
                       fontsize=8.5)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share of cells in the niche (%)")
    ax.set_ylabel("Niche \u00b7 dominant lineage")
    ax.set_title("Lineage composition per niche")
    ax.grid(False, axis="y")
    ax.legend(frameon=False, fontsize=7.5, labelcolor=INK_2, ncol=2,
              loc="upper left", bbox_to_anchor=(0, -.14))
    fig.tight_layout()
    _save(fig, out, stem)
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--adj", default="", help="adjudication.csv；留空用 h5ad 的 celltype")
    ap.add_argument("--out", default="runs/niche")
    ap.add_argument("--k-niche", type=int, default=5, help="分成几种微环境")
    ap.add_argument("--n-neighbors", type=int, default=30,
                    help="邻域取多少个最近邻（含自身）")
    ap.add_argument("--max-cells-plot", type=int, default=80000,
                    help="超过该细胞数时随机抽稀出图，统计仍用全部细胞")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    xy, lab, leiden = load_cells(Path(args.h5ad), Path(args.adj) if args.adj else None)
    # Unresolved 不参与聚类：它是「没判出来」而不是一类细胞，把它当独立谱系
    # 会让所有低深度区域自动聚成一类「未定类微环境」，那不是生物学结论。
    keep = lab != "Unresolved"
    print(f"[info] 细胞 {len(lab):,}，其中未定类 {int((~keep).sum()):,} 不参与邻域组成")

    names = sorted({v for v in lab[keep]})
    if len(names) < 2:
        print(f"[error] 可用谱系只有 {len(names)} 种，无法区分微环境；"
              "请先完成任务注释或改用更细的标签", file=sys.stderr)
        raise SystemExit(3)
    code = np.zeros(len(lab), dtype=np.int32)
    lut = {n: i for i, n in enumerate(names)}
    code[keep] = np.array([lut[v] for v in lab[keep]])

    comp = neighborhood_composition(xy, code, args.n_neighbors)
    comp[~keep] = 0.0
    if keep.sum() < 50:
        print("[error] 可用于聚类的细胞不足 50 个", file=sys.stderr)
        raise SystemExit(3)

    labels_raw, sil = cluster_niches(comp[keep], args.k_niche)
    labels = np.full(len(lab), -1, dtype=np.int32)
    labels[keep] = labels_raw
    meta = name_niches(labels_raw, lab[keep], names)
    print(f"[info] k={len(meta)}  轮廓系数 {sil:.3f}")
    for d in meta:
        print(f"       niche {d['niche']} {d['name']:<22s} n={d['n']:>7,} "
              f"top={d['top']} ({d['top_share'] * 100:.0f}%)")

    # ---- 出图（未定类灰色垫底，避免它在图例里抢占调色板）
    plot_meta = list(meta)
    if (~keep).any():
        # 未定类没有 niche 编号（它不是聚类出来的类别），图例里不写序号
        plot_meta.append({"raw": -1, "niche": "", "n": int((~keep).sum()),
                          "name": "Unresolved", "top": "Unresolved",
                          "top_share": 1.0,
                          "counts": {"Unresolved": int((~keep).sum())}})
    n_plot = len(plot_meta)
    if n_plot > len(PALETTE):
        print(f"[warn] niche 数 {n_plot} 超过色板长度，颜色会循环", file=sys.stderr)

    rng = np.random.default_rng(0)
    sub = np.arange(len(labels))
    if len(sub) > args.max_cells_plot:
        sub = rng.choice(len(sub), args.max_cells_plot, replace=False)
    draw_map(out, xy[sub], labels[sub], plot_meta, "niche_map",
             f"Spatial niches \u00b7 k={len(meta)} \u00b7 {len(lab):,} cells "
             f"\u00b7 {args.n_neighbors}-NN composition")
    draw_composition(out, meta, names, "niche_composition")

    # ---- 表
    cells = pd.DataFrame({
        "cell_id": np.arange(len(labels)),
        "x": xy[:, 0].round(2), "y": xy[:, 1].round(2),
        "leiden": leiden,
        "lineage": lab,
        "niche": [next((d["niche"] for d in plot_meta if d["raw"] == v), "")
                  for v in labels],
    })
    cells.to_csv(out / "niche_cells.csv", index=False)
    comp_rows = []
    for d in meta:
        row = {"niche": d["niche"], "name": d["name"], "n_cells": d["n"],
               "pct": round(d["n"] / len(lab) * 100, 2),
               "dominant": d["top"],
               "dominant_pct": round(d["top_share"] * 100, 2)}
        for lin in names:
            row[lin] = round(d["counts"].get(lin, 0) / d["n"] * 100, 2)
        comp_rows.append(row)
    pd.DataFrame(comp_rows).to_csv(out / "niche_composition.csv", index=False)

    files = ["niche_map.png", "niche_map.pdf", "niche_composition.png",
             "niche_composition.pdf", "niche_cells.csv", "niche_composition.csv"]
    summary = {
        "k_niche": len(meta),
        "n_neighbors": int(args.n_neighbors),
        "n_cells": int(len(lab)),
        "n_cells_used": int(keep.sum()),
        "n_lineages": len(names),
        "lineages": names,
        "silhouette": None if np.isnan(sil) else round(sil, 3),
        "method": "knn_lineage_composition + kmeans",
        "niches": [{k: v for k, v in d.items() if k != "counts"} for d in meta],
        "files": files,
    }
    (out / "niche_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
