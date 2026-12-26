#!/usr/bin/env python3
"""空间邻域分析：细胞邻域富集、同型聚集、Moran's I 与邻域构成。

输入：
  --p1      p1 产物 h5ad（含 obsm['spatial']，单位 µm；obs 含 fov 与 leiden）
  --labels  adjudication.csv（leiden -> final 谱系）；缺省时用 obs['celltype']

方法：
  1. 按 FOV 建 KDTree，半径 r 内的细胞对视为空间邻居
     r 缺省时按「每个细胞到第 6 近邻距离的中位数 × 1.5」自适应
  2. 邻域富集：观测谱系对边数 vs 组内标签置换的期望；每次置换在各分组（样本::FOV）
     内独立打乱标签后汇总各分组边数，再与汇总观测边数比较（p 值由该汇总零分布得到）
  3. 同型聚集：同类邻居边数 / 期望，衡量该谱系是否成团
  4. Moran's I：在全局 6-NN 图上计算谱系指示变量的空间自相关
  5. 邻域构成：每个 Leiden 簇的邻居中各类谱系占比

输出：spatial_enrichment.csv / spatial_homophily.csv / spatial_moran.csv /
      neighborhood_by_cluster.csv / spatial_summary.json / 两张 PNG
"""
from __future__ import annotations

import os

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
from plotstyle import INK_2, MUTED, PALETTE, no_grid  # noqa: E402
from plotstyle import lineage_color, lineage_rank, warm_lineage_colors  # noqa: E402
_setup()


import anndata as ad
from scipy.spatial import cKDTree


def _load_labels(adata: "ad.AnnData", path: str) -> pd.Series:
    """Map each cell to its final lineage via the adjudication table."""
    if path and Path(path).is_file():
        df = pd.read_csv(path, dtype={"leiden": str})
        mapping = dict(zip(df["leiden"].astype(str), df["final"].astype(str)))
        labs = adata.obs["leiden"].astype(str).map(mapping)
    elif "celltype" in adata.obs:
        labs = adata.obs["celltype"].astype(str)
    else:
        labs = pd.Series(["Unresolved"] * adata.n_obs, index=adata.obs_names)
    return labs.fillna("Unresolved").astype(str)


def _pair_counts(a: np.ndarray, b: np.ndarray, k: int) -> np.ndarray:
    """Symmetric pair-count matrix for label arrays (undirected edges)."""
    code = a * k + b
    cnt = np.bincount(code, minlength=k * k).reshape(k, k)
    return cnt + cnt.T - np.diag(np.diag(cnt))


def _auto_radius(xy: np.ndarray, k: int = 6) -> float:
    """Median distance to the k-th neighbour, scaled for a stable neighbourhood."""
    n = xy.shape[0]
    sample = xy if n <= 8000 else xy[np.random.default_rng(0).choice(n, 8000, replace=False)]
    tree = cKDTree(sample)
    d, _ = tree.query(sample, k=min(k + 1, len(sample)))
    med = float(np.median(d[:, -1]))
    return float(np.clip(med * 1.5, 8.0, 120.0))


def _moran(xy: np.ndarray, values: np.ndarray, k: int = 6) -> float:
    """Moran's I on a k-NN graph (row-standardised weights)."""
    n = len(values)
    if n < 30 or np.std(values) < 1e-9:
        return float("nan")
    tree = cKDTree(xy)
    d, idx = tree.query(xy, k=min(k + 1, n))
    src = np.repeat(np.arange(n), idx.shape[1] - 1)
    dst = idx[:, 1:].ravel()
    z = values - values.mean()
    num = float((z[src] * z[dst]).sum())
    den = float((z ** 2).sum())
    w = float(len(src))
    return float((n / w) * (num / den)) if den > 0 else float("nan")


def _versions() -> dict[str, str]:
    """Versions of the packages used by this module."""
    from importlib import metadata
    out = {}
    for pkg in ("scanpy", "anndata", "numpy", "scipy", "pandas"):
        try:
            out[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            continue
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--p1", required=True, help="p1 h5ad，需含 obsm['spatial']")
    ap.add_argument("--labels", "--lineages", dest="labels", default="",
                    help="adjudication.csv（leiden -> final）")
    ap.add_argument("--out", default="runs/spatial")
    ap.add_argument("--radius-um", default="0",
                    help="单个数值、逗号列表，或 0 = 按最近邻距离自适应")
    ap.add_argument("--sample-key", default="",
                    help="多样本联合对象里的样本列（留空则自动找 sample/dataset_id/batch）。"
                         "给了就按「样本 + FOV」分组建边，样本之间不建边")
    ap.add_argument("--min-cells-per-fov", type=int, default=30)
    ap.add_argument("--n-perm", type=int, default=50)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.p1)
    if "spatial" not in adata.obsm:
        print("[error] h5ad 缺少 obsm['spatial']，请重跑 p1 生成坐标", file=sys.stderr)
        return 2

    xy = np.asarray(adata.obsm["spatial"], dtype=np.float64)
    ok = np.isfinite(xy).all(axis=1)
    if ok.sum() < 50:
        print("[error] 有效空间坐标不足 50 个", file=sys.stderr)
        return 2
    adata = adata[ok].copy()
    xy = xy[ok]

    labels = _load_labels(adata, args.labels).to_numpy()
    fov = adata.obs["fov"].astype(str).to_numpy() if "fov" in adata.obs else np.zeros(len(xy), str)

    # 多样本联合对象里 FOV 编号会重叠（两个样本都有 FOV001）。只按 fov 分组，
    # 两个不同切片会被当成同一片建边——坐标又各自从 0 起，等于把两张玻片叠
    # 在一起算邻居。所以分组键必须是「样本 + FOV」。
    sample_key = ""
    for cand in (str(args.sample_key or "").strip(),
                 "sample", "dataset_id", "dataset", "batch"):
        if cand and cand in adata.obs:
            sample_key = cand
            break
    if sample_key:
        samp = adata.obs[sample_key].astype(str).to_numpy()
        samples = sorted(set(samp))
        grp = np.array([f"{a}::{b}" for a, b in zip(samp, fov)], dtype=object)
    else:
        samp = np.array([""] * len(xy), dtype=object)
        samples = []
        grp = fov.astype(object)
    print(f"[info] 样本列 {sample_key or '（无）'}"
          + (f"，{len(samples)} 个样本：{', '.join(samples[:6])}" if samples else "")
          + f"；分组键 {len(set(grp))} 个", flush=True)
    leiden = adata.obs["leiden"].astype(str).to_numpy() if "leiden" in adata.obs else np.zeros(len(xy), str)

    # 按固定生物学顺序排（上皮→成纤维→内皮→免疫…），不随 set 的字母序变化：
    # 热图行列与图例顺序稳定，颜色也能按名字固定下来。
    names = sorted(set(labels), key=lambda v: (lineage_rank(str(v)), str(v)))
    k = len(names)
    code = {n: i for i, n in enumerate(names)}
    warm_lineage_colors(names)   # 类型多时保证补色分配稳定、不撞色
    lab_code = np.array([code[v] for v in labels])

    cand = [float(v) for v in str(args.radius_um).replace(";", ",").split(",") if v.strip()]
    if len(cand) > 1:
        # 配置里给的是候选半径列表，取中位数作为本次分析半径
        radius = float(np.median(cand))
        print(f"[info] 半径候选 {cand}，采用 {radius:g} µm", flush=True)
    else:
        radius = cand[0] if cand else 0.0
    radius = float(radius)
    if radius <= 0:
        radius = _auto_radius(xy)
    rng = np.random.default_rng(args.seed)

    n_perm = int(args.n_perm)
    if n_perm < 1:
        print("[error] --n-perm 必须 >= 1（置换检验至少需要一次标签打乱）", file=sys.stderr)
        return 2
    # 观测边数与「逐次置换的汇总边数」都在全部分组上累加：第 b 列是每个分组
    # 各自独立置换标签后，把各分组的边数加起来得到的全局零分布样本。
    # p 必须用这个全局零分布与汇总观测值比较——旧实现把各 FOV 的超越次数
    # 相加却只除以单个 FOV 的置换次数，多 FOV 时会得到 p > 1。
    obs_total = np.zeros((k, k), dtype=np.float64)
    exp_total = np.zeros((k, k), dtype=np.float64)
    var_total = np.zeros((k, k), dtype=np.float64)
    hom_obs = np.zeros(k)
    hom_exp = np.zeros(k)
    hom_var = np.zeros(k)
    # 全局零分布仅用于 P 值；期望与方差仍按原口径由各分组置换统计量累加，
    # 保证 observed/expected/log2_ratio/z 与修复前完全一致（只修 P 值）。
    perm_total = np.zeros((n_perm, k, k), dtype=np.float64)
    n_edges = 0
    used_fov = 0
    edges_by_sample: dict[str, int] = {}
    used_by_sample: dict[str, int] = {s_name: 0 for s_name in samples}

    for f in np.unique(grp):
        m = grp == f
        if int(m.sum()) < args.min_cells_per_fov:
            continue
        used_fov += 1
        _sm = str(samp[m][0]) if len(samples) else ""
        xy_f = xy[m]
        lab_f = lab_code[m]
        tree = cKDTree(xy_f)
        pairs = np.array(sorted(tree.query_pairs(radius)), dtype=np.int64)
        if pairs.size == 0:
            continue
        a = lab_f[pairs[:, 0]]
        b = lab_f[pairs[:, 1]]
        n_edges += len(pairs)
        if len(samples):
            edges_by_sample[_sm] = edges_by_sample.get(_sm, 0) + len(pairs)
            used_by_sample[_sm] = used_by_sample.get(_sm, 0) + 1

        obs = _pair_counts(a, b, k)
        obs_total += obs

        # 同一置换重复 b 覆盖所有分组：每个分组独立打乱标签后累加到第 b 列，
        # 得到多分组汇总统计量的全局置换零分布（用于 P 值）。
        perms = np.empty((n_perm, k, k), dtype=np.float64)
        for i in range(n_perm):
            shuffled = lab_f[rng.permutation(len(lab_f))]
            perms[i] = _pair_counts(shuffled[pairs[:, 0]], shuffled[pairs[:, 1]], k)
        perm_total += perms
        mean = perms.mean(axis=0)
        sd = perms.std(axis=0)
        exp_total += mean
        var_total += sd ** 2
        hom_obs += np.diag(obs)
        hom_exp += np.diag(mean)
        hom_var += np.diag(sd ** 2)

    if n_edges == 0:
        print("[error] 指定半径内没有细胞对，请增大 --radius-um", file=sys.stderr)
        return 2

    n_perm_ge = (perm_total >= obs_total[None, :, :]).sum(axis=0)

    rows = []
    for i in range(k):
        for j in range(i, k):
            o = float(obs_total[i, j])
            e = float(exp_total[i, j])
            sd = float(np.sqrt(max(var_total[i, j], 1e-9)))
            z = (o - e) / sd if sd > 0 else 0.0
            ratio = (o + 1.0) / (e + 1.0)
            # 全局零分布下超越次数最多等于置换次数，p 严格落在 (0, 1]
            p = float((n_perm_ge[i, j] + 1) / (n_perm + 1))
            rows.append({"lineage_a": names[i], "lineage_b": names[j],
                         "observed_edges": int(o), "expected_edges": round(e, 2),
                         "log2_ratio": round(float(np.log2(ratio)), 3),
                         "z": round(z, 3), "p_value": round(p, 3)})
    enrich = pd.DataFrame(rows).sort_values("z", ascending=False)
    enrich.to_csv(out / "spatial_enrichment.csv", index=False)

    hom_rows = []
    for i in range(k):
        o = float(hom_obs[i])
        e = float(hom_exp[i])
        sd = float(np.sqrt(max(hom_var[i], 1e-9)))
        hom_rows.append({
            "lineage": names[i], "observed_same_edges": int(o),
            "expected_same_edges": round(e, 2),
            "ratio": round((o + 1.0) / (e + 1.0), 3),
            "z": round((o - e) / sd if sd > 0 else 0.0, 3),
        })
    hom = pd.DataFrame(hom_rows).sort_values("z", ascending=False)
    hom.to_csv(out / "spatial_homophily.csv", index=False)

    moran_rows = []
    for i, name in enumerate(names):
        vals = (lab_code == i).astype(np.float64)
        moran_rows.append({"lineage": name, "n_cells": int(vals.sum()),
                           "moran_i": round(_moran(xy, vals), 4)})
    moran = pd.DataFrame(moran_rows).sort_values("moran_i", ascending=False)
    moran.to_csv(out / "spatial_moran.csv", index=False)

    # 每个 Leiden 簇的邻居谱系构成
    nb_rows = []
    for cl in sorted(set(leiden), key=lambda x: (len(x), x)):
        m = leiden == cl
        idx = np.where(m)[0]
        if len(idx) < 20:
            continue
        tree = cKDTree(xy[m])
        d, nn = tree.query(xy[m], k=min(11, len(idx)))
        neigh = lab_code[np.asarray(idx)[nn[:, 1:].ravel()]]
        counts = np.bincount(neigh, minlength=k) / max(len(neigh), 1)
        row = {"leiden": cl, "n_cells": int(len(idx)),
               "cluster_label": labels[idx][0] if len(idx) else "Unresolved"}
        for i, name in enumerate(names):
            row[f"frac_{name}"] = round(float(counts[i]), 3)
        nb_rows.append(row)
    pd.DataFrame(nb_rows).to_csv(out / "neighborhood_by_cluster.csv", index=False)

    # 图 1：谱系对富集热图
    mat = np.zeros((k, k))
    for r in rows:
        i, j = code[r["lineage_a"]], code[r["lineage_b"]]
        mat[i, j] = mat[j, i] = r["log2_ratio"]
    fig, ax = plt.subplots(figsize=(max(4.6, 0.55 * k + 2), max(4.0, 0.5 * k + 1.6)), dpi=150)
    vmax = float(np.nanmax(np.abs(mat))) or 1.0
    im = ax.imshow(mat, cmap="cosmx_div", vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(k))
    ax.set_yticks(range(k))
    ax.set_xticklabels(names, rotation=40, ha="right", fontsize=8)
    ax.set_yticklabels(names, fontsize=8)
    ax.grid(False)
    # 直接写数值：4x4 的格子对着色条估读很容易读错方向
    for i in range(k):
        for j in range(k):
            v = mat[i, j]
            ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7.5,
                    color="white" if abs(v) > 0.62 * vmax else INK_2)
    ax.set_title(f"Spatial neighbourhood enrichment (log2 obs/exp)\n"
                 f"radius {radius:.0f} µm \u00b7 {len(rows)} lineage pairs", fontsize=9.5)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.outline.set_visible(False)
    cb.set_label("log2 observed / expected", fontsize=8.5)
    cb.ax.tick_params(labelsize=8, length=2.5)
    fig.tight_layout()
    _save(fig, out, "spatial_enrichment")
    plt.close(fig)

    # 图 2：空间分布。原来固定挑 4 个 FOV 各画一张 3.4 英寸小图，点只有 3px，
    # 既看不出组织结构、也看不出谱系在切片上的分区。若坐标是全局坐标
    # （CosMx 的 obsm["spatial"] 通常就是），直接拼成一张全片图。
    fov_arr = np.asarray(grp).astype(str)
    span_x = float(np.ptp(xy[:, 0])) or 1.0
    inner = pd.Series(xy[:, 0]).groupby(fov_arr).agg(
        lambda v: float(np.ptp(v.to_numpy())))
    is_global = float(np.median(inner.to_numpy())) < 0.35 * span_x

    if len(samples) > 1:
        # 多样本分面：两片切片的全局坐标各自从原点起，叠在一张图上等于
        # 把两张玻片重合——看起来像同一块组织，实际是两个样本。
        n_show = min(len(samples), 4)
        fig, axes = plt.subplots(1, n_show, figsize=(4.6 * n_show, 4.9))
        axes = np.atleast_1d(axes)
        # 两个 panel 必须用**相同的边长（µm）**：各自按数据自动缩放的话，
        # 一片 5 mm 的切片会被挤成窄条、另一片看着铺满画布，读者会误判
        # 两个样本的组织尺度（也看不出取样块大小差异）。
        _spans = [max(np.ptp(xy[samp == s_name][:, i])
                      for i in range(2)) for s_name in samples[:n_show]]
        span = max(_spans) * 1.04 if _spans else 1.0
        for ax, s_name in zip(axes, samples[:n_show]):
            m = samp == s_name
            x0 = float(xy[m, 0].min())
            y0 = float(xy[m, 1].min())
            for i, name in enumerate(names):
                mm = m & (lab_code == i)
                if not mm.any():
                    continue
                ax.scatter(xy[mm, 0], xy[mm, 1], s=1.8, linewidths=0,
                           color=lineage_color(name), rasterized=True,
                           label=name)
            no_grid(ax)
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_xlim(x0, x0 + span)
            ax.set_ylim(y0 + span, y0)          # 图像坐标 y 向下
            # 画布是统一尺度（可比），标题里的 span 是**这个样本自己**组织的
            # 跨度：小样本在统一画布上显得小是正常的，读者据标题能判断真实大小。
            _own = max(np.ptp(xy[m][:, i]) for i in range(2))
            ax.set_title(f"{s_name} \u00b7 {int(m.sum()):,} cells "
                         f"\u00b7 span {_own:,.0f} µm", fontsize=10)
        # 图例合并所有 panel：第一片常常只有少数类型，只取 axes[0] 会漏掉
        # 另一个样本里才出现的谱系。
        _h, _l = {}, []
        for ax in axes:
            for hh, ll in zip(*ax.get_legend_handles_labels()):
                if ll not in _h:
                    _h[ll] = hh
                    _l.append(ll)
        handles = list(_h.values())
        labs = _l
        if handles:
            fig.legend(handles, labs, loc="lower center", ncol=min(6, len(labs)),
                       fontsize=8, frameon=False)
        fig.suptitle("Spatial distribution by lineage (one panel per sample)",
                     fontsize=11)
        fig.tight_layout(rect=(0, 0.10, 1, 0.94))
        _save(fig, out, "spatial_map")
        plt.close(fig)
    elif is_global:
        x0, x1 = float(xy[:, 0].min()), float(xy[:, 0].max())
        y0, y1 = float(xy[:, 1].min()), float(xy[:, 1].max())
        w_, h_ = max(x1 - x0, 1.0), max(y1 - y0, 1.0)
        fw = min(8.6, max(4.6, 6.8 * w_ / h_))
        fig, ax = plt.subplots(figsize=(fw, 6.8))
        for i, name in enumerate(names):
            mm = lab_code == i
            if not mm.any():
                continue
            ax.scatter(xy[mm, 0], xy[mm, 1], s=1.8, linewidths=0,
                       color=lineage_color(name), rasterized=True,
                       label=f"{name} ({int(mm.sum()):,})")
        no_grid(ax)
        ax.invert_yaxis()
        ax.set_aspect("equal")
        ax.set_xlim(x0 - .02 * w_, x1 + .02 * w_)
        ax.set_ylim(y1 + .02 * h_, y0 - .02 * h_)
        ax.set_xlabel("global x (px)")
        ax.set_ylabel("global y (px)")
        ax.set_title(f"Spatial distribution of lineages \u00b7 {len(names)} types "
                     f"\u00b7 {len(xy):,} cells")
        # 同一张玻片上常有两个取材块，中间隔着几毫米空白；不说明的话，
        # 读图的人会以为那块切片没测到。用最大 y 间隔判定，并在空档处标注。
        ys = np.sort(xy[:, 1].astype(float))
        if len(ys) > 2:
            gaps = np.diff(ys)
            # 别用 k：上面 k 是谱系个数，summary 里的 n_lineages 要读它，
            # 这里复用会把「谱系数」写成空档的下标。
            gi = int(np.argmax(gaps))
            if float(gaps[gi]) > 0.12 * h_:
                gx = x0 + 0.5 * w_
                ax.annotate("", xy=(gx, ys[gi]), xytext=(gx, ys[gi + 1]),
                            arrowprops=dict(arrowstyle="<->", color=MUTED, lw=1.0,
                                            shrinkA=0, shrinkB=0))
                ax.text(gx + 0.03 * w_, (ys[gi] + ys[gi + 1]) / 2,
                        f"no tissue \u00b7 gap {gaps[gi] / 1000:.1f} k px",
                        rotation=90, va="center", ha="left", fontsize=8,
                        color=MUTED)
        # 图例放在画布右侧外面：贴在数据上会盖掉一整个 FOV
        ax.legend(frameon=False, fontsize=8, markerscale=4,
                  loc="upper left", bbox_to_anchor=(1.01, 1.0),
                  labelcolor=INK_2, handletextpad=0.4)
        _save(fig, out, "spatial_map")
        plt.close(fig)
    else:
        # 只有局部坐标（每 FOV 各自从 0 起）时才退回分面，最多 6 张
        fov_sizes = pd.Series(fov_arr).value_counts()
        show = list(fov_sizes.index[:6])
        fig, axes = plt.subplots(1, len(show), figsize=(3.1 * len(show), 3.3))
        axes = np.atleast_1d(axes)
        for ax, f in zip(axes, show):
            m = fov_arr == f
            for i, name in enumerate(names):
                mm = m & (lab_code == i)
                if mm.sum() == 0:
                    continue
                ax.scatter(xy[mm, 0], xy[mm, 1], s=5, linewidths=0,
                           color=lineage_color(name), label=name)
            ax.set_title(f"FOV {f}", fontsize=9)
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
            no_grid(ax)
        handles, labs = axes[0].get_legend_handles_labels()
        if handles:
            fig.legend(handles, labs, loc="lower center",
                       ncol=min(6, len(labs)), fontsize=8, frameon=False)
        fig.suptitle("Spatial distribution by lineage (per FOV)", fontsize=11)
        fig.tight_layout(rect=(0, 0.09, 1, 0.94))
        _save(fig, out, "spatial_map")
        plt.close(fig)

    _notes = []
    if len(samples) > 1:
        _notes.append("按 (样本, FOV) 分组建边，样本之间不建边")
    if k < 2:
        # 只有一类谱系时，谱系对富集没有「另一类」可比：同型聚集与 Moran 仍成立，
        # 但这张热图会被读成「所有关系都是随机的」，必须说清是样本构成的问题。
        _notes.append(f"本次只有 {k} 类谱系参与统计，异型邻域关系无从比较；"
                      "这通常是裁决结果里未定类占多数造成的，不是邻域计算的问题")
    pos = enrich[enrich["log2_ratio"] > 0].head(5)
    neg = enrich[enrich["log2_ratio"] < 0].sort_values("log2_ratio").head(5)
    summary = {
        "enabled": True,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "n_cells": int(len(xy)),
        "n_fov_used": int(used_fov),
        "stats_version": 2,
        "n_perm": n_perm,
        "p_value_method": "within_group_permutation_summed_across_groups",
        "p_value_floor": round(1.0 / (n_perm + 1), 6),
        "p_value_note": "每个置换重复在各分组(样本::FOV)内独立打乱标签并汇总边数，"
                        "与汇总观测边数比较；p = (1 + #{S_b >= S_obs}) / (n_perm + 1)",
        # 多样本时 FOV 是按 (样本, FOV) 计的，分组数才是真实建图单元数
        "n_groups": int(len(set(grp))),
        "n_samples": int(len(samples)),
        "samples": samples,
        "sample_key": sample_key,
        "edges_by_sample": edges_by_sample,
        "groups_by_sample": used_by_sample,
        "status": "insufficient" if k < 2 else "ok",
        "note": "；".join(_notes),
        "radius_um": round(radius, 2),
        "min_cells_per_fov": int(args.min_cells_per_fov),
        "n_edges": int(n_edges),
        "n_lineages": int(k),
        "lineages": names,
        "mean_neighbors": round(n_edges * 2 / max(len(xy), 1), 2),
        "top_enriched": pos[["lineage_a", "lineage_b", "log2_ratio", "z"]].to_dict("records"),
        "top_depleted": neg[["lineage_a", "lineage_b", "log2_ratio", "z"]].to_dict("records"),
        "homophily_top": hom.head(5)[["lineage", "ratio", "z"]].to_dict("records"),
        "moran_top": moran.head(5)[["lineage", "moran_i"]].to_dict("records"),
        "versions": _versions(),
    }
    (out / "spatial_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    print("\n===== 空间邻域 =====")
    print(f"  细胞 {len(xy):,} | FOV {used_fov} | 半径 {radius:.1f} µm | 边 {n_edges:,}")
    print(f"  谱系 {k}: {', '.join(names[:8])}{' ...' if k > 8 else ''}")
    if not pos.empty:
        print("  富集:", " / ".join(f"{r.lineage_a}-{r.lineage_b} {r.log2_ratio:+.2f}"
                                   for r in pos.itertuples()))
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
