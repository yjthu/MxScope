#!/usr/bin/env python3
"""CosMx FOV 校验：拼接一致性、网格间距、视野质量。

本仓库的 CosMx 导出有两种口径：一种 fov_positions 给 ``x_global_px``，另一种
（本项目）给 ``Slide,FOV,X_mm,Y_mm``。原 ``cosmx_stitch_check.py`` 只认前者，
硬跑会 KeyError。这里按实际列名重做，检查四件事：

1. 局部坐标 → 全局坐标是否只是「平移 + Y 镜像」：每个 FOV 内
   ``gx - lx`` 与 ``gy + ly`` 应当恒定，离散度大说明该视野拼接错位。
2. FOV 中心网格间距：相邻视野中心距离应接近一个固定 pitch，
   偏大的位置提示缺视野或切片缝隙。
3. 视野质量：细胞数、面积、计数、负对照比例的离群视野。
4. 输出每视野明细 CSV、汇总 JSON 与两张图。

用法：
    python fov_check.py --dir <样本目录> --out <输出目录> [--max-points 60000]
"""
from __future__ import annotations

import argparse
import glob
import json
import os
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
from plotstyle import BAD, INK, INK_2, PALETTE, SEQ_NAME, WARN, no_grid  # noqa: E402
_setup()


# 图内文字统一英文，字体用 matplotlib 自带的 DejaVu Sans：
# 不依赖机器上装没装中文字体，Linux/Windows 出图一致。
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["axes.unicode_minus"] = False

# CosMx 常见像素尺寸 0.12028 µm/px；只用于把 bbox 换成 µm 的可读值
UM_PER_PX = 0.12028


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


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-points", type=int, default=60000)
    ap.add_argument("--z-flag", type=float, default=2.0, help="细胞数离群判定 z 阈值")
    args = ap.parse_args()

    root = Path(args.dir).resolve()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    meta_p = _find(root, "metadata_file.csv")
    if not meta_p:
        print(f"[error] 未找到 metadata_file.csv（{root}）")
        return 2

    cols_probe = pd.read_csv(meta_p, nrows=0).columns
    fcol = _pick(cols_probe, "fov")
    cid = _pick(cols_probe, "cell_ID", "cell_id")
    area = _pick(cols_probe, "Area")
    counts = _pick(cols_probe, "nCount_RNA")
    lx = _pick(cols_probe, "CenterX_local_px")
    ly = _pick(cols_probe, "CenterY_local_px")
    gx = _pick(cols_probe, "CenterX_global_px")
    gy = _pick(cols_probe, "CenterY_global_px")
    dapi = _pick(cols_probe, "Mean.DAPI")
    negp = _pick(cols_probe, "propNegativeCellAvg")
    flag = _pick(cols_probe, "qcFlagsFOV")

    usecols = [c for c in (fcol, cid, area, counts, lx, ly, gx, gy, dapi, negp, flag)
               if c]
    meta = pd.read_csv(meta_p, usecols=usecols, low_memory=False)
    meta = meta.rename(columns={fcol: "fov"})
    report: dict = {"dir": str(root), "n_cells": int(len(meta)),
                    "n_fov": int(meta["fov"].nunique())}

    # ---- 1) 拼接一致性：gx-lx 与 gy+ly 在每个 FOV 内应为常数 ----
    stitch_rows = []
    if all([lx, ly, gx, gy]):
        m = meta[["fov", lx, ly, gx, gy]].dropna()
        m["dx"] = m[gx] - m[lx]
        m["dy"] = m[gy] + m[ly]          # Y 轴镜像：global = fov_y - local
        g = m.groupby("fov")
        stitch_rows = pd.DataFrame({
            "fov": g.size().index,
            "n": g.size().values,
            "dx_med": g["dx"].median().values,
            "dy_med": g["dy"].median().values,
            "dx_std": g["dx"].std().values,
            "dy_std": g["dy"].std().values,
        })
        stitch_rows[["dx_std", "dy_std"]] = stitch_rows[["dx_std", "dy_std"]].fillna(0)
        worst = stitch_rows.sort_values("dx_std", ascending=False).head(1)
        report["stitch"] = {
            "model": "global = local + offset (Y mirrored)",
            "dx_std_median_px": round(float(stitch_rows["dx_std"].median()), 4),
            "dy_std_median_px": round(float(stitch_rows["dy_std"].median()), 4),
            "dx_std_max_px": round(float(stitch_rows["dx_std"].max()), 4),
            "worst_fov": int(worst["fov"].iloc[0]) if len(worst) else None,
            "flagged_fovs": int((stitch_rows["dx_std"] > 1).sum()),
            "consistent": bool(stitch_rows["dx_std"].median() < 0.5
                               and stitch_rows["dy_std"].median() < 0.5),
        }

    # ---- 2) 每视野质量 ----
    agg = {"n_cells": ("fov", "size")}
    if area:
        agg["area_med"] = (area, "median")
    if counts:
        agg["counts_med"] = (counts, "median")
    if dapi:
        agg["dapi_med"] = (dapi, "median")
    if negp:
        agg["neg_frac"] = (negp, "mean")
    q = meta.groupby("fov").agg(**agg).reset_index()
    if flag:
        qflags = (meta.groupby("fov")[flag].apply(
            lambda s: ";".join(sorted({str(x) for x in s.dropna() if str(x).strip()}))))
        q = q.merge(qflags.rename("qc_flags"), on="fov", how="left")
    if stitch_rows is not None and len(stitch_rows):
        q = q.merge(stitch_rows[["fov", "dx_std", "dy_std"]], on="fov", how="left")
    z = (q["n_cells"] - q["n_cells"].mean()) / (q["n_cells"].std() or 1)
    q["n_cells_z"] = z.round(2)
    q["flag_low_cells"] = z < -abs(args.z_flag)
    if "qc_flags" in q:
        q["flag_qc"] = q["qc_flags"].fillna("").str.len() > 0
    report["fov_quality"] = {
        "n_cells_median": int(q["n_cells"].median()),
        "n_cells_min": int(q["n_cells"].min()),
        "n_cells_max": int(q["n_cells"].max()),
        "n_low_cells_fov": int(q["flag_low_cells"].sum()),
        "n_empty_fov": int((q["n_cells"] == 0).sum()),
        "n_flagged_qc": int(q["flag_qc"].sum()) if "flag_qc" in q else 0,
    }
    q.sort_values("n_cells").to_csv(out / "fov_qc.csv", index=False)

    # ---- 3) 网格间距 ----
    fovpos_p = _find(root, "fov_positions_file.csv")
    if fovpos_p:
        fp = pd.read_csv(fovpos_p)
        pf = _pick(fp.columns, "FOV", "fov")
        px = _pick(fp.columns, "X_mm", "x_mm")
        py = _pick(fp.columns, "Y_mm", "y_mm")
        if pf and px and py:
            fp = fp[[pf, px, py]].rename(columns={pf: "fov", px: "x_mm", py: "y_mm"})
            fp = fp.merge(q[["fov", "n_cells"]], on="fov", how="left")
            # 相邻中心距：用最近邻距离近似 pitch，避免假设网格方向
            xy = fp[["x_mm", "y_mm"]].to_numpy(float)
            if len(xy) > 2:
                d = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1))
                np.fill_diagonal(d, np.inf)
                nn = d.min(1)
                fp["nn_mm"] = np.round(nn, 4)
                pitch = float(np.median(nn))
                # 视野连通块：中心距超过 2 个 pitch 视为断开，能直接看出
                # 「同一张切片被拆成几块」或「有多块组织」
                n = len(xy)
                parent = list(range(n))

                def find(i: int) -> int:
                    while parent[i] != i:
                        parent[i] = parent[parent[i]]
                        i = parent[i]
                    return i

                cut = pitch * 2
                for i in range(n):
                    for j in range(i + 1, n):
                        if d[i, j] <= cut:
                            a, b = find(i), find(j)
                            if a != b:
                                parent[a] = b
                groups: dict[int, list[int]] = {}
                for i in range(n):
                    groups.setdefault(find(i), []).append(i)
                sizes = sorted((len(v) for v in groups.values()), reverse=True)
                gaps = fp[nn > pitch * 1.35]
                # 块间最近距离：两块组织之间到底隔多远（用块质心近似）
                cents = np.array([xy[v].mean(0) for v in groups.values()])
                inter = None
                if len(cents) > 1:
                    dd = np.sqrt(((cents[:, None, :] - cents[None, :, :]) ** 2).sum(-1))
                    np.fill_diagonal(dd, np.inf)
                    inter = round(float(dd.min()), 3)
                report["grid"] = {
                    "pitch_mm_median": round(pitch, 4),
                    "pitch_um": round(pitch * 1000, 1),
                    "n_fov": int(len(fp)),
                    "n_gap_like": int(len(gaps)),
                    "gap_fovs": [int(x) for x in gaps["fov"].head(12)],
                    "n_blocks": len(sizes),
                    "block_sizes": sizes[:6],
                    "inter_block_gap_mm": inter,
                }
                pos_block: dict[int, int] = {}
                for k, members in groups.items():
                    for i in members:
                        pos_block[i] = k
                fp["block"] = [pos_block[i] for i in range(n)]
                fp.to_csv(out / "fov_positions_nn.csv", index=False)

    # ---- 4) 图 ----
    try:
        step = max(1, len(meta) // max(1, args.max_points))
        s = meta.iloc[::step]
        if gx and gy:
            x_lo, x_hi = float(meta[gx].min()), float(meta[gx].max())
            y_lo, y_hi = float(meta[gy].min()), float(meta[gy].max())
            w_px, h_px = max(x_hi - x_lo, 1.0), max(y_hi - y_lo, 1.0)
            # 长宽比跟着数据走：aspect=equal 时若固定方形画布，两侧会留大片空白
            fw = min(8.8, max(4.8, 7.4 * w_px / h_px))
            fig, ax = plt.subplots(figsize=(fw, 7.4))

            # 每个视野画一个细胞外接框：一眼能看出「若干视野拼成几块组织」，
            # 也能看出哪块组织边缘有缺视野。
            from matplotlib.patches import Rectangle
            boxes = meta.groupby("fov").agg(x0=(gx, "min"), x1=(gx, "max"),
                                            y0=(gy, "min"), y1=(gy, "max"))
            for _, b in boxes.iterrows():
                ax.add_patch(Rectangle(
                    (b["x0"], b["y0"]),
                    max(b["x1"] - b["x0"], 1.0), max(b["y1"] - b["y0"], 1.0),
                    facecolor="none", edgecolor=PALETTE[0],
                    linewidth=.45, alpha=.20, zorder=1))

            from matplotlib.colors import LogNorm
            c = s[counts] if counts else None
            # 转录本计数近对数分布（多数细胞 100~400、少数上千），线性色标会把
            # 绝大多数细胞压成同一档浅色；用对数归一化才看得出组织内部的浓淡。
            norm = None
            if c is not None and float(c.max()) > 0:
                norm = LogNorm(vmin=max(float(c.quantile(.02)), 1.0),
                               vmax=float(c.quantile(.995)))
            sc = ax.scatter(s[gx], s[gy], s=2.2, c=c, cmap=SEQ_NAME, norm=norm,
                            linewidths=0, alpha=.85, rasterized=True, zorder=2)
            no_grid(ax)
            ax.invert_yaxis()   # 图像坐标 y 向下
            ax.set_aspect("equal")
            ax.set_xlabel("global x (px)")
            ax.set_ylabel("global y (px)")
            nb = report.get("grid", {}).get("n_blocks") or 0
            ax.set_title(f"FOV layout · {report['n_fov']} FOVs · "
                         f"{len(s):,} cells"
                         + (f" · {nb} tissue blocks" if nb > 1 else ""))
            ax.set_xticks(ax.get_xticks()[::2])   # 默认横轴刻度挤在一起
            # 视野框贴合组织，别让上下留白吃掉版面
            ax.set_xlim(x_lo - .02 * w_px, x_hi + .02 * w_px)
            ax.set_ylim(y_hi + .02 * h_px, y_lo - .02 * h_px)   # y 轴已倒置
            if c is not None:
                cb = fig.colorbar(sc, ax=ax, shrink=.72, pad=.02)
                cb.set_label("nCount_RNA", fontsize=9)
                cb.outline.set_visible(False)
                cb.ax.tick_params(labelsize=8, length=2.5)
                if norm is not None:
                    from matplotlib import ticker as _tk
                    lo, hi = norm.vmin, norm.vmax
                    ticks = [t for t in (10, 30, 100, 300, 1000, 3000)
                             if lo <= t <= hi]
                    cb.ax.yaxis.set_major_locator(_tk.FixedLocator(ticks))
                    cb.ax.yaxis.set_major_formatter(_tk.ScalarFormatter())
                    cb.ax.yaxis.set_minor_locator(_tk.NullLocator())

            # 1 mm 比例尺（CosMx 像素 0.12028 µm，只用于标尺换算）
            mm_per_px = UM_PER_PX / 1000.0
            bar_mm = 1.0 if w_px * mm_per_px > 2.5 else 0.5
            bar_px = bar_mm / mm_per_px
            bx, by = x_lo + 0.035 * w_px, y_hi - 0.035 * h_px
            ax.plot([bx, bx + bar_px], [by, by], color=INK, lw=3.5,
                    solid_capstyle="butt", zorder=6)
            ax.annotate(f"{bar_mm * 1000:.0f} µm", (bx + bar_px / 2, by),
                        xytext=(0, 6), textcoords="offset points",
                        ha="center", fontsize=8, color=INK, zorder=6,
                        bbox=dict(facecolor="white", edgecolor="none",
                                  alpha=.85, pad=1.2))
            gap_mm = (report.get("grid") or {}).get("inter_block_gap_mm")
            if gap_mm:
                y_mid = (boxes["y1"].min() + boxes["y0"].max()) / 2
                ax.annotate(f"two tissue blocks · ~{gap_mm:.1f} mm apart",
                            xy=(x_lo + w_px / 2, y_mid), rotation=90,
                            ha="center", va="center", fontsize=8.5,
                            color="#9BA5AC", zorder=6)
            _save(fig, out, "fov_map")
            plt.close(fig)
        if len(q):
            fig, ax = plt.subplots(figsize=(8.2, 3.5))
            order = q.sort_values("n_cells").reset_index(drop=True)
            lows = (order["flag_low_cells"].to_numpy(bool)
                    if "flag_low_cells" in order else np.zeros(len(order), bool))
            ax.bar(range(len(order)), order["n_cells"], width=.82, linewidth=0,
                   color=[BAD if lo else PALETTE[0] for lo in lows])
            med = float(order["n_cells"].median())
            ax.axhline(med, color=WARN, ls=(0, (4, 3)), lw=1.2, zorder=3)
            ax.annotate(f"median {med:,.0f}",
                        xy=(0.995, med), xycoords=("axes fraction", "data"),
                        xytext=(0, 4), textcoords="offset points",
                        ha="right", va="bottom", fontsize=8.5, color=WARN,
                        bbox=dict(facecolor="white", edgecolor="none",
                                  alpha=.85, pad=1.2))
            ax.set_xticks([])
            ax.set_xlim(-.7, len(order) - .3)
            ax.set_ylim(0, float(order["n_cells"].max()) * 1.12)
            ax.set_xlabel("FOVs sorted by cell count")
            ax.set_ylabel("Cells per FOV")
            n_low = int(lows.sum())
            ax.set_title("Cells per FOV · "
                         f"{len(order)} FOVs"
                         + (f" · {n_low} low-cell FOVs" if n_low else ""))
            # 最低几个视野号写在左上角：柱顶直接标会在窄柱上叠成一团
            if n_low:
                ids = ", ".join(str(int(order.loc[i, "fov"]))
                                for i in range(min(5, len(order))))
                ax.annotate(f"lowest-cell FOVs: {ids}",
                            xy=(0.012, 0.96), xycoords="axes fraction",
                            ha="left", va="top", fontsize=8, color=BAD)
            _save(fig, out, "fov_counts")
            plt.close(fig)
    except Exception as exc:  # noqa: BLE001 - 图失败不影响数值结果
        print(f"[warn] 绘图跳过：{exc}", flush=True)

    report["files"] = sorted(p.name for p in out.glob("*"))
    with open(out / "fov_summary.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, ensure_ascii=False, indent=1)
    print(f"[ok] FOV {report['n_fov']} 个 · 细胞 {report['n_cells']} · 输出 {out}",
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
