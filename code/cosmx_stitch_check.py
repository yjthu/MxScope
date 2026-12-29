#!/usr/bin/env python3
"""CosMx FOV 拼接与坐标一致性校验。

关键事实（本脚本要验证的假设）：
  CosMx 的 metadata 中，局部坐标到全局坐标不是简单平移，Y 轴是镜像的：
      x_global = x_local + fov_x
      y_global = fov_y - y_local
  直接按平移拼接会得到上下翻转的组织。

校验内容：
  1) 每个 FOV 拟合 gx = ax*lx + bx, gy = ay*ly + by，检查 ax≈+1, ay≈-1, 残差≈0
  2) 截距是否等于 fov_positions 给出的 FOV 参考角
  3) polygons 质心与 metadata 全局质心是否一致
  4) FOV 包围盒与相邻间距（判断重叠/空隙）
"""
from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
_setup()



def find_one(root: Path, suffix: str) -> Path | None:
    for s in (suffix, suffix + ".gz"):
        hits = [h for h in sorted(glob.glob(str(root / f"*{s}"))) if not h.endswith(".md5")]
        if hits:
            return Path(hits[0])
    return None


def pick(cols, *cands):
    low = {c.lower(): c for c in cols}
    for c in cands:
        if c.lower() in low:
            return low[c.lower()]
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", default="runs/stitch_check")
    ap.add_argument("--max-points", type=int, default=120_000)
    ap.add_argument("--min-cells-per-fov", type=int, default=5)
    args = ap.parse_args()

    root = Path(args.dir).resolve()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    meta_p = find_one(root, "metadata_file.csv")
    fov_p = find_one(root, "fov_positions_file.csv")
    poly_p = find_one(root, "polygons.csv") or find_one(root, "-polygons.csv")
    if not meta_p or not fov_p:
        print(f"[error] 缺少 metadata 或 fov_positions（在 {root}）")
        return 2

    meta = pd.read_csv(meta_p, low_memory=False)
    fovpos = pd.read_csv(fov_p)
    report: dict = {"dir": str(root), "n_fov_meta": int(meta["fov"].nunique())}

    fx, fy = pick(meta.columns, "CenterX_local_px"), pick(meta.columns, "CenterY_local_px")
    gx, gy = pick(meta.columns, "CenterX_global_px"), pick(meta.columns, "CenterY_global_px")
    cid = pick(meta.columns, "cell_ID", "cell_id")

    fcol = pick(fovpos.columns, "FOV", "fov")
    fpx, fpy = pick(fovpos.columns, "x_global_px"), pick(fovpos.columns, "y_global_px")

    # 1. 仿射关系
    if all([fx, fy, gx, gy, cid]):
        m = meta[["fov", cid, fx, fy, gx, gy]].dropna()
        rows = []
        for f, g in m.groupby("fov", sort=False):
            if len(g) < 2:
                continue
            lx, ly = g[fx].to_numpy(float), g[fy].to_numpy(float)
            gxv, gyv = g[gx].to_numpy(float), g[gy].to_numpy(float)
            ax, bx = np.polyfit(lx, gxv, 1)
            ay, by = np.polyfit(ly, gyv, 1)
            rows.append((f, ax, bx, ay, by,
                         float(np.abs(gyv - (ay * ly + by)).max()),
                         float(np.abs(gxv - (ax * lx + bx)).max()), len(g)))
        fit = pd.DataFrame(rows, columns=["fov", "ax", "bx", "ay", "by",
                                          "res_y_max", "res_x_max", "n"])
        fv = fovpos.rename(columns={fcol: "fov", fpx: "fv_x", fpy: "fv_y"})[["fov", "fv_x", "fv_y"]]
        cmp = fit.merge(fv, on="fov", how="left")
        cmp["dx"] = cmp["bx"] - cmp["fv_x"]
        cmp["dy"] = cmp["by"] - cmp["fv_y"]
        v = cmp[cmp["n"] >= args.min_cells_per_fov]
        report["transform_check"] = {
            "slope_x_median": float(v["ax"].median()),
            "slope_y_median": float(v["ay"].median()),
            "slope_max_dev_from_unit": float(np.max(np.abs(np.r_[v["ax"] - 1, v["ay"] + 1]))),
            "y_is_mirrored": bool(abs(v["ay"].median() + 1) < 1e-3),
            "max_residual_px": float(np.nanmax(np.r_[v["res_x_max"], v["res_y_max"]])),
            "intercept_vs_fovpos_median_px": float(np.nanmedian(np.r_[v["dx"].abs(), v["dy"].abs()])),
            "intercept_vs_fovpos_max_px": float(np.nanmax(np.r_[v["dx"].abs(), v["dy"].abs()])),
            "n_fov_compared": int(len(v)),
            "n_fov_skipped": int(len(cmp) - len(v)),
        }
        cmp.to_csv(out / "fov_transform.csv", index=False)

    # 2. polygon 质心
    if poly_p:
        pcols = pd.read_csv(poly_p, nrows=0).columns
        pf, pcell = pick(pcols, "fov"), pick(pcols, "cellID", "cell_ID", "cell")
        pgx, pgy = pick(pcols, "x_global_px"), pick(pcols, "y_global_px")
        if all([pf, pcell, pgx, pgy]) and all([gx, gy]):
            sample = sorted(meta["fov"].unique())[:40]
            chunks = []
            for ch in pd.read_csv(poly_p, usecols=[pf, pcell, pgx, pgy],
                                  chunksize=2_000_000, dtype={pf: "int32", pcell: "int32"}):
                ch = ch[ch[pf].isin(sample)]
                if len(ch):
                    chunks.append(ch.groupby([pf, pcell], as_index=False)[[pgx, pgy]].mean())
            if chunks:
                cen = pd.concat(chunks).groupby([pf, pcell], as_index=False)[[pgx, pgy]].mean()
                cen = cen.rename(columns={pf: "fov", pcell: cid, pgx: "px", pgy: "py"})
                mm = meta[["fov", cid, gx, gy]].merge(cen, on=["fov", cid], how="inner")
                if len(mm):
                    d = np.hypot(mm["px"] - mm[gx], mm["py"] - mm[gy])
                    report["polygon_centroid_check"] = {
                        "n_cells": int(len(mm)),
                        "median_dist_px": float(d.median()),
                        "p99_dist_px": float(d.quantile(0.99)),
                        "frac_lt_1px": float((d < 1).mean()),
                        "frac_lt_10px": float((d < 10).mean()),
                    }

    # 3. 覆盖与间距
    if all([fx, fy, gx, gy]):
        m = meta[["fov", gx, gy]].dropna()
        bb = m.groupby("fov").agg(x0=(gx, "min"), x1=(gx, "max"),
                                  y0=(gy, "min"), y1=(gy, "max"), n=(gx, "size")).reset_index()
        w = float((bb["x1"] - bb["x0"]).median())
        h = float((bb["y1"] - bb["y0"]).median())
        cx = bb["x0"] + (bb["x1"] - bb["x0"]) / 2
        cy = bb["y0"] + (bb["y1"] - bb["y0"]) / 2
        pts = np.c_[cx.values, cy.values]
        d2 = ((pts[:, None, :] - pts[None, :, :]) ** 2).sum(-1)
        np.fill_diagonal(d2, np.inf)
        nn = np.sqrt(d2.min(1))
        report["coverage"] = {
            "median_cell_bbox_px": [w, h],
            "median_nearest_neighbor_fov_px": float(np.median(nn)),
            "gap_ratio_vs_fov_size": float(np.median(nn) / max(w, h)),
            "n_fov": int(len(bb)),
            "n_fov_with_lt5_cells": int((bb["n"] < 5).sum()),
        }
        bb.to_csv(out / "fov_bbox.csv", index=False)

    # 4. 整片散点（用全局坐标，直接反映真实摆放）
    if all([gx, gy]):
        m = meta[["fov", gx, gy]].dropna()
        if len(m) > args.max_points:
            m = m.sample(args.max_points, random_state=0)
        fig, ax = plt.subplots(figsize=(9, 8), dpi=150)
        ax.scatter(m[gx], m[gy], s=0.4, c=m["fov"], cmap="tab20", linewidths=0, alpha=0.6)
        ax.set_aspect("equal")
        ax.set_xlabel("x_global_px")
        ax.set_ylabel("y_global_px")
        ax.set_title(f"Section overview: {m['fov'].nunique()} FOVs, {len(m):,} cells (sampled)")
        fig.tight_layout()
        _save(fig, out, "stitch_overview")
        plt.close(fig)
        report["figure"] = str(out / "stitch_overview.png")

    report["interpretation"] = (
        "x_global = x_local + fov_x；y_global = fov_y - y_local（Y 轴镜像）。"
        "若下游按纯平移拼接，组织会上下翻转。"
    )
    with open(out / "stitch_check.json", "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)

    print("===== 拼接校验 =====")
    tc = report.get("transform_check")
    if tc:
        print(f"拟合斜率 x / y       : {tc['slope_x_median']:.5f} / {tc['slope_y_median']:.5f}  (Y 镜像={tc['y_is_mirrored']})")
        print(f"斜率偏离 ±1 最大值   : {tc['slope_max_dev_from_unit']:.2e}")
        print(f"拟合残差最大值       : {tc['max_residual_px']:.3f} px")
        print(f"截距 vs fov_positions: 中位 {tc['intercept_vs_fovpos_median_px']:.2f} px, 最大 {tc['intercept_vs_fovpos_max_px']:.2f} px")
        print(f"参与 FOV             : {tc['n_fov_compared']}（跳过 {tc['n_fov_skipped']} 个细胞过少）")
    pc = report.get("polygon_centroid_check")
    if pc:
        print(f"多边形质心偏差       : 中位 {pc['median_dist_px']:.2f} px, P99 {pc['p99_dist_px']:.2f} px, <10px 占 {pc['frac_lt_10px']*100:.1f}%")
    cv = report.get("coverage")
    if cv:
        print(f"FOV 细胞包围盒(中位) : {cv['median_cell_bbox_px'][0]:.0f} x {cv['median_cell_bbox_px'][1]:.0f} px")
        print(f"最近 FOV 中心距      : {cv['median_nearest_neighbor_fov_px']:.0f} px  (间距/边长={cv['gap_ratio_vs_fov_size']:.3f})")
        print(f"细胞数<5 的 FOV      : {cv['n_fov_with_lt5_cells']} / {cv['n_fov']}")
    print(f"输出: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
