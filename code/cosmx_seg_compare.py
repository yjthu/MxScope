#!/usr/bin/env python3
"""CosMx 分割敏感性：厂商分割 vs Cellpose 重新分割（单 FOV）。

输入目录需包含：
  *RawMorphology*.TIF   多通道形态学图 (C, H, W)
  *CellLabels*.tif      厂商细胞标签 (H, W)
  *CompartmentLabels*.tif  厂商亚细胞分区 (0 胞外 / 1 核 / 2 膜 / 3 质)

输出：
  seg_compare.json   计数、面积、一致性指标
  seg_overlay.png    局部叠加图（厂商边界 vs Cellpose 边界）
"""
from __future__ import annotations

import argparse
import glob
import json
import time
from pathlib import Path

import numpy as np
import tifffile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
_setup()

from skimage.measure import regionprops


def one(root: Path, pat: str) -> Path | None:
    hits = [h for h in sorted(glob.glob(str(root / pat))) if "__MACOSX" not in h]
    return Path(hits[0]) if hits else None


def pick_dapi(raw: np.ndarray, comp: np.ndarray) -> tuple[int, list[dict]]:
    """用核区/非核区的对比度自动挑选 DAPI 通道。"""
    nuc = comp == 1
    out = []
    for i in range(raw.shape[0]):
        ch = raw[i].astype(np.float32)
        inside = float(ch[nuc].mean()) if nuc.any() else 0.0
        outside = float(ch[~nuc].mean())
        ratio = inside / (outside + 1e-6)
        out.append({"channel": i, "mean_in_nuclei": inside, "mean_outside": outside,
                    "ratio": ratio})
    best = max(out, key=lambda d: d["ratio"])
    return best["channel"], out


def find_raw(root: Path) -> Path | None:
    """形态学图命名不含 'Morphology'（如 ..._F001_Z004.TIF），按体积取最大的 TIFF。"""
    cands = [p for p in root.iterdir()
             if p.suffix.lower() in (".tif", ".tiff")
             and "celllabels" not in p.name.lower()
             and "compartment" not in p.name.lower()]
    return max(cands, key=lambda p: p.stat().st_size) if cands else None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", default="runs/seg_compare")
    ap.add_argument("--diameter", type=float, default=0)
    ap.add_argument("--max-side", type=int, default=0, help=">0 时按最长边缩放，降低耗时")
    args = ap.parse_args()

    root = Path(args.dir).resolve()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    raw_p = find_raw(root)
    lab_p = one(root, "*CellLabels*.tif")
    comp_p = one(root, "*CompartmentLabels*.tif")
    if not raw_p or not lab_p:
        print(f"[error] 缺少形态学图或 CellLabels（{root}）")
        return 2

    raw = tifffile.imread(raw_p)
    lab = tifffile.imread(lab_p)
    comp = tifffile.imread(comp_p) if comp_p else None
    print(f"[info] raw {raw.shape} {raw.dtype} | labels {lab.shape} max={int(lab.max()):,}")

    ch, ch_stats = (0, [])
    if comp is not None:
        ch, ch_stats = pick_dapi(raw, comp)
    print(f"[info] 选用通道 {ch}（核区/非核区对比度 {ch_stats[ch]['ratio']:.2f}）" if ch_stats else "[info] 无分区标签，使用通道 0")

    img = raw[ch].astype(np.float32)
    scale = 1.0
    if args.max_side and max(img.shape) > args.max_side:
        scale = args.max_side / max(img.shape)
        import skimage.transform as st
        img_in = st.resize(img, (int(img.shape[0] * scale), int(img.shape[1] * scale)),
                           preserve_range=True, anti_aliasing=True).astype(np.float32)
    else:
        img_in = img
    print(f"[info] 输入尺寸 {img_in.shape}（缩放 {scale:.3f}）")

    from cellpose import models
    t0 = time.time()
    try:
        model = models.CellposeModel(gpu=True)
        used = "cpsam(default)"
    except Exception as exc:  # 兼容旧接口
        print(f"[warn] 默认模型不可用（{exc}），回退 nuclei")
        model = models.CellposeModel(gpu=True, model_type="nuclei")
        used = "nuclei"
    res = model.eval(img_in, diameter=args.diameter if args.diameter > 0 else None, channels=[0, 0])
    masks = res[0] if isinstance(res, tuple) else res
    dt = time.time() - t0
    cp_n = int(masks.max())
    print(f"[info] cellpose({used}) 检出 {cp_n:,} 个核，用时 {dt:.1f}s")

    # 若缩放，把 cellpose mask 还原到原图尺度（最近邻）
    if scale != 1.0:
        import skimage.transform as st
        masks_full = st.resize(masks, lab.shape, order=0, preserve_range=True).astype(np.int32)
    else:
        masks_full = masks.astype(np.int32)

    vendor_cells = int(lab.max())
    res = {
        "dir": str(root),
        "raw_shape": list(raw.shape),
        "dapi_channel": ch,
        "channel_stats": ch_stats,
        "vendor_cells": vendor_cells,
        "cellpose_nuclei": cp_n,
        "ratio_cellpose_over_vendor": cp_n / max(vendor_cells, 1),
        "cellpose_model": used,
        "cellpose_seconds": round(dt, 1),
        "scale": scale,
    }

    if comp is not None:
        nuc = comp == 1
        vendor_nuc_labels = np.unique(lab[nuc])
        vendor_nuc_labels = vendor_nuc_labels[vendor_nuc_labels > 0]
        res["vendor_nuclei"] = int(len(vendor_nuc_labels))
        res["ratio_cellpose_over_vendor_nuclei"] = cp_n / max(len(vendor_nuc_labels), 1)

        # 面积
        areas_all = np.bincount(lab.ravel())
        if len(areas_all) > len(vendor_nuc_labels):
            vendor_area = areas_all[vendor_nuc_labels]
            res["vendor_nucleus_area_median_px"] = float(np.median(vendor_area))
        cp_areas = np.bincount(masks_full.ravel())[1:]
        cp_areas = cp_areas[cp_areas > 0]
        res["cellpose_nucleus_area_median_px"] = float(np.median(cp_areas))

        # 质心一致性：cellpose 核的质心落在厂商核内的比例；覆盖的厂商核比例
        props = regionprops(masks_full)
        cent = np.array([p.centroid for p in props]).astype(int)
        cent = cent[(cent[:, 0] < nuc.shape[0]) & (cent[:, 1] < nuc.shape[1])]
        on_nuc = nuc[cent[:, 0], cent[:, 1]]
        v_at = lab[cent[:, 0], cent[:, 1]]
        res["cellpose_centroid_on_vendor_nucleus"] = float(on_nuc.mean())
        res["vendor_nuclei_covered_frac"] = float(len(set(v_at[v_at > 0])) / max(len(vendor_nuc_labels), 1))

    # 叠加图（局部裁剪）
    h, w = lab.shape
    y0, x0 = h // 2 - 600, w // 2 - 600
    sl = (slice(y0, y0 + 1200), slice(x0, x0 + 1200))
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.2), dpi=140)
    axes[0].imshow(img[sl], cmap="gray")
    axes[0].set_title(f"DAPI channel {ch}")
    axes[1].imshow(img[sl], cmap="gray")
    axes[1].contour(lab[sl] > 0, levels=[0.5], colors="cyan", linewidths=0.4)
    axes[1].set_title(f"Vendor: {vendor_cells:,} cells")
    axes[2].imshow(img[sl], cmap="gray")
    axes[2].contour(masks_full[sl] > 0, levels=[0.5], colors="orange", linewidths=0.4)
    axes[2].set_title(f"Cellpose: {cp_n:,} nuclei")
    for a in axes:
        a.axis("off")
    fig.tight_layout()
    _save(fig, out, "seg_overlay")
    plt.close(fig)

    with open(out / "seg_compare.json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=2)

    print("===== 分割对比 =====")
    print(f"厂商细胞数        : {vendor_cells:,}")
    if "vendor_nuclei" in res:
        print(f"厂商核数          : {res['vendor_nuclei']:,}")
    print(f"Cellpose 核数     : {cp_n:,}")
    print(f"相对厂商细胞      : {res['ratio_cellpose_over_vendor']:.3f}")
    if "cellpose_centroid_on_vendor_nucleus" in res:
        print(f"质心落在厂商核内  : {res['cellpose_centroid_on_vendor_nucleus']*100:.1f}%")
        print(f"覆盖的厂商核比例  : {res['vendor_nuclei_covered_frac']*100:.1f}%")
    if "vendor_nucleus_area_median_px" in res:
        print(f"核面积中位数      : 厂商 {res['vendor_nucleus_area_median_px']:.0f} px / cellpose {res['cellpose_nucleus_area_median_px']:.0f} px")
    print(f"输出 {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
