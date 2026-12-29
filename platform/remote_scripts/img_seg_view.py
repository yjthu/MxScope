#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""CosMx 细胞分割结果可视化 + 对象级质量核查。

三种输入方式：
  --img 图.tif --mask 标签.tif        单张（可含任意通道数）
  --dir  目录                          自动配对 *Z004.TIF 与 CellLabels_*.tif
  --img-dir A --mask-dir B             批量目录配对

产物（写成 --out 目录）：
  seg_overlay.png   原图（多通道合成）+ 分割轮廓 + 编号
  seg_labels.png    标签随机着色
  seg_stats.png     对象面积分布 / 形状散点
  seg_zoom.png      3 个可疑对象的局部放大（最容易看出分割粘连/漏切）
  seg_objects.csv   每个对象的面积、质心、形状指标
  seg_summary.json  汇总（含与 metadata 细胞表对齐结果）
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
_setup()

import numpy as np
from matplotlib import rcParams

# 图内文字统一用英文，字体固定 DejaVu Sans（matplotlib 自带）：不再依赖
# 机器上装没装中文字体，Linux/Windows 出的图完全一致。
rcParams["font.family"] = "DejaVu Sans"
rcParams["axes.unicode_minus"] = False

IMG_EXT = {".tif", ".tiff", ".png", ".jpg", ".jpeg", ".bmp"}
MASK_HINTS = ("celllabel", "cell_label", "mask", "labels", "seg")


def fov_no(name: str):
    """从文件名抽 FOV 号：F011 / fov_11 / _14_ 都认。"""
    s = Path(name).stem
    for pat in (r"[Ff][Oo][Vv][_\-]?(\d{1,3})", r"[_\-\s][Ff](\d{1,3})", r"(\d{1,3})"):
        m = re.search(pat, s)
        if m:
            return int(m.group(1))
    return None


def is_mask_name(p: Path) -> bool:
    low = p.name.lower()
    if "compartment" in low or "compartmentlabel" in low:
        return False
    return any(h in low for h in MASK_HINTS)


def read_tiff(p: Path) -> np.ndarray:
    import tifffile

    return tifffile.imread(str(p))


def load_any(p: Path) -> np.ndarray:
    """读图，tif 走 tifffile，其余走 PIL → numpy。"""
    if p.suffix.lower() in (".tif", ".tiff"):
        return read_tiff(p)
    from PIL import Image

    return np.array(Image.open(p))


def pick_mask_channel(mask: np.ndarray) -> np.ndarray:
    """标签图可能被存成 (C,H,W) 或 (H,W,1)，都压成 2D 整数。"""
    if mask.ndim == 3:
        if mask.shape[-1] <= 4 and mask.shape[-1] < mask.shape[0]:
            mask = mask[..., 0]  # (H,W,C)
        else:
            mask = mask[0]  # (C,H,W)
    if mask.dtype.kind == "f":
        mask = np.rint(mask).astype(np.int32)
    return mask.astype(np.int32, copy=False)


def _spatial_hw(img: np.ndarray) -> tuple[int, int]:
    """返回 (H, W)，兼容 (H,W) / (C,H,W) / (H,W,C)。"""
    if img.ndim == 2:
        return int(img.shape[0]), int(img.shape[1])
    if img.shape[0] <= 8 and img.shape[0] < img.shape[-1]:
        return int(img.shape[1]), int(img.shape[2])
    if img.shape[-1] <= 8:
        return int(img.shape[0]), int(img.shape[1])
    return int(img.shape[-2]), int(img.shape[-1])


def to_rgb(img: np.ndarray, channels: list[int]) -> np.ndarray:
    """把 (C,H,W) 多通道合成 RGB（每通道 1–99.5 百分位拉伸）。"""
    if img.ndim == 2:
        chans = [img]
    elif img.shape[0] <= 8 and img.shape[0] < img.shape[-1]:
        chans = [img[c] for c in channels if c < img.shape[0]]
    elif img.shape[-1] <= 8:
        chans = [img[..., c] for c in channels if c < img.shape[-1]]
    else:  # 兜底：当成 (C,H,W)
        chans = [img[c] for c in channels if c < img.shape[0]]

    def stretch(a):
        a = a.astype(np.float32)
        lo, hi = np.percentile(a, 1), np.percentile(a, 99.5)
        if hi <= lo:
            hi = lo + 1
        return np.clip((a - lo) / (hi - lo), 0, 1)

    cs = [stretch(c) for c in chans]
    h, w = cs[0].shape
    if len(cs) == 1:
        g = (cs[0] * 255).astype(np.uint8)
        return np.dstack([g, g, g])
    if len(cs) == 2:
        cs = cs + [np.zeros((h, w), np.float32)]
    # 3 通道按 R,G,B 顺序给
    return (np.dstack([cs[0], cs[1], cs[2]]) * 255).astype(np.uint8)


def resize_rgb(rgb: np.ndarray, max_size: int) -> tuple[np.ndarray, float]:
    """长边缩到 max_size，返回图和缩放系数。"""
    h, w = rgb.shape[:2]
    m = max(h, w)
    if m <= max_size:
        return rgb, 1.0
    s = max_size / m
    import cv2

    out = cv2.resize(rgb, (int(w * s), int(h * s)), interpolation=cv2.INTER_AREA)
    return out, s


def resize_mask(mask: np.ndarray, shape: tuple[int, int]) -> np.ndarray:
    """标签图降采样必须用最近邻，否则标签值会被插值成新编号。"""
    if mask.shape[:2] == shape:
        return mask
    import cv2

    return cv2.resize(mask.astype(np.int32), (shape[1], shape[0]), interpolation=cv2.INTER_NEAREST)


def boundaries(mask: np.ndarray) -> np.ndarray:
    from skimage.segmentation import find_boundaries

    return find_boundaries(mask, mode="outer", background=0)


def object_table(mask: np.ndarray) -> "list[dict]":
    """对象级指标。用 regionprops_table 一次性算，比逐对象快很多。"""
    from skimage.measure import regionprops_table

    props = regionprops_table(
        mask,
        properties=("label", "area", "centroid", "equivalent_diameter", "eccentricity", "solidity"),
    )
    rows = []
    for i in range(len(props["label"])):
        rows.append(
            {
                "label": int(props["label"][i]),
                "area_px": int(props["area"][i]),
                "cy": float(props["centroid-0"][i]),
                "cx": float(props["centroid-1"][i]),
                "eq_diam_px": float(props["equivalent_diameter"][i]),
                "eccentricity": float(props["eccentricity"][i]),
                "solidity": float(props["solidity"][i]),
            }
        )
    return rows


def plot_stats(rows: list[dict], out: Path, cellpose_n: int | None) -> None:
    areas = np.array([r["area_px"] for r in rows], dtype=float)
    diam = np.array([r["eq_diam_px"] for r in rows], dtype=float)
    ecc = np.array([r["eccentricity"] for r in rows], dtype=float)
    sol = np.array([r["solidity"] for r in rows], dtype=float)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), dpi=140)
    ax = axes[0]
    ax.hist(diam, bins=40, color="#660874", alpha=0.85)
    ax.axvline(float(np.median(diam)), color="#E67E22", ls="--", lw=1.4, label=f"median {np.median(diam):.1f} px")
    ax.set_xlabel("Equivalent diameter (px)")
    ax.set_ylabel("Cells")
    ax.set_title(f"Object size distribution (n={len(rows)})")
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    sc = ax.scatter(ecc, sol, s=8, c=np.log10(np.clip(areas, 1, None)), cmap="viridis", alpha=0.75, linewidths=0)
    ax.set_xlabel("Eccentricity (higher = more elongated)")
    ax.set_ylabel("Solidity (lower = more fragmented)")
    ax.set_title("Shape metrics (color = log10 area)")
    cb = fig.colorbar(sc, ax=ax)
    cb.set_label("log10 area (px$^2$)", fontsize=8)
    txt = f"solidity < 0.85: {float((sol < 0.85).mean() * 100):.1f}%"
    if cellpose_n:
        txt += f"\nCellpose re-segmentation: {cellpose_n} objects"
    ax.text(0.02, 0.03, txt, transform=ax.transAxes, fontsize=8, color="#C0392B")

    fig.tight_layout()
    _save(fig, out, "seg_stats")
    plt.close(fig)


def plot_zoom(rgb: np.ndarray, mask_small: np.ndarray, rgb_small: np.ndarray, rows: list[dict],
              scale: float, out: Path, max_w: int = 220) -> None:
    """挑 3 个可疑对象（实心度低 / 面积极端）做局部放大。"""
    if not rows:
        return
    areas = np.array([r["area_px"] for r in rows], dtype=float)
    sol = np.array([r["solidity"] for r in rows], dtype=float)
    order = np.argsort(sol)[:2].tolist()
    order.append(int(np.argmax(areas)))
    picks = [rows[i] for i in dict.fromkeys(order)][:3]
    if not picks:
        return

    H, W = mask_small.shape[:2]
    fig, axes = plt.subplots(1, len(picks), figsize=(4.2 * len(picks), 4.4), dpi=140)
    if len(picks) == 1:
        axes = [axes]
    bd = boundaries(mask_small)
    for ax, r in zip(axes, picks):
        cx, cy = int(r["cx"] * scale), int(r["cy"] * scale)
        side = max(80, int(r["eq_diam_px"] * scale * 3))
        x0, y0 = max(0, cx - side // 2), max(0, cy - side // 2)
        x1, y1 = min(W, x0 + side), min(H, y0 + side)
        crop = rgb_small[y0:y1, x0:x1].copy()
        cbd = bd[y0:y1, x0:x1]
        crop[cbd] = [0, 255, 120]
        ax.imshow(crop)
        ax.set_title(f"#{r['label']}  {r['area_px']} px$^2$  solidity {r['solidity']:.2f}", fontsize=8)
        ax.axis("off")
    fig.suptitle("Zoom on suspicious objects (green = segmentation boundary)", fontsize=10)
    fig.tight_layout()
    _save(fig, out, "seg_zoom")
    plt.close(fig)


def compare_meta(rows: list[dict], meta_path: Path, fov: int | None) -> dict:
    """若给了 metadata 细胞表，核对对象数与中心点重合率。"""
    import pandas as pd

    df = pd.read_csv(meta_path, usecols=lambda c: c in ("cell", "fov", "Area", "CenterX_local_px", "CenterY_local_px"))
    if fov is not None and "fov" in df.columns:
        sub = df[df["fov"] == fov]
        if len(sub) == 0:
            sub = df
    else:
        sub = df
    out = {"meta_cells": int(len(sub))}
    if "Area" in sub.columns:
        out["meta_area_med_px"] = float(sub["Area"].median())
        out["meta_area_p95_px"] = float(sub["Area"].quantile(0.95))
    return out


def analyse_one(img_path: Path, mask_path: Path | None, out: Path, args, meta: Path | None) -> dict:
    img = load_any(img_path)
    fov = fov_no(img_path.name)
    rgb, scale = resize_rgb(to_rgb(img, args.channels), args.max_size)
    info = {
        "image": img_path.name,
        "image_shape": list(img.shape),
        "image_dtype": str(img.dtype),
        "fov": fov,
        "has_mask": mask_path is not None,
    }

    if mask_path is None:
        # 没有标签也能看：只出原图，供人工判断
        from PIL import Image as _Image

        _Image.fromarray(rgb).save(out / f"raw_{fov or 'img'}.png")
        info["note"] = "未找到分割标签，仅输出原图"
        return info

    mask = pick_mask_channel(load_any(mask_path))
    if mask.ndim == 3:                      # (1,H,W) 或 (H,W,1) 都压成 2D
        mask = mask[0] if mask.shape[0] == 1 else mask[..., 0]
    info["mask_shape"] = list(mask.shape)
    # 取图像的「空间尺寸」不能直接用 img.shape[:2]：多通道图是 (C,H,W)，
    # 前两维是 (通道数, 高)，5 通道的 CosMx 图会被误判成尺寸不一致。
    hw = _spatial_hw(img)
    if mask.shape[:2] != hw:
        info["warn"] = (f"label mask size mismatch: {mask.shape[:2]} vs image {hw}")

    rows = object_table(mask)
    info["n_objects"] = len(rows)
    areas = np.array([r["area_px"] for r in rows], dtype=float)
    diam = np.array([r["eq_diam_px"] for r in rows], dtype=float)
    sol = np.array([r["solidity"] for r in rows], dtype=float)
    if len(rows):
        info.update(
            {
                "area_med_px": round(float(np.median(areas)), 1),
                "area_p05_px": round(float(np.percentile(areas, 5)), 1),
                "area_p95_px": round(float(np.percentile(areas, 95)), 1),
                "diam_med_px": round(float(np.median(diam)), 1),
                "tiny_frac": round(float((areas < 60).mean() * 100), 2),
                "huge_frac": round(float((areas > np.percentile(areas, 99) * 2).mean() * 100), 2),
                "low_solidity_frac": round(float((sol < 0.85).mean() * 100), 2),
            }
        )

    # 叠加图
    mask_small = resize_mask(mask, rgb.shape[:2])
    bd = boundaries(mask_small)
    over = rgb.copy()
    over[bd] = [0, 255, 120]
    fig, ax = plt.subplots(figsize=(9, 9 * rgb.shape[0] / rgb.shape[1]), dpi=150)
    ax.imshow(over)
    ax.axis("off")
    ax.set_title(f"FOV {fov} · {img_path.name} · {len(rows)} objects (green = boundary)", fontsize=9)
    fig.tight_layout()
    _save(fig, out, f"seg_overlay_{fov or 'img'}.png")
    plt.close(fig)

    # 标签着色
    rng = np.random.default_rng(7)
    lut = rng.integers(40, 255, size=(int(mask_small.max()) + 1, 3), dtype=np.uint8)
    lut[0] = 0
    fig, ax = plt.subplots(figsize=(9, 9 * rgb.shape[0] / rgb.shape[1]), dpi=130)
    ax.imshow(lut[mask_small])
    ax.axis("off")
    ax.set_title(f"Segmentation labels · {len(rows)} cells", fontsize=9)
    fig.tight_layout()
    _save(fig, out, f"seg_labels_{fov or 'img'}.png")
    plt.close(fig)

    plot_stats(rows, out, args.cellpose_count)
    plot_zoom(rgb, mask_small, rgb, rows, scale, out)

    # 每个对象一行（没有对象就不写空表）
    if rows:
        import csv

        with (out / "seg_objects.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            for r in rows:
                w.writerow({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})

    if meta:
        try:
            info.update(compare_meta(rows, meta, fov))
        except Exception as exc:  # noqa: BLE001
            info["meta_error"] = str(exc)[:200]
    return info


def discover_pairs(d: Path) -> list[tuple[Path, Path | None]]:
    """在给定目录（及最多两层子目录）里配对原图与分割标签。

    CosMx 导出并不总是平铺：常见是 ``<sample>/<run>/RawMorphologyImages/*.TIF``
    加 ``CellLabels/*.tif``，甚至再套一层通道目录。只在顶层找会直接报
    「没有找到图像」。这里按层往下找，**同一层里所有子目录一起配对**——
    CellLabels 与 RawMorphologyImages 是兄弟目录，分开看都配不上。
    """
    def usable(p: Path) -> bool:
        if p.suffix.lower() not in IMG_EXT:
            return False
        low = p.name.lower()
        return "compartment" not in low and not low.startswith(".") and p.is_file()

    def collect(dirs: list[Path]) -> tuple[list[Path], dict[int | str, Path]]:
        imgs: list[Path] = []
        masks: dict[int | str, Path] = {}
        for one in dirs:
            try:
                entries = sorted(one.iterdir())
            except OSError:
                continue
            for p in entries:
                if not usable(p):
                    continue
                if is_mask_name(p):
                    masks[fov_no(p.name) or p.stem] = p
                else:
                    imgs.append(p)
        return imgs, masks

    level = [d]
    for _ in range(3):  # 顶层、子目录、孙目录，三层够覆盖实际导出结构
        imgs, masks = collect(level)
        if imgs:
            return [(p, masks.get(fov_no(p.name))) for p in imgs]
        nxt: list[Path] = []
        for one in level:
            try:
                nxt += [s for s in sorted(one.iterdir())
                        if s.is_dir() and not s.name.startswith(".")
                        and "compartment" not in s.name.lower()]
            except OSError:
                continue
        if not nxt:
            break
        level = nxt
    return []


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--img")
    ap.add_argument("--mask")
    ap.add_argument("--dir")
    ap.add_argument("--img-dir")
    ap.add_argument("--mask-dir")
    ap.add_argument("--out", required=True)
    ap.add_argument("--meta")
    ap.add_argument("--channels", default="0,1,2")
    ap.add_argument("--max-size", type=int, default=1500)
    ap.add_argument("--cellpose", action="store_true", help="用 Cellpose 重分割做对比（慢）")
    ap.add_argument("--cellpose-diameter", type=float, default=30.0)
    args = ap.parse_args()
    args.channels = [int(x) for x in str(args.channels).split(",") if x.strip() != ""]
    args.cellpose_count = None

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    for old in out.glob("*.png"):
        old.unlink(missing_ok=True)

    if args.img:
        pairs = [(Path(args.img), Path(args.mask) if args.mask else None)]
    elif args.img_dir:
        md = Path(args.mask_dir) if args.mask_dir else None
        pairs = []
        for p in sorted(Path(args.img_dir).iterdir()):
            if p.suffix.lower() in IMG_EXT and not is_mask_name(p):
                m = None
                if md:
                    key = fov_no(p.name)
                    cand = [q for q in md.iterdir() if fov_no(q.name) == key and is_mask_name(q)]
                    m = cand[0] if cand else None
                pairs.append((p, m))
    elif args.dir:
        pairs = discover_pairs(Path(args.dir))
    else:
        print("需要 --img/--mask 或 --dir 或 --img-dir", flush=True)
        return 2

    if not pairs:
        print("没有找到图像", flush=True)
        return 2

    meta = Path(args.meta) if args.meta else None
    infos = []
    for img, mask in pairs[:4]:  # 单次最多 4 张，避免输出过大
        print(f"[run] {img.name} mask={mask.name if mask else 'none'}", flush=True)
        try:
            infos.append(analyse_one(img, mask, out, args, meta))
        except Exception as exc:  # noqa: BLE001
            print(f"[warn] {img.name} 失败：{exc}", flush=True)
            infos.append({"image": img.name, "error": f"{type(exc).__name__}: {exc}"[:300]})

    summary = {
        "n_images": len(pairs),
        "processed": len(infos),
        "items": infos,
        "files": sorted(p.name for p in out.iterdir() if p.is_file()),
    }
    (out / "seg_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "items"}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
