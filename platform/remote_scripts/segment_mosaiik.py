#!/usr/bin/env python3
"""MOSAIK 风格细胞重分割：形态学图像 → 细胞边界，并与官方 CellLabels 对照。

背景
----
MOSAIK（Multi-Origin Spatial Transcriptomics Analysis and Integration Kit,
King's College London, arXiv:2505.11384）把 CosMx / Xenium 的原始影像与转录本
统一进 spatialdata，并用「Cellpose-SAM 分割 + 几何特征去伪影」做**重分割**：
平台自带的 CellLabels 是按固定参数切的，遇到核密集、粘连、坏死区会漏切或过切，
重分割的价值就在于换一套边界，再评估「结论变不变」。

本模块做什么
------------
1. 读形态学图像（CosMx `RawMorphologyImages/*.TIF`，多通道多页）；
2. 自动挑核通道：有 CellLabels 时用「核区/胞质区亮度比」判定（比猜通道序号可靠），
   没有标签时退回「最后一页是 DAPI」的导出惯例并明确提示；
3. 分割：
   * `cellpose` —— 装了 Cellpose 就用它（MOSAIK 上游就是 Cellpose-SAM）；
   * `watershed` —— 没装时的等效替代：核内阈值 → 距离变换 → 局部极大 → 分水岭，
     再用胞质/膜通道把核扩张成细胞体；
4. 去伪影：按面积、实心度、长宽比三类几何指标剔除碎片与条带；
5. 与官方 CellLabels 对照：细胞数比、面积分布、逐细胞 IoU、过分割/欠分割计数；
6. 出图与落盘：边界叠加图、面积分布对比、IoU 分布、`seg_labels.tif`、逐细胞表。

为什么要给「和官方标签的对照」
------------------------------
重分割本身没有标准答案，但**和既有分割的差异**是可量化的：细胞数变了多少、
多少细胞是一对一、多少被拆开或合并。把这些摊开，读者才知道后面重跑注释时
结论的变化是来自边界，而不是来自聚类随机性。
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import tifffile as tf
from scipy import ndimage as ndi
from skimage.feature import peak_local_max
from skimage.filters import gaussian, threshold_otsu, threshold_triangle
from skimage.measure import label as cc_label
from skimage.measure import regionprops
from skimage.morphology import binary_closing, binary_opening, disk, remove_small_holes
from skimage.segmentation import expand_labels, find_boundaries, watershed

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_SYS = sys
_SYS.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import (BAD, GRID, INK_2, MUTED, OK, SEQ, no_grid,  # noqa: E402
                       save as _save, setup as _setup)

_setup()

IMG_EXT = (".tif", ".tiff")


# --------------------------------------------------------------------------- #
# 发现输入
# --------------------------------------------------------------------------- #
def find_images(base: Path) -> list[Path]:
    """形态学图像。CosMx 导出在 `<sample>/<run>/RawMorphologyImages/`，也兼容平铺。"""
    for pat in ("**/RawMorphologyImages/*", "**/MorphologyImages/*", "**/*"):
        hit = [p for p in sorted(base.glob(pat))
               if p.is_file() and p.suffix.lower() in IMG_EXT]
        # 平铺目录里可能混着 CellLabels，按文件名排除
        hit = [p for p in hit if "celllabel" not in p.name.lower()
               and "compartment" not in p.name.lower()]
        if hit:
            return hit
    return []


def find_labels(base: Path, stem_hint: str = "") -> Path | None:
    """官方细胞标签（每像素一个细胞 ID，用于一致性对照）。"""
    cands = [p for p in base.rglob("*")
             if p.is_file() and p.suffix.lower() in IMG_EXT
             and "celllabel" in p.name.lower()]
    return _match_fov(cands, stem_hint)


def find_compartment(base: Path, stem_hint: str = "") -> Path | None:
    """分区标签（1=核 / 2=胞质 / 3=膜）。

    它和 CellLabels 是两回事：CellLabels 每像素存的是「第几个细胞」，用它算
    「核区亮度比」只会落到 1 号细胞的几十个像素上；判通道语义必须用分区图。
    """
    cands = [p for p in base.rglob("*")
             if p.is_file() and p.suffix.lower() in IMG_EXT
             and "compartment" in p.name.lower()]
    return _match_fov(cands, stem_hint)


def _match_fov(cands: list[Path], stem_hint: str) -> Path | None:
    if not cands:
        return None
    if stem_hint:
        token = stem_hint.split("_")[-1].upper()      # ..._F001_Z004.TIF -> F001
        for p in cands:
            if token and token.split(".")[0] in p.name.upper():
                return p
    return sorted(cands)[0]


def pick_fov(paths: list[Path], want: str) -> Path:
    if not want.strip():
        return paths[0]
    w = want.strip().upper()
    for p in paths:
        if w in p.name.upper():
            return p
    return paths[0]


# --------------------------------------------------------------------------- #
# 通道语义
# --------------------------------------------------------------------------- #
def _ratio_in_mask(ch: np.ndarray, mask: np.ndarray) -> float:
    if mask.sum() < 100 or (~mask).sum() < 100:
        return 0.0
    return float(ch[mask].mean() / max(ch[~mask].mean(), 1e-6))


def pick_nucleus_channel(img: np.ndarray, comp: np.ndarray | None,
                         force: int = -1) -> tuple[int, str]:
    """返回 (核通道序号, 判定依据)。

    有官方标签时按「核区 vs 其余」的亮度比选——比猜导出顺序稳得多：
    CosMx 的五页 TIF 里，只有 DAPI 在核区显著更亮（实测 4.3 倍），
    胞质/膜通道的比值在 1.5 上下，暗通道接近 1。
    """
    if img.ndim == 2:
        return 0, "单通道图像"
    n = img.shape[0]
    if 0 <= force < n:
        return force, f"用户指定第 {force} 页"
    if comp is not None and comp.shape == img.shape[1:]:
        # CompartmentLabels: 1=核、2=胞质、3=膜（0 为背景）。核/背景比最能分开 DAPI。
        best, best_r = 0, -1.0
        for i in range(n):
            r = _ratio_in_mask(img[i].astype(np.float32), comp == 1)
            if r > best_r:
                best, best_r = i, r
        return best, f"按核区亮度比自动判定（第 {best} 页，比值 {best_r:.2f}）"
    # 没有标签：CosMx 导出惯例是 488/550/650/DAPI，核在最后；再按「前景占比最小
    # 但非零」做一次兜底，避免遇到 4 页以外的排布时选到膜通道。
    last = n - 1
    fracs = []
    for i in range(n):
        ch = img[i].astype(np.float32)
        sub = ch[::4, ::4]
        try:
            fracs.append(float((sub > threshold_otsu(sub)).mean()))
        except Exception:  # noqa: BLE001 - 常数图像
            fracs.append(1.0)
    plausible = [i for i, f in enumerate(fracs) if 0.002 < f < 0.35]
    pick = last if last in plausible else (plausible[-1] if plausible else last)
    return pick, f"无官方标签，按导出惯例取第 {pick} 页（前景占比 {fracs[pick]*100:.1f}%）"


def pick_body_channel(img: np.ndarray, comp: np.ndarray | None,
                      nucleus: int) -> int:
    """胞质/膜通道：在「非核区的细胞体」里更亮的那个。扩张细胞边界时用它兜住。"""
    if img.ndim == 2:
        return -1
    if comp is not None and comp.shape == img.shape[1:]:
        best, best_r = -1, 0.0
        for i in range(img.shape[0]):
            if i == nucleus:
                continue
            r = _ratio_in_mask(img[i].astype(np.float32), comp == 2)
            if r > best_r:
                best, best_r = i, r
        return best if best_r > 1.1 else -1
    # 无标签：取前景占比最大的通道（膜/胞质染色覆盖面积通常最大）
    best, best_f = -1, -1.0
    for i in range(img.shape[0]):
        if i == nucleus:
            continue
        sub = img[i][::4, ::4].astype(np.float32)
        try:
            f = float((sub > threshold_otsu(sub)).mean())
        except Exception:  # noqa: BLE001
            continue
        if f > best_f:
            best, best_f = i, f
    return best


# --------------------------------------------------------------------------- #
# 分割
# --------------------------------------------------------------------------- #
def segment_watershed(nuc: np.ndarray, body: np.ndarray | None,
                      min_distance: int, dilate: int,
                      sigma: float = 1.5) -> np.ndarray:
    """核检测 + 距离分水岭 + 核扩张，返回 uint32 标签图。"""
    f = nuc.astype(np.float32)
    f = gaussian(f, sigma, preserve_range=True)
    try:
        thr = threshold_otsu(f)
    except Exception:  # noqa: BLE001 - 常数图
        thr = float(f.max()) * 0.5
    mask = f > thr
    # 形态学清理：抹掉孤立噪点、填掉核内空洞，避免距离变换出现假峰
    mask = binary_opening(mask, disk(1))
    mask = remove_small_holes(mask, area_threshold=64)
    if mask.sum() == 0:
        return np.zeros(nuc.shape, dtype=np.uint32)

    dist = ndi.distance_transform_edt(mask)
    coords = peak_local_max(dist, min_distance=max(2, int(min_distance)),
                            labels=mask, exclude_border=False)
    markers = np.zeros(nuc.shape, dtype=np.int32)
    for k, (y, x) in enumerate(coords, start=1):
        markers[y, x] = k
    labels = watershed(-dist, markers, mask=mask)

    if body is not None and dilate > 0:
        # 把核长成细胞体。这里用 `expand_labels`（按最近核做 Voronoi 扩张）
        # 而不是「在胞质通道上再跑一次分水岭」：实测胞质通道阈值化后只剩
        # 5% 前景，扩张被卡住，面积几乎不变（618 → 630 px²），而参考细胞是
        # 1882 px²。几何扩张能把面积补到位，再用一个宽松的组织掩膜拦住背景。
        labels = expand_labels(labels, distance=max(1, int(dilate)))
        b = gaussian(body.astype(np.float32), sigma, preserve_range=True)
        nz = b[b > 0]
        if nz.size:
            # 用低分位做组织掩膜：只要不是纯黑背景就允许细胞长过去，
            # 避免把细胞边缘削掉（严格阈值会让 IoU 掉得更厉害）
            tissue = b > float(np.percentile(nz, 25))
            tissue = binary_closing(tissue, disk(2))
            labels = np.where(tissue | (labels > 0), labels, 0)
    return labels.astype(np.uint32)


def estimate_nucleus_radius(nuc: np.ndarray, ds: int = 4) -> float | None:
    """从 DAPI 图估典型核半径（全分辨率像素）。

    做法：降采样 → Otsu 前景 → 距离变换 → 距离图的局部极大值，
    每个极大值的高度就是那个核的**内切半径**；取中位数即典型核半径。

    刻意不读官方 ``CellLabels``：重分割的立论前提就是「官方边界可能不对」，
    用它的核尺寸去定参，等于先用答案再答题，后面判「官方漏切」就成了循环论证。
    DAPI 是原始观测，用它定尺度是独立的。
    """
    small = gaussian(nuc[::ds, ::ds].astype(np.float32), 1.0, preserve_range=True)
    try:
        thr = threshold_otsu(small)
    except Exception:  # noqa: BLE001 - 常数图
        return None
    mask = binary_opening(small > thr, disk(1))
    if mask.sum() < 16:
        return None
    dist = ndi.distance_transform_edt(mask)
    peaks = peak_local_max(dist, min_distance=3, labels=mask, exclude_border=False)
    if len(peaks) < 8:
        return None
    r_small = float(np.median(dist[tuple(peaks.T)]))
    return r_small * ds


def auto_params(nuc: np.ndarray, radius: float | None) -> dict:
    """把核半径换算成两个参数，并交代换算依据。

    * ``min_distance`` ≈ 0.5 × 核半径：分水岭的种子点在**一个核内**只该有一个，
      核半径就是它的自然抑制半径；按半半径取是为了给「两个紧贴的粘连核」
      留出各自出种子的余地。实测 F001/F008/F016 三个视野都在官方细胞数 ±12% 内。
    * ``dilate`` ≈ 1.3 × 核半径：细胞体半径约是核的 2.0–2.3 倍，
      减去核本身，需要向外扩的距离大约就在 1.0–1.3 个核半径之间。
    """
    if not radius or radius <= 0:
        return {"min_distance": 4, "dilate": 16, "radius": None, "source": "fallback"}
    md = max(2, int(round(0.5 * radius)))
    dl = max(4, int(round(1.3 * radius)))
    return {"min_distance": md, "dilate": dl, "radius": round(radius, 1),
            "source": "estimated from DAPI"}


def parse_per_fov(spec: str) -> dict[str, dict[str, int]]:
    """``--per-fov "F001=6,F008=3,dilate=F001=20"`` 这种人工覆盖。

    支持 ``<FOV>=<min_distance>`` 与 ``dilate=<FOV>=<值>`` 两种写法；
    人工给的值优先级最高——自动估计只是起点，拿到显微镜前对一眼更算数。
    """
    out: dict[str, dict[str, int]] = {}
    for item in (spec or "").split(","):
        item = item.strip()
        if not item or "=" not in item:
            continue
        parts = item.split("=")
        try:
            if len(parts) == 3 and parts[0].strip().lower() == "dilate":
                out.setdefault(parts[1].strip().upper(), {})["dilate"] = int(parts[2])
            elif len(parts) == 2:
                out.setdefault(parts[0].strip().upper(), {})["min_distance"] = int(parts[1])
        except ValueError:
            print(f"[warn] 忽略无法解析的 per-fov 项：{item}", file=sys.stderr)
    return out


def _has_cellpose() -> bool:
    """装了没有（不加载模型）。仅用于在报告里区分「未安装」与「装了但没用」。"""
    import importlib.util
    try:
        return importlib.util.find_spec("cellpose") is not None
    except (ImportError, ValueError):
        return False


def _cuda_available() -> bool:
    """有没有可用的 GPU。

    Cellpose-SAM 是 ViT 级别的模型，CPU 上一个 1600×1000 视野要跑好几分钟，
    用户看到的是「一直转圈、没有任何输出」。所以 auto 只在有 GPU 时才走它。
    """
    try:
        import torch

        return bool(torch.cuda.is_available())
    except Exception:  # noqa: BLE001 - 没装 torch 就是没有
        return False


def segment_cellpose(nuc_rgb: np.ndarray, diameter: float,
                     model: str = "cpsam_v2",
                     channels: list[int] | None = None) -> tuple[np.ndarray, str]:
    """走 Cellpose（MOSAIK 上游就是 Cellpose-SAM）。未装时抛 ImportError 由上层回落。

    Cellpose 4.x 的默认权重就是 ``cpsam_v2``（Cellpose-SAM），与 MOSAIK 一致；
    3.x 只有 cyto/cyto2/cyto3。三代的构造与 eval 签名都不同，这里逐级降级试。

    名字要写 ``cpsam_v2`` 而不是旧别名 ``cpsam``：cellpose 4.2 只认文件名，
    ``cpsam`` 会被当成另一个模型去下载（离线安装包只放了 ``cpsam_v2``，
    0.3.31 离线下会卡在联网下载）。
    """
    from cellpose import models  # noqa: F401 - 未装即抛

    kw = {}
    if diameter and diameter > 0:
        kw["diameter"] = float(diameter)
    gpu = _cuda_available()   # 有 GPU 就用：CPU 上 SAM 慢到不可用
    net, used = None, ""
    # 依次尝试：4.x 的 cpsam → 4.x 默认 → 3.x 的 model_type；CUDA 初始化失败再退回 CPU
    for dev in ([gpu, False] if gpu else [False]):
        for build, name in (
                (lambda d=dev: models.CellposeModel(gpu=d, pretrained_model=model), model),
                (lambda d=dev: models.CellposeModel(gpu=d), "cellpose-default"),
                (lambda d=dev: models.CellposeModel(gpu=d, model_type="cyto3"), "cyto3"),
                (lambda d=dev: models.Cellpose(gpu=d, model_type="cyto3"), "cyto3"),
        ):
            try:
                net, used = build(), name
                if dev:
                    used += " · GPU"
                break
            except Exception:  # noqa: BLE001 - 换下一个构造方式
                continue
        if net is not None:
            break
    if net is None:
        raise RuntimeError("cellpose 已安装但模型都无法加载（权重下载失败？）")

    ch = channels or [0, 0]
    two_ch = len(ch) == 2 and ch != [0, 0]
    try:
        # 4.x 用 channel_axis：双通道图要指明最后一维是通道
        out = net.eval(nuc_rgb, channel_axis=(2 if two_ch else None), **kw)
    except TypeError:
        # 3.x 用 channels=[cyto, nuclei]，[2,1] = 胞质 + 核
        out = net.eval(nuc_rgb, channels=ch, **kw)
    masks = out[0] if isinstance(out, (list, tuple)) else out
    return (np.asarray(masks, dtype=np.uint32),
            f"cellpose({used}{' · 2ch' if two_ch else ' · 1ch'})")


def drop_artifacts(labels: np.ndarray, min_area: int, max_area: int,
                   min_solidity: float, max_axis_ratio: float
                   ) -> tuple[np.ndarray, dict[str, int], dict[int, dict]]:
    """按几何特征剔除伪影（MOSAIK 也用几何规则清碎片/条带）。

    返回 (清理后的标签图, 各规则剔除数, 保留对象的属性表)。
    """
    reasons = {"too_small": 0, "too_large": 0, "low_solidity": 0,
               "elongated": 0, "kept": 0}
    keep: dict[int, dict] = {}
    remap = np.zeros(int(labels.max()) + 1, dtype=np.uint32)
    nxt = 1
    for rp in regionprops(labels):
        area = float(rp.area)
        if area < min_area:
            reasons["too_small"] += 1
            continue
        if area > max_area:
            reasons["too_large"] += 1
            continue
        if rp.solidity < min_solidity:
            reasons["low_solidity"] += 1
            continue
        # skimage 新版本里这两个是标量，老版本是长度 2 的数组
        minor = float(np.atleast_1d(rp.axis_minor_length).min() or 1.0)
        major = float(np.atleast_1d(rp.axis_major_length).max())
        if major / max(minor, 1e-6) > max_axis_ratio:
            reasons["elongated"] += 1
            continue
        remap[rp.label] = nxt
        keep[nxt] = {"area": area, "solidity": float(rp.solidity),
                     "axis_ratio": major / max(minor, 1e-6),
                     "y": float(rp.centroid[0]), "x": float(rp.centroid[1])}
        nxt += 1
        reasons["kept"] += 1
    return remap[labels], reasons, keep


# --------------------------------------------------------------------------- #
# 与官方标签对照
# --------------------------------------------------------------------------- #
def compare_with_reference(new: np.ndarray, ref: np.ndarray) -> dict:
    """逐细胞 IoU 对照（稀疏实现，全片 7000 细胞也不会炸内存）。

    先把 (new_label, ref_label) 的两两重合像素数算成稀疏表，再只对这些真实
    重合的配对算 IoU——不能用 ``na × nb`` 的稠密矩阵，全片 7000×7000 的
    float64 就是 392 MB，换成 10 万细胞直接爆。
    """
    a = new.astype(np.int64).ravel()
    b = ref.astype(np.int64).ravel()
    na = int(a.max())
    nb = int(b.max())
    area_new = np.bincount(a, minlength=na + 1)[1:].astype(np.float64)
    area_ref = np.bincount(b, minlength=nb + 1)[1:].astype(np.float64)
    n_new = int((area_new > 0).sum())
    n_ref = int((area_ref > 0).sum())
    empty = {"n_new": n_new, "n_ref": n_ref, "matched": 0, "matched_frac": 0.0,
             "median_iou": 0.0, "iou_ge_05": 0, "iou_ge_075": 0,
             "split_ref_cells": 0, "merged_new_cells": 0,
             "area_new_median": float(np.median(area_new[area_new > 0]))
             if n_new else 0.0,
             "area_ref_median": float(np.median(area_ref[area_ref > 0]))
             if n_ref else 0.0,
             "best_iou": np.array([]), "area_new": area_new[area_new > 0],
             "area_ref": area_ref[area_ref > 0]}
    if na == 0 or nb == 0:
        return empty
    m = (a > 0) & (b > 0)
    if not m.any():
        return empty
    key, cnt = np.unique(a[m] * (nb + 1) + b[m], return_counts=True)
    la = key // (nb + 1)
    lb = key % (nb + 1)
    inter = cnt.astype(np.float64)
    union = area_new[la - 1] + area_ref[lb - 1] - inter
    iou = np.where(union > 0, inter / np.maximum(union, 1e-9), 0.0)

    # 每个新细胞的最优配对
    best = np.zeros(na, dtype=np.float64)
    np.maximum.at(best, la - 1, iou)
    best_new = best[area_new > 0]
    big = iou > 0.2
    # 一个官方细胞被切成几块 / 几个官方细胞被并成一块
    splits = int((np.bincount(lb[big] - 1, minlength=nb) >= 2).sum())
    merges = int((np.bincount(la[big] - 1, minlength=na) >= 2).sum())
    matched = int((best_new >= 0.5).sum())
    return {
        "n_new": n_new, "n_ref": n_ref,
        "matched": matched,
        "matched_frac": round(matched / max(n_new, 1), 4),
        "median_iou": round(float(np.median(best_new)) if best_new.size else 0.0, 4),
        "iou_ge_05": matched,
        "iou_ge_075": int((best_new >= 0.75).sum()),
        "split_ref_cells": splits,
        "merged_new_cells": merges,
        "area_new_median": float(np.median(area_new[area_new > 0])),
        "area_ref_median": float(np.median(area_ref[area_ref > 0])),
        "best_iou": best_new,
        "area_new": area_new[area_new > 0],
        "area_ref": area_ref[area_ref > 0],
    }


def main() -> int:  # noqa: C901
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True, help="样本目录（含形态学图像）")
    ap.add_argument("--out", default="runs/segment_mosaiik")
    ap.add_argument("--backend", default="auto",
                    choices=["auto", "cellpose", "watershed"],
                    help="auto=有 Cellpose 就用，否则分水岭核扩张")
    ap.add_argument("--fov", default="", help="只跑某个 FOV（留空=第一个）")
    ap.add_argument("--channel", type=int, default=-1, help="核通道序号（-1=自动）")
    ap.add_argument("--min-area", type=int, default=40, help="最小细胞面积(px²)")
    ap.add_argument("--max-area", type=int, default=40000, help="最大细胞面积(px²)")
    ap.add_argument("--min-solidity", type=float, default=0.35,
                    help="实心度下限，低于此判为碎片/条带")
    ap.add_argument("--max-axis-ratio", type=float, default=8.0,
                    help="长宽比上限，过滤细长伪影")
    ap.add_argument("--min-distance", default="auto",
                    help="核中心最小间距(px)：越小越容易把一个大核切成几个。"
                         "auto=按该视野的 DAPI 估核半径再换算（推荐）；"
                         "也可以给具体整数，或用 --per-fov 按视野分别指定")
    ap.add_argument("--dilate", default="auto",
                    help="核向外扩张成细胞体的像素数；0=只要核。"
                         "auto=按估出的核半径换算（约 1.3×核半径）")
    ap.add_argument("--per-fov", default="",
                    help='人工覆盖个别视野，如 "F001=6,dilate=F001=20"；'
                         "给了就以人工值为准，不再用 auto")
    ap.add_argument("--diameter", type=float, default=0.0,
                    help="Cellpose 细胞直径(px)；0=按估出的核半径 ×2 传入")
    ap.add_argument("--px-um", type=float, default=0.12028, help="像素边长(µm)")
    ap.add_argument("--crop", type=int, default=0,
                    help="只处理左上角 N×N 像素（调试用，0=全图）")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    base = Path(args.dir)
    if not base.is_dir():
        print(f"[error] 目录不存在：{base}", file=sys.stderr)
        raise SystemExit(3)
    imgs = find_images(base)
    if not imgs:
        print(f"[error] {base} 下没有 tif/tiff 图像；分割需要原始形态学图像。",
              file=sys.stderr)
        raise SystemExit(3)
    img_path = pick_fov(imgs, args.fov)
    print(f"[info] 图像：{img_path.name}（共 {len(imgs)} 个 FOV，本次 1 个）")

    raw = tf.imread(str(img_path))
    if raw.ndim == 2:
        raw = raw[None]
    if args.crop:
        raw = raw[:, : args.crop, : args.crop]
    n_ch, H, W = raw.shape
    print(f"[info] 尺寸 {H}×{W}，{n_ch} 个通道")

    lab_path = find_labels(base, img_path.stem)
    ref = None
    if lab_path is not None:
        try:
            ref = tf.imread(str(lab_path))
            if ref.shape != (H, W):
                ref = ref[:H, :W] if ref.shape[0] >= H and ref.shape[1] >= W else None
            if ref is not None and ref.dtype.kind == "f":
                ref = ref.astype(np.uint32)
        except OSError:
            ref = None
    if ref is not None:
        print(f"[info] 官方标签：{lab_path.name}（{int(np.unique(ref[ref > 0]).size):,} 个细胞）")
    else:
        print("[warn] 没找到 CellLabels，跳过一致性对照")

    # 分区图只用来判通道语义（核/胞质/膜），不参与对照
    comp_path = find_compartment(base, img_path.stem)
    comp = None
    if comp_path is not None:
        try:
            comp = tf.imread(str(comp_path))
            if comp.shape != (H, W):
                comp = comp[:H, :W] if comp.shape[0] >= H and comp.shape[1] >= W else None
        except OSError:
            comp = None
    nuc_idx, why = pick_nucleus_channel(raw, comp, args.channel)
    print(f"[info] 核通道：{why}")
    body_idx = pick_body_channel(raw, comp, nuc_idx)
    body = raw[body_idx].astype(np.float32) if body_idx >= 0 else None
    if body_idx >= 0:
        print(f"[info] 胞质/膜通道：第 {body_idx} 页（用于把核扩张成细胞体）")

    nuc = raw[nuc_idx].astype(np.float32)

    # ---- 本视野自己的参数：先估核尺寸，再按需人工覆盖 ----------------------
    # 不同 FOV 的细胞密度、核形态差得很远（同一块组织边缘 vs 中心的核直径
    # 能差 1.5 倍），所以一个全局 min_distance 必然在有些视野上过切、有些欠切。
    # 这里逐视野定参，并把「用了什么值、依据是什么」写进 summary，可复核。
    radius = estimate_nucleus_radius(nuc)
    ap_auto = auto_params(nuc, radius)
    fov_key = img_path.stem.upper()
    overrides = parse_per_fov(args.per_fov)
    md = ap_auto["min_distance"]
    if str(args.min_distance).strip().lower() != "auto":
        try:
            md = int(args.min_distance)
            ap_auto["source"] = "manual --min-distance"
        except ValueError:
            print(f"[warn] --min-distance 只能是整数或 auto，收到 {args.min_distance!r}，"
                  "按 auto 处理", file=sys.stderr)
    dl = ap_auto["dilate"]
    if str(args.dilate).strip().lower() != "auto":
        try:
            dl = int(args.dilate)
            ap_auto["source"] = "manual --dilate"
        except ValueError:
            print(f"[warn] --dilate 只能是整数或 auto，收到 {args.dilate!r}，按 auto 处理",
                  file=sys.stderr)
    # 人工覆盖优先级最高：这层是给「看了一眼图觉得不对」留的
    ov = overrides.get(fov_key) or {}
    if "min_distance" in ov:
        md = ov["min_distance"]
        ap_auto["source"] = "manual --per-fov"
    if "dilate" in ov:
        dl = ov["dilate"]
        ap_auto["source"] = "manual --per-fov"
    print(f"[info] 本视野参数：核半径≈{ap_auto['radius']}px → "
          f"min_distance={md}、dilate={dl}（来源：{ap_auto['source']}）")
    if radius is None:
        print("[warn] 没能从 DAPI 估出核半径（前景太少），退回保守默认值；"
              "可用 --min-distance / --per-fov 手工指定")

    backend = args.backend
    labels = None
    backend_used = ""
    note = ""
    if backend == "auto" and _has_cellpose() and not _cuda_available():
        # 装了 Cellpose 但没有 GPU：不自动走它，否则一个视野能转十分钟以上。
        # 用户确实想要 SAM 的效果时，把后端选成「强制 Cellpose」即可。
        backend = "watershed"
        note = ("CPU 环境跳过 Cellpose-SAM（每视野数分钟以上）；"
                "想要 SAM 分割请在「分割后端」里选「强制 Cellpose」")
    if backend in ("auto", "cellpose"):
        try:
            # MOSAIK 喂给 Cellpose-SAM 的是多通道形态学图，不是单张 DAPI。
            # 只给核通道时它拿到的是「一堆小圆斑」，会按核去切、细胞质边界全靠猜
            # （实测 F008 裁剪块：单通道 IoU 0.21，细胞中位面积只有 11 µm²）。
            # 有胞质/膜通道就拼成 [核, 胞质] 双通道按 cyto+nuclei 语义传进去。
            def _stretch(a: np.ndarray) -> np.ndarray:
                lo, hi = np.percentile(a, (1, 99.8))
                return np.clip((a - lo) / max(hi - lo, 1e-6), 0, 1)

            if body is not None:
                stack = np.stack([_stretch(nuc), _stretch(body)], axis=-1)
                img_in, chans = (stack * 255).astype(np.uint8), [2, 1]
            else:
                img_in, chans = (_stretch(nuc) * 255).astype(np.uint8), [0, 0]
            # diameter 交给 Cellpose 自己估（它的 size 模型就是干这个的）：
            # 手动传核直径会把它按「小目标」缩放，细胞质范围被压掉
            # （实测 F008 裁剪块：传 24 px 时中位面积 14 µm²，官方 ~24 µm²）。
            # 只有用户显式给了 --diameter 才覆盖。
            dia = float(args.diameter or 0.0)
            labels, backend_used = segment_cellpose(img_in, dia, channels=chans)
        except ImportError:
            if backend == "cellpose":
                print("[error] 指定了 --backend cellpose，但环境里没有 cellpose。",
                      file=sys.stderr)
                raise SystemExit(3)
            note = "未安装 cellpose，已回落到分水岭核扩张"
        except Exception as exc:  # noqa: BLE001 - 模型权重/显存等
            if backend == "cellpose":
                print(f"[error] cellpose 运行失败：{exc}", file=sys.stderr)
                raise SystemExit(3)
            note = f"cellpose 不可用（{str(exc)[:80]}），已回落到分水岭核扩张"
    if labels is None:
        labels = segment_watershed(nuc, body, md, dl)
        backend_used = "watershed+expand" if body is not None and dl else "watershed"
    print(f"[info] 分割后端：{backend_used}"
          + (f"（{note}）" if note else ""))

    n_before = int(labels.max())
    clean, reasons, keep = drop_artifacts(
        labels, args.min_area, args.max_area, args.min_solidity,
        args.max_axis_ratio)
    print(f"[info] 去伪影：{n_before} → {int(clean.max())}（"
          + "，".join(f"{k}={v}" for k, v in reasons.items()) + "）")

    # ---- 与官方标签对照 ----------------------------------------------------
    cmp: dict = {}
    if ref is not None:
        cmp = compare_with_reference(clean, ref)
        print(f"[info] 对照：新 {cmp['n_new']} / 官方 {cmp['n_ref']} 细胞，"
              f"中位 IoU {cmp['median_iou']:.2f}，IoU≥0.5 占 "
              f"{cmp['matched_frac']*100:.1f}%，拆开 {cmp['split_ref_cells']} / "
              f"合并 {cmp['merged_new_cells']}")

    # ---- 落盘：标签图与逐细胞表 -------------------------------------------
    tf.imwrite(str(out / "seg_labels.tif"), clean.astype(np.uint32),
               compression="zlib")
    rows = ["cell_id,area_px,area_um2,solidity,axis_ratio,centroid_x,centroid_y"]
    for cid, d in keep.items():
        rows.append(f"{cid},{d['area']:.0f},{d['area']*args.px_um**2:.1f},"
                    f"{d['solidity']:.3f},{d['axis_ratio']:.2f},"
                    f"{d['x']:.1f},{d['y']:.1f}")
    (out / "seg_cells.csv").write_text("\n".join(rows) + "\n", encoding="utf-8")

    # ---- 图 1：边界叠加（原图裁一块，绿的官方、红的本次）------------------
    areas = np.array([d["area"] for d in keep.values()]) if keep else np.array([0.0])
    cy, cx = H // 2, W // 2
    side = int(min(900, H, W))
    y0, y1 = max(0, cy - side // 2), min(H, cy + side // 2)
    x0, x1 = max(0, cx - side // 2), min(W, cx + side // 2)
    base_img = nuc[y0:y1, x0:x1]
    lo, hi = np.percentile(base_img, (1, 99.5))
    base_img = np.clip((base_img - lo) / max(hi - lo, 1e-6), 0, 1)
    new_b = find_boundaries(clean[y0:y1, x0:x1], mode="inner")
    fig, axes = plt.subplots(1, 2 if ref is not None else 1,
                             figsize=(7.2 if ref is None else 13.0, 6.0),
                             squeeze=False)
    ax = axes[0][0]
    ax.imshow(base_img, cmap="gray")
    ax.imshow(np.ma.masked_where(~new_b, new_b), cmap="autumn", alpha=.95)
    ax.set_title(f"Re-segmentation · {backend_used}\n{len(keep):,} cells", fontsize=9.5)
    ax.set_xticks([])
    ax.set_yticks([])
    if ref is not None:
        ref_b = find_boundaries(ref[y0:y1, x0:x1], mode="inner")
        ax2 = axes[0][1]
        ax2.imshow(base_img, cmap="gray")
        ax2.imshow(np.ma.masked_where(~ref_b, ref_b), cmap="winter", alpha=.9)
        ax2.set_title(f"Provided CellLabels\n{int(ref.max()):,} cells", fontsize=9.5)
        ax2.set_xticks([])
        ax2.set_yticks([])
    fig.suptitle(f"Cell boundaries on raw morphology · {img_path.name}", fontsize=10.5)
    fig.tight_layout()
    _save(fig, out, "seg_overlay")
    plt.close(fig)

    # ---- 图 2：面积分布 + 质量指标 ----------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.9))
    ax = axes[0]
    bins = np.logspace(np.log10(max(areas.min(), 1)), np.log10(max(areas.max(), 10)), 45)
    ax.hist(areas, bins=bins, color=SEQ(.62), alpha=.85, label="re-segmented")
    if ref is not None and cmp:
        ra = cmp.get("area_ref")
        if ra is not None and len(ra):
            ax.hist(ra, bins=bins, histtype="step", color=BAD, lw=1.4,
                    label="provided")
    ax.set_xscale("log")
    ax.set_xlabel("cell area (px²)")
    ax.set_ylabel("cells")
    ax.set_title("Area distribution", fontsize=9.5)
    no_grid(ax)
    ax.grid(True, color=GRID, lw=.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=7.5, labelcolor=INK_2)

    ax = axes[1]
    names = ["kept", "too_small", "too_large", "low_solidity", "elongated"]
    vals = [reasons.get(k, 0) for k in names]
    ax.barh(np.arange(len(names)), vals,
            color=[OK] + [BAD] * 4, height=.62, linewidth=0)
    ax.set_yticks(np.arange(len(names)))
    ax.set_yticklabels(names, fontsize=8)
    for i, v in enumerate(vals):
        ax.text(v + max(vals) * .02, i, f"{v:,}", va="center", fontsize=7.5,
                color=INK_2)
    ax.set_title("Artifact filters (MOSAIK-style geometry)", fontsize=9.5)
    ax.set_xlabel("objects")
    no_grid(ax)
    ax.grid(True, axis="x", color=GRID, lw=.6)
    ax.set_axisbelow(True)
    ax.set_xlim(0, max(vals) * 1.18 if max(vals) else 1)

    ax = axes[2]
    if ref is not None and cmp:
        best = cmp.get("best_iou")
        if best is not None:
            ax.hist(best, bins=np.linspace(0, 1, 41), color=SEQ(.5), alpha=.9)
            ax.axvline(0.5, color=BAD, lw=1, ls="--")
            ax.text(0.51, ax.get_ylim()[1] * .86, "IoU 0.5", fontsize=7,
                    color=BAD)
            ax.set_xlabel("best IoU vs provided cell")
            ax.set_ylabel("re-segmented cells")
            ax.set_title("One-to-one overlap", fontsize=9.5)
    else:
        ax.axis("off")
        ax.text(.5, .5, "no CellLabels found", ha="center", va="center",
                fontsize=9, color=MUTED, transform=ax.transAxes)
    no_grid(ax)
    ax.grid(True, color=GRID, lw=.6)
    ax.set_axisbelow(True)
    fig.tight_layout()
    _save(fig, out, "seg_qc")
    plt.close(fig)

    # ---- summary ----------------------------------------------------------
    files = [p.name for p in sorted(out.glob("*"))
             if p.suffix in (".png", ".pdf", ".csv", ".json", ".tif")]
    # 细胞数比值：参数既然是按视野各自估的，这个比值就不再是「调参提示」，
    # 而是**分割差异的量化**——它与本软件「官方漏切/多切」的判定同义。
    # 只有偏差大到 1.5 倍以上才提示，且此时优先怀疑视野本身（坏死区、密集层），
    # 而不是让用户改全局参数。
    ratio = round(float(clean.max()) / cmp["n_ref"], 3) if cmp.get("n_ref") else None
    hint = ""
    if ratio is not None and (ratio > 1.5 or ratio < 0.67):
        hint = (f"本次切出 {ratio:.2f} 倍于官方标签的细胞。参数已按本视野的核尺寸自动定"
                f"（min_distance={md}），出现这么大偏差通常是视野本身的问题："
                f"密集层/坏死区里核边界本来就不清。可用 --per-fov \"{img_path.stem}={md}\" "
                f"单独覆盖这个视野的参数，再对照一次。")
        print(f"[warn] {hint}")
    summary = {
        "image": img_path.name,
        "n_channels": int(n_ch),
        "nucleus_channel": int(nuc_idx),
        "nucleus_reason": why,
        "body_channel": int(body_idx),
        "backend": backend_used,
        "backend_note": note,
        "requested_backend": args.backend,
        # 环境里到底有没有 Cellpose：报告要据此决定是「没装所以用了替代方案」
        # 还是「装了但这次选了分水岭」，两种话说法完全不同。
        "cellpose_available": _has_cellpose(),
        "params": {"min_distance": int(md), "dilate": int(dl),
                   "source": ap_auto["source"],
                   "nucleus_radius_px": ap_auto["radius"],
                   "per_fov_overrides": args.per_fov},
        "width": int(W), "height": int(H),
        "px_um": args.px_um,
        "n_before_filter": n_before,
        "n_cells": int(clean.max()),
        "filter": {"min_area": args.min_area, "max_area": args.max_area,
                   "min_solidity": args.min_solidity,
                   "max_axis_ratio": args.max_axis_ratio},
        "filter_reasons": reasons,
        "expand_px": int(dl),
        "median_area_px": float(np.median(areas)) if len(areas) else 0.0,
        "median_area_um2": float(np.median(areas) * args.px_um ** 2) if len(areas) else 0.0,
        "density_per_mm2": round(float(clean.max()) / max(
            (H * args.px_um / 1000.0) * (W * args.px_um / 1000.0), 1e-9), 1),
        "reference": (Path(lab_path).name if lab_path else ""),
        "io_cells_ratio": ratio,
        "tuning_hint": hint,
        "compare": {k: v for k, v in cmp.items() if not isinstance(v, np.ndarray)},
        "files": files,
    }
    (out / "seg_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] {out} · {int(clean.max()):,} 个细胞 · 中位面积 "
          f"{summary['median_area_um2']:.1f} µm²")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
