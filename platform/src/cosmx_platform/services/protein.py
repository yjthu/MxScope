"""CosMx 蛋白 panel 的读取与质控。

为什么单独一个模块而不是塞进 RNA 主线

* 蛋白是 **抗体荧光强度**（浮点、几十到几百 AU），不是整数 counts：RNA 侧的
  `min_counts`、CPM、log1p、marker 打分、CellTypist 全部不适用，硬灌进去只会
  得到「强度之和」这种没有含义的 `nCount_RNA`。
* 一次导出里混着三类列：**抗体**（真正要分析的 64 个）、**同型对照**
  （Ms IgG1 / Rb IgG，用来定背景底）、**成像通道**（Channel-DNA/Membrane/
  PanCK…，是分割和归一化的参照，不是生物学信号）。三类必须分开，否则同型
  对照会被当成一个「marker」算进构成里。

因此这里只提供三件最基础的能力，不产生任务、不写数据库：

1. ``find_bundle``  识别一个目录里的蛋白导出文件；
2. ``load_bundle``  读成「细胞 × 抗体」的矩阵 + 细胞坐标；
3. ``qc``           技术质量指标（检出率、同型背景、逐 FOV 衰减）。

上层（脚本 / API / 页面）都只调用这三个，保证口径只有一处。
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

# 列名前缀 → 类型。蛋白导出对同型对照的写法各版本不一致（Ms IgG1 / msIgG1 /
# Mouse IgG1），所以用正则而不是精确匹配。
_ISOTYPE_RE = re.compile(r"(?:^|[\s_\-])(ms|rb|rat|mouse|rabbit)\s*igg", re.I)
_ISOTYPE_ALT_RE = re.compile(r"ig[gm]\d?$", re.I)
_CHANNEL_RE = re.compile(r"^channel[\s\-_]", re.I)

EXPR_HINTS = ("proteinexpr", "exprmat")
META_HINTS = ("metadata", "cellstats")
FOV_HINTS = ("fov_positions", "fovpositions")
SPLIT_MANIFEST = "_fov_subset.json"


def _norm(name: str) -> str:
    return str(name).strip().lower()


def read_subset(root: str | Path) -> dict | None:
    """读取 FOV 拆分清单（``_fov_subset.json``）；普通目录返回 None。

    拆分后的子样本目录只保留按 FOV 过滤的 metadata / fov_positions /
    FOVindexing，表达矩阵仍留在父目录里，靠清单里的 parent_dir + fovs 按需过滤。
    """
    p = Path(root) / SPLIT_MANIFEST
    if not p.is_file():
        return None
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


def _norm_fov_series(series: pd.Series) -> pd.Series:
    return (series.astype(str).str.strip()
            .str.replace(r"\.0$", "", regex=True))


def _resolve_subset_expr(root: Path, subset: dict) -> Path | None:
    """Resolve the parent expression matrix referenced by a split manifest."""
    name = str(subset.get("exprmat_file") or "").strip()
    raw_parent = str(subset.get("parent_dir") or "").strip()
    if not name:
        return None
    cands: list[Path] = []
    if raw_parent:
        parent = Path(raw_parent)
        cands.append(parent / name)
        # 数据根整体移动过：子目录与父目录在同一层，按邻居名回退查找
        cands.append(root.parent / parent.name / name)
    for c in cands:
        try:
            if c.is_file():
                return c
        except OSError:
            continue
    return None


def _pick_file(root: Path, hints: tuple[str, ...]) -> Path | None:
    """按关键词挑文件；同一目录里有多个时取最短名（通常就是样本主文件）。"""
    cands = [p for p in root.rglob("*")
             if p.is_file() and any(h in _norm(p.name) for h in hints)]
    if not cands:
        return None
    # 排除明显是别的东西（比如 *_tx_file.csv 里不含关键词，天然被过滤）
    cands.sort(key=lambda p: (len(p.name), str(p)))
    return cands[0]


def find_bundle(root: str | Path) -> dict[str, Path | None]:
    """在一个目录（含子目录）里找蛋白导出的三类文件。"""
    root = Path(root)
    if not root.is_dir():
        raise FileNotFoundError(f"目录不存在：{root}")
    subset = read_subset(root)
    expr = _resolve_subset_expr(root, subset) if subset else None
    if expr is None:
        expr = _pick_file(root, EXPR_HINTS)
    return {
        "expr": expr,
        "meta": _pick_file(root, META_HINTS),
        "fov": _pick_file(root, FOV_HINTS),
        "root": root,
    }


def classify_markers(columns: list[str]) -> dict[str, list[str]]:
    """把检测项分成抗体 / 同型对照 / 成像通道三类。

    这是整个蛋白分析的入口口径：只有 ``analytes`` 参与表达比较与构成统计，
    ``isotypes`` 用来定背景，``channels`` 只做参照（分割、归一化）。
    """
    analytes: list[str] = []
    isotypes: list[str] = []
    channels: list[str] = []
    for c in columns:
        name = str(c).strip()
        if not name:
            continue
        if _CHANNEL_RE.match(name):
            channels.append(name)
        elif _ISOTYPE_RE.search(name) or _ISOTYPE_ALT_RE.search(name):
            isotypes.append(name)
        else:
            analytes.append(name)
    return {"analytes": analytes, "isotypes": isotypes, "channels": channels}


@dataclass
class ProteinBundle:
    """一份蛋白导出的内存表示。"""

    matrix: pd.DataFrame                 # index=cell_key, columns=全部检测项
    cells: pd.DataFrame                  # cell_key, fov, x_local, y_local, area
    markers: dict[str, list[str]] = field(default_factory=dict)
    source: dict[str, str] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)

    @property
    def analytes(self) -> list[str]:
        return self.markers.get("analytes", [])

    @property
    def isotypes(self) -> list[str]:
        return self.markers.get("isotypes", [])

    @property
    def channels(self) -> list[str]:
        return self.markers.get("channels", [])

    @property
    def n_cells(self) -> int:
        return int(len(self.cells))

    @property
    def n_fov(self) -> int:
        return int(self.cells["fov"].nunique()) if "fov" in self.cells else 0


def _read_table(p: Path) -> pd.DataFrame:
    """统一读法：gz / csv 都走 pandas，低内存模式防大表把整机拖住。"""
    return pd.read_csv(p, low_memory=False)


def load_bundle(root: str | Path, max_cells: int = 0) -> ProteinBundle:
    """读一份蛋白导出。

    Args:
        root: 样本目录（可含子目录）。
        max_cells: >0 时按 FOV 均匀抽稀到该数量，用于快速预览。

    Raises:
        FileNotFoundError: 找不到表达矩阵。
        ValueError: 找不到可识别的检测项。
    """
    files = find_bundle(root)
    expr_p, meta_p = files["expr"], files["meta"]
    if expr_p is None:
        raise FileNotFoundError(
            "没有找到蛋白表达矩阵（文件名应含 proteinExpr 或 exprMat）。"
            f"目录：{root}")
    subset = read_subset(root)
    df = _read_table(expr_p)
    if subset:
        wanted = {str(v).strip() for v in (subset.get("fovs") or [])
                  if str(v).strip() not in ("", "None", "nan")}
        wanted = {w[:-2] if w.endswith(".0") and w[:-2].lstrip("-").isdigit() else w
                  for w in wanted}
        if wanted:
            if "fov" not in df.columns:
                raise ValueError(
                    "FOV 拆分清单要求按 FOV 过滤，但蛋白表达矩阵缺少 fov 列："
                    f"{expr_p.name}")
            keep = _norm_fov_series(df["fov"]).isin(wanted)
            df = df.loc[keep].reset_index(drop=True)
    if df.empty:
        if subset:
            raise ValueError(
                f"按 FOV 拆分清单过滤后没有细胞：{expr_p.name}"
                f"（FOVs={subset.get('fovs')}）")
        raise ValueError(f"蛋白表达矩阵是空的：{expr_p.name}")

    key_cols = [c for c in ("fov", "cell_ID", "cell_id", "cell")
                if c in df.columns]
    value_cols = [c for c in df.columns if c not in key_cols]
    markers = classify_markers(value_cols)
    if not markers["analytes"]:
        raise ValueError(
            f"没有识别出任何抗体列（全部列：{value_cols[:12]}…）")

    # 细胞键：优先 (fov, cell_ID) 组合，避免不同 FOV 的 cell_ID 撞号
    if "fov" in df.columns and any(c in df.columns for c in ("cell_ID", "cell_id")):
        cid = "cell_ID" if "cell_ID" in df.columns else "cell_id"
        key = df["fov"].astype(str) + "|" + df[cid].astype(str)
    elif "cell" in df.columns:
        key = df["cell"].astype(str)
    else:
        key = pd.Series([f"r{i}" for i in range(len(df))])
    matrix = df[value_cols].copy()
    matrix.index = pd.Index(key, name="cell_key")

    cells = pd.DataFrame({"cell_key": matrix.index})
    cells["fov"] = df["fov"].to_numpy() if "fov" in df.columns else 0
    if meta_p is not None:
        meta = _read_table(meta_p)
        # metadata 与 exprMat 的细胞号常常**不是同一种写法**：exprMat 用数字
        # cell_ID，metadata 里除了 cell_ID 还有一个字符串 cell_id（c_1_1_1）。
        # 按列名硬取会静默把坐标并成整列 NaN，所以这里按「实际能匹配上多少」
        # 逐个候选试，取重合度最高的那个。
        best = None
        for cand in ("cell_ID", "cell_id", "cell"):
            if cand not in meta.columns:
                continue
            if "fov" in meta.columns:
                key = meta["fov"].astype(str) + "|" + meta[cand].astype(str)
            else:
                key = meta[cand].astype(str)
            hit = int(pd.Index(key).isin(matrix.index).sum())
            if hit and (best is None or hit > best[0]):
                best = (hit, key)
        if best is not None:
            meta = meta.copy()
            meta.index = pd.Index(best[1], name="cell_key")
            keep = [c for c in ("CenterX_local_px", "CenterY_local_px",
                                "x_FOV_px", "y_FOV_px", "Area")
                    if c in meta.columns]
            if keep:
                cells = cells.merge(
                    meta[keep].rename(columns={
                        "CenterX_local_px": "x_local", "CenterY_local_px": "y_local",
                        "x_FOV_px": "x_local", "y_FOV_px": "y_local"}),
                    left_on="cell_key", right_index=True, how="left")
                matched = int(cells["x_local"].notna().sum())
                if matched == 0:
                    warnings.append(
                        "metadata 与表达矩阵的细胞号对不上，坐标未能合并"
                        f"（metadata 列：{list(meta.columns)[:8]}）。"
                        "空间类分析需要坐标，请确认导出是否来自同一次运行。")

    warnings: list[str] = []
    if max_cells and len(cells) > max_cells:
        # 按 FOV 均匀抽：直接 head() 会把细胞集中在少数几张 FOV 上。
        # 注意**不能用 groupby(fov).apply(...)**——pandas 3 的 apply 会丢掉落
        # 分组列，抽完之后 cells 里就没有 fov 了，逐 FOV 统计与空间图静默失效。
        rng = np.random.default_rng(0)
        fovs = cells["fov"].to_numpy()
        picks: list[np.ndarray] = []
        total = len(cells)
        for f in pd.unique(fovs):
            idx = np.flatnonzero(fovs == f)
            n_take = max(1, int(round(max_cells * len(idx) / total)))
            n_take = min(n_take, len(idx))
            picks.append(rng.choice(idx, n_take, replace=False))
        keep = np.sort(np.concatenate(picks))
        cells = cells.iloc[keep].reset_index(drop=True)
        matrix = matrix.iloc[keep]
        warnings.append(f"预览模式：按 FOV 均匀抽稀到 {len(cells)} 个细胞")

    source = {k: (str(v) if v else "") for k, v in files.items()}
    if subset:
        source["split_parent"] = str(subset.get("parent_dir") or "")
        source["split_fovs"] = ",".join(str(x) for x in (subset.get("fovs") or []))
    return ProteinBundle(
        matrix=matrix, cells=cells.reset_index(drop=True), markers=markers,
        source=source, warnings=warnings)


# 区室定义：上皮 / 免疫 / 基质 / 内皮。放在 services 里由脚本共用——
# 之前 niche 与视野分型各写一份，改一个 marker 另一份就悄悄过时了。
COMPARTMENT_MARKERS: dict[str, list[str]] = {
    "Epithelial": ["EpCAM", "PanCK", "KRT8", "KRT18"],
    "Immune": ["CD45", "CD3", "CD4", "CD8", "CD68", "CD14", "CD20",
               "CD163", "CD11b", "CD11c", "CD56"],
    "Stromal": ["Vimentin", "SMA", "Fibronectin", "FAP"],
    "Endothelial": ["CD31", "CD34", "PECAM1"],
}


def assign_compartments(bundle: ProteinBundle, thr_mode: str = "percentile",
                        pos_pct: float = 80.0) -> tuple[np.ndarray, list[str]]:
    """按抗体阳性数把每个细胞分到一个区室。

    规则：每个区室数「阳性 marker 个数」；三个以上 marker 的区室要求 ≥2 个阳性
    （单阳性在逐细胞噪声下太容易翻转，整片组织会变成棋盘），否则 ≥1；
    一个都不满足的进 ``Other``。

    Returns:
        ``(labels, compartments)``，labels 是每个细胞的区室名数组。
    """
    import numpy as _np

    if not bundle.isotypes:
        raise ValueError("没有同型对照列，无法定阳性阈值；区室划分需要它。")
    iso = bundle.matrix[bundle.isotypes].to_numpy(float)
    iso_thr = float(_np.nanpercentile(iso, 99))

    counts: dict[str, _np.ndarray] = {}
    needs: dict[str, int] = {}
    for name, marks in COMPARTMENT_MARKERS.items():
        have = [m for m in marks if m in bundle.matrix.columns]
        if not have:
            counts[name] = _np.full(len(bundle.matrix), -1, dtype=int)
            needs[name] = 1
            continue
        sub = bundle.matrix[have].to_numpy(float)
        if thr_mode == "isotype":
            thr_vec = _np.full(len(have), iso_thr)
        else:
            # 逐抗体高分位：Vimentin/SMA 本来就全片都亮，用绝对阈值会让
            # 每个细胞都算 Stromal 阳性，区室就只剩一类
            thr_vec = _np.nanpercentile(sub, pos_pct, axis=0)
        counts[name] = (sub > thr_vec).sum(axis=1)
        needs[name] = 2 if len(have) >= 3 else 1

    avail = [n for n, v in counts.items() if (v >= 0).any()]
    if not avail:
        raise ValueError("面板里没有任何可用于划分区室的 marker。")
    M = _np.vstack([counts[n] for n in avail]).T
    need = _np.array([needs[n] for n in avail])
    ok = M >= need
    best = _np.argmax(_np.where(ok, M, -1), axis=1)
    lab = _np.array([avail[b] for b in best], dtype=object)
    lab[~ok.any(axis=1)] = "Other"
    return lab, avail


def qc(bundle: ProteinBundle, min_intensity: float = 1.0,
       threshold_percentile: float = 90.0) -> dict[str, Any]:
    """技术质量指标：抗体信号是否高于背景、背景有多高、整片是否衰减。

    口径（踩过两个坑之后定下来的）

    * **不能按细胞做全抗体归一化**。这批抗体的量级差 2–3 个数量级
      （Vimentin/SMA 中位两三百，CD3/HLA-DR 只有几），除以「该细胞全部抗体的
      中位数」会把暗的免疫 marker 一起压到背景以下，实测会把 CD3/CD45 判死。
    * **不能拿同型对照的绝对分位数当唯一门槛**。同型对照的 p99 是「最亮的
      1% 非特异结合」，比很多真实弱信号还高，按它筛只剩个位数抗体「可用」。

    因此改成**逐抗体 SNR**：拿该抗体的 p95 与同型对照的分布比，看它的亮尾
    比背景亮尾高多少倍——

        snr = (p95_marker − median_isotype) / (p90_isotype − median_isotype)

    snr ≥ 1.5 视为有明确信号；1.0–1.5 为边缘；< 1.0 时**不下结论**，只标注
    「亮尾不高于同型对照」，因为那既可能是该切片真的阴性（例如健康对照里
    T 细胞很少），也可能是该抗体在这版 panel 里偏弱，必须有阳性对照才能分开。

    ``frac_detected`` 用同型对照的 p{threshold_percentile} 作逐细胞门槛，
    回答「有多少比例的细胞明确高于背景」。
    """
    a = bundle.analytes
    iso = bundle.isotypes
    mat = bundle.matrix[a].to_numpy(dtype=float)
    n_cells = int(mat.shape[0])
    warnings = list(bundle.warnings)

    pct = float(min(max(threshold_percentile, 50.0), 99.9))
    if iso:
        iso_mat = bundle.matrix[iso].to_numpy(dtype=float)
        iso_med = float(np.nanmedian(iso_mat))
        iso_ref = float(np.nanpercentile(iso_mat, pct))
        spread = max(iso_ref - iso_med, 1e-6)
    else:
        iso_med = float(np.nanmedian(mat))
        iso_ref = float(np.nanpercentile(mat, pct))
        spread = max(iso_ref - iso_med, 1e-6)
        warnings.append(
            "该导出没有同型对照列，背景用全部抗体的中位数/p"
            f"{pct:g} 近似，检出率只能作相对比较。")

    per_marker = []
    for i, name in enumerate(a):
        col = mat[:, i]
        p95 = float(np.nanpercentile(col, 95))
        snr = (p95 - iso_med) / spread
        frac = float(np.nanmean(col > iso_ref))
        if snr >= 1.5 and frac >= 0.03:
            tier = "strong"
        elif snr >= 1.0:
            tier = "marginal"
        else:
            tier = "undetected"
        per_marker.append({
            "marker": name,
            "median_raw": round(float(np.nanmedian(col)), 3),
            "p95_raw": round(p95, 3),
            "snr": round(snr, 2),
            "frac_detected": round(frac, 4),
            "tier": tier,
            "below_background": tier == "undetected",
        })
    per_marker.sort(key=lambda r: r["snr"], reverse=True)

    # 逐 FOV：原始信号总量（衰减是光学/组织层面的，不该被归一化抹掉）
    fov_rows = []
    if "fov" in bundle.cells:
        fov = bundle.cells["fov"].to_numpy()
        per_cell_total = np.nansum(mat, axis=1)
        for f in pd.unique(fov):
            sel = fov == f
            fov_rows.append({
                "fov": str(f),
                "n_cells": int(sel.sum()),
                "median_total": round(float(np.nanmedian(per_cell_total[sel])), 2),
            })
        fov_rows.sort(key=lambda r: r["median_total"])
    med_totals = np.array([r["median_total"] for r in fov_rows], dtype=float)
    decay: dict[str, Any] = {}
    if med_totals.size >= 4:
        worst = float(np.nanmin(med_totals))
        typical = float(np.nanmedian(med_totals))
        decay = {
            "median_total": round(typical, 2),
            "min_total": round(worst, 2),
            "ratio_worst": round(worst / typical, 3) if typical else None,
            "n_low_fov": int((med_totals < typical * 0.5).sum()),
        }
        # 两段分布：排序后最大的相邻跳变若超过 1.8 倍、且两侧都占 ≥10%，
        # 说明这不是「少数坏视野」，而是两组来源不同的视野（两个切片/区域、
        # 扫描批次不同、组织折叠）。这种情况必须报出来——它会让跨 FOV 的
        # 比例类结论整体偏移，而且用户往往看不出来。
        srt = np.sort(med_totals)
        ratios = srt[1:] / np.maximum(srt[:-1], 1e-6)
        k = int(np.argmax(ratios))
        if len(srt) >= 10 and ratios[k] >= 1.8:
            n_low = k + 1
            n_high = len(srt) - n_low
            if n_low >= max(3, int(0.1 * len(srt))) and n_high >= max(3, int(0.1 * len(srt))):
                decay["two_population"] = {
                    "low_median": round(float(np.median(srt[:n_low])), 2),
                    "high_median": round(float(np.median(srt[n_low:])), 2),
                    "n_low": int(n_low),
                    "n_high": int(n_high),
                    "ratio": round(float(ratios[k]), 2),
                }
                warnings.append(
                    f"逐 FOV 信号呈两段：{n_low} 个视野约 "
                    f"{decay['two_population']['low_median']:.0f}、其余 {n_high} 个约 "
                    f"{decay['two_population']['high_median']:.0f}（相差 "
                    f"{ratios[k]:.1f} 倍）。通常是两个切片/区域拼在一起或扫描批次"
                    "不同，比较不同区域的阳性比例前要先按视野校正。")

    strong = [r for r in per_marker if r["tier"] == "strong"]
    marginal = [r for r in per_marker if r["tier"] == "marginal"]
    undetected = [r for r in per_marker if r["tier"] == "undetected"]
    if undetected:
        warnings.append(
            f"{len(undetected)} 个抗体的亮尾不高于同型对照的 p{pct:g}：既可能是"
            "该切片在这些谱系上确实阴性（如健康对照里免疫细胞少），也可能是"
            "该抗体在这版 panel 里偏弱。要分开这两种情况需要同一 panel 的"
            "阳性对照样本。")
    return {
        "synthetic": False,
        "n_cells": n_cells,
        "n_fov": bundle.n_fov,
        "n_analytes": len(a),
        "n_isotypes": len(iso),
        "n_channels": len(bundle.channels),
        "normalization": "none (per-antibody SNR against isotypes)",
        "background": {
            "method": f"per-antibody SNR vs isotype p{pct:g}",
            "threshold_percentile": pct,
            "isotype_median": round(iso_med, 3),
            "isotype_reference": round(iso_ref, 3),
            "spread": round(spread, 3),
        },
        "n_usable": len(strong),
        "n_marginal": len(marginal),
        "n_below_background": len(undetected),
        "below_background": [r["marker"] for r in undetected],
        "median_detection_rate": round(
            float(np.mean([r["frac_detected"] for r in per_marker])), 4
        ) if per_marker else 0.0,
        "markers": per_marker,
        "fov": {"rows": fov_rows[:200], "decay": decay},
        "warnings": warnings,
    }


def write_outputs(bundle: ProteinBundle, summary: dict[str, Any],
                  out_dir: str | Path) -> dict[str, Path]:
    """落盘：逐抗体表 + 逐 FOV 表 + 汇总 JSON。"""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    files: dict[str, Path] = {}

    m = pd.DataFrame(summary.get("markers") or [])
    if not m.empty:
        p = out / "protein_markers.csv"
        m.to_csv(p, index=False)
        files["markers"] = p

    rows = (summary.get("fov") or {}).get("rows") or []
    if rows:
        p = out / "protein_fov.csv"
        pd.DataFrame(rows).to_csv(p, index=False)
        files["fov"] = p

    import json
    p = out / "protein_summary.json"
    p.write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                 encoding="utf-8")
    files["summary"] = p
    return files


# 抗体 → 谱系签名。只用来给**无监督簇**起名，不参与聚类本身：聚类永远用
# 全部抗体，签名表只回答「这个簇最像什么」，并且允许判不出来（Unresolved）。
# 名字按面板里的实际写法，缺的会自动跳过（不同版本 panel 的列不完全一样）。
# 签名里同时收录人/鼠两套抗体名：蛋白 panel 分 Human IO（64-plex）与 Mouse
# （68-plex），同一谱系在两套里的抗体名常常不同（B220 vs CD20、F4/80 vs CD68、
# Ly6G 只在鼠 panel）。用「面板里存在哪个就用哪个」，比按物种切换两套表更稳
# ——物种字段人填错、目录名不带线索的情况都出现过。
MARKER_SETS: dict[str, list[str]] = {
    "T cell": ["CD3", "CD4", "CD8", "CD90.2", "CD5"],
    "Treg": ["FOXP3", "CD4", "CD25"],
    "B cell": ["CD20", "CD19", "IgD", "B220", "CD45R"],
    "Plasma": ["CD138", "CD38"],
    "Myeloid": ["CD68", "CD14", "CD163", "CD11b", "CD11c", "F4/80", "CD64"],
    "Neutrophil": ["Ly6G", "MPO"],
    "NK": ["CD56", "GZMB", "GZMA", "NK1.1", "NKp46"],
    "Epithelial": ["EpCAM"],
    "Tumor": ["B7-H3", "Her2", "EGFR", "pan-RAS"],
    "Stromal": ["SMA", "Vimentin", "Fibronectin"],
    "Adipocyte": ["FABP4"],
    "Endothelial": ["CD31", "CD34", "PECAM1"],
    "Proliferating": ["Ki-67"],
}


def normalize(bundle: ProteinBundle, method: str = "clr",
              pseudo: float = 1.0) -> pd.DataFrame:
    """把强度矩阵归一化成可聚类的数值。

    * ``clr``：单细胞蛋白数据的常规做法（CITE-seq 一路沿用）。先
      ``log1p(x/pseudo)`` 压掉量级差异，再**逐细胞**减去全部抗体的均值
      ——这一步去掉「这个细胞整体偏亮」（厚度、聚焦、曝光）的影响，同时
      保留「细胞内部哪个抗体相对高」的信息——这正是分型要的信号。
    * ``arcsinh``：逐抗体按 p95 缩放后取 arcsinh。**成像蛋白的首选**：
      逐抗体缩放让不同抗体之间可比，不会被 Vimentin/SMA 这类超亮抗体压平。
      CLR 在动态范围跨 2–3 个数量级的 panel 上会把免疫 marker 压到 0 附近，
      实测会导致 Myeloid/T/NK 全部无法命名。

    Returns:
        与 ``bundle.matrix`` 同形状的 DataFrame（行=细胞，列=抗体）。
    """
    a = bundle.analytes
    x = bundle.matrix[a].to_numpy(dtype=float)
    if method == "clr":
        y = np.log1p(x / max(pseudo, 1e-6))
        y = y - np.nanmean(y, axis=1, keepdims=True)
    elif method == "arcsinh":
        scale = np.nanpercentile(x, 95, axis=0)
        scale = np.where(scale > 0, scale, 1.0)
        y = np.arcsinh(x / scale)
    else:
        raise ValueError(f"未知归一化方法：{method}")
    return pd.DataFrame(y, index=bundle.matrix.index, columns=a)


def _umap_numba_compat() -> None:
    """umap 0.6 的 numba 核要求 C 连续数组，pynndescent 给的是切片视图。

    分析脚本（``cosmx_p1_pipeline`` / ``cosmx_integration`` / ``cosmx_stability_grid``）
    各自贴过这段补丁，但平台侧兜底聚类（本文件的 ``cluster()``）没有——Linux 上
    于是直接死在 ``umap.umap_.fuzzy_simplicial_set -> compute_membership_strengths``
    的 numba dispatcher 里。这里补一次，重复调用无副作用。
    """
    if getattr(_umap_numba_compat, "_done", False):
        return
    try:
        import numpy as _np
        import umap.umap_ as _uu
    except Exception:  # noqa: BLE001 - 没装 umap 时不需要补
        return
    _orig = _uu.compute_membership_strengths

    def _patched(rows, cols, vals, dists, *a, **k):
        return _orig(_np.ascontiguousarray(rows),
                     _np.ascontiguousarray(cols),
                     _np.ascontiguousarray(vals, dtype=_np.float32),
                     _np.ascontiguousarray(dists, dtype=_np.float32), *a, **k)

    _uu.compute_membership_strengths = _patched
    _umap_numba_compat._done = True  # type: ignore[attr-defined]


def _sparse_getnnz_shim() -> None:
    """给 scipy 的稀疏**数组**补 ``getnnz``，兼容 scanpy 1.11 的内部调用。

    scipy 1.14 起 ``kneighbors_graph`` 这类调用返回 ``csr_array``（新的稀疏数组
    类型），它没有 ``spmatrix.getnnz``；而 scanpy 1.11 的
    ``_get_indices_distances_from_sparse_matrix`` 仍按矩阵调用
    ``d.getnnz(axis=1)``，于是抛
    ``AttributeError: 'csr_array' object has no attribute 'getnnz'``——
    Python 3.11 上 pip 只能装到 scanpy 1.11，这个组合正好撞上。

    只在缺失时补，补的是 scipy 自己的私有实现 ``_getnnz``（签名与矩阵版一致）；
    升到 scanpy 1.13（Python 3.12）后这段不会生效。
    """
    try:
        import scipy.sparse as sp
    except Exception:  # noqa: BLE001 - 没装 scipy 就不需要兼容
        return
    for cls in (getattr(sp, "csr_array", None), getattr(sp, "csc_array", None)):
        if cls is None or hasattr(cls, "getnnz"):
            continue
        impl = getattr(cls, "_getnnz", None)
        if impl is not None:
            cls.getnnz = impl  # type: ignore[attr-defined]


def cluster(norm: pd.DataFrame, resolution: float = 1.0, n_pcs: int = 20,
            n_neighbors: int = 15, seed: int = 0) -> dict[str, Any]:
    """在蛋白空间里聚类（PCA → 邻居图 → Leiden）+ UMAP。

    蛋白只有几十维，PCA 到 20 维足够；Leiden 的 ``resolution`` 决定簇的粗细，
    与 RNA 侧同名参数含义一致，便于用户对照。

    Returns:
        ``{clusters: Series, umap: DataFrame, n_clusters: int, pca_var: float}``
    """
    import anndata as ad
    import scanpy as sc

    x = norm.copy()
    # 逐抗体的 z：不同抗体的动态范围差 2–3 个数量级，不逐列标准化会被
    # Vimentin/SMA 这类超亮抗体主导整个距离
    x = (x - x.mean()) / x.std(ddof=0).replace(0, 1)
    a = ad.AnnData(x.to_numpy(dtype="float32"))
    a.obs_names = x.index.astype(str)
    a.var_names = x.columns.astype(str)

    sc.tl.pca(a, n_comps=min(n_pcs, max(2, min(a.shape) - 1)),
              svd_solver="arpack", random_state=seed)
    _sparse_getnnz_shim()
    # 补丁要在 neighbors 之前打：scanpy 建连通图时就会调 umap 的
    # fuzzy_simplicial_set -> compute_membership_strengths，晚一步照样崩
    _umap_numba_compat()
    sc.pp.neighbors(a, n_neighbors=min(n_neighbors, max(3, a.n_obs - 1)),
                    use_rep="X_pca", random_state=seed)
    sc.tl.leiden(a, resolution=resolution, key_added="cluster",
                 flavor="igraph", n_iterations=2, directed=False,
                 random_state=seed)
    _umap_numba_compat()
    try:
        sc.tl.umap(a, random_state=seed)
    except Exception:  # noqa: BLE001 - UMAP 只是可视化，失败不该让聚类整步作废
        # 退化到前两个主成分：形状对、坐标不是 UMAP，但聚类结果照常可用
        a.obsm["X_umap"] = a.obsm["X_pca"][:, :2].copy()

    clusters = pd.Series(a.obs["cluster"].astype(str).to_numpy(), index=x.index)
    umap = pd.DataFrame(a.obsm["X_umap"], index=x.index, columns=["umap1", "umap2"])
    var = float(np.nansum(a.uns["pca"]["variance_ratio"]))
    return {
        "clusters": clusters,
        "umap": umap,
        "n_clusters": int(clusters.nunique()),
        "pca_var": round(var, 4),
    }


def phenotype(norm: pd.DataFrame, clusters: pd.Series,
              min_score: float = 0.3, min_margin: float = 0.15,
              min_abs_score: float = 0.2) -> dict[str, Any]:
    """给无监督簇起名：签名打分的 argmax + 边距。

    **两个分数一起用，缺哪个都不行：**

    * ``score``（z 分数，逐 marker 标准化后按签名取均值）决定**这个簇最像谁**
      ——只有标准化之后，Vimentin/SMA 这类超亮抗体才不会把签名比较压平。
    * ``score_abs``（同一签名在 CLR 单位上的均值）决定**它够不够格**
      ——CLR 是逐细胞中心化的，一个「哪里都不高」的簇在所有签名上 z 可能仍
      排到第一（因为别人更低），但它的 CLR 均值会是 0 附近，必须被挡掉。

    实测两种单用都会出错：只用 CLR，Vimentin 主导导致 3 万个细胞全判成
    Stromal；只用 z，完全没信号的簇也会被安上一个名字。

    Args:
        norm: ``normalize()`` 的输出（已归一化）。
        clusters: 与 ``norm`` 同索引的簇标签。
        min_score: z 分数下限（0.3 ≈ 比全体平均高 0.3 个标准差）。
        min_margin: 第一名与第二名的最小差距。
        min_abs_score: CLR 均值下限，挡掉「哪都不高」的簇。

    Returns:
        ``{clusters: [...], n_labelled, unassigned_frac, params}``
    """
    present = set(norm.columns)
    z = (norm - norm.mean()) / norm.std(ddof=0).replace(0, 1)
    rows: list[dict[str, Any]] = []
    for cid, idx in clusters.groupby(clusters).groups.items():
        sz, sa = z.loc[idx], norm.loc[idx]
        scores: dict[str, float] = {}
        abs_scores: dict[str, float] = {}
        used: dict[str, list[str]] = {}
        for label, marks in MARKER_SETS.items():
            avail = [m for m in marks if m in present]
            if not avail:
                continue
            scores[label] = round(float(sz[avail].mean(axis=0).mean()), 3)
            abs_scores[label] = round(float(sa[avail].mean(axis=0).mean()), 3)
            used[label] = avail
        if not scores:
            rows.append({"cluster": str(cid), "n_cells": int(len(idx)),
                         "label": "Unresolved", "top": None, "score": None,
                         "score_abs": None, "rival": None, "margin": None,
                         "markers": []})
            continue
        ranked = sorted(scores.items(), key=lambda kv: kv[1], reverse=True)
        best, best_s = ranked[0]
        rival, rival_s = ranked[1] if len(ranked) > 1 else ("", -np.inf)
        margin = best_s - rival_s
        ok = (best_s >= min_score and margin >= min_margin
              and abs_scores.get(best, 0.0) >= min_abs_score)
        rows.append({
            "cluster": str(cid),
            "n_cells": int(len(idx)),
            "label": best if ok else "Unresolved",
            "top": best,
            "score": best_s,
            "score_abs": abs_scores.get(best),
            "rival": rival,
            "margin": round(float(margin), 3),
            "markers": used.get(best, []),
            "scores": scores,
        })
    rows.sort(key=lambda r: r["n_cells"], reverse=True)
    n_un = sum(r["n_cells"] for r in rows if r["label"] == "Unresolved")
    total = sum(r["n_cells"] for r in rows)
    return {
        "clusters": rows,
        "n_labelled": sum(1 for r in rows if r["label"] != "Unresolved"),
        "unassigned_frac": round(n_un / total, 4) if total else 0.0,
        "params": {"min_score": min_score, "min_margin": min_margin,
                   "min_abs_score": min_abs_score},
    }
