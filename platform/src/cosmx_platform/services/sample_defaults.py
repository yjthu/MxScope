"""Sample-driven default reference for the workbench parameter panel.

The workbench form used to show one global set of defaults regardless of which
sample was ticked.  Panel, species and tissue are known from the sample
registry (panel is inferred at scan time, tissue/organism are inferred or
edited there); this module turns them into a transparent "default reference"
shown next to the sample selector and into the few numeric defaults that can
safely follow the panel:

* ``qc.min_counts`` / ``integration.min_counts``: the conservative (upper)
  value of the official CosMx analysis-example reference band for the panel
  class (1K 20–50, 6K 50–100, WTx 100–200).  These bands are example starting
  points, not mandatory compliance limits; the same example quotes the share
  of cells filtered by the low-count cutoff as <=5% (lenient) / <=10%
  (conservative) while later area, segmentation and FOV QC steps still run.
* ``annotate.organism`` / ``transfer.model`` stay ``auto``: organism is read
  from the gene symbols and the reference atlas is matched at run time by
  tissue + species.  The resolved atlas is shown here as a reference only.

Absolute thresholds are panel reference starting points, not a claim that one
value fits every sample or is biologically optimal: the card tells the user to
check the actual filtered share.  Mixed-panel / mixed-species selections get
no automatic threshold.
"""
from __future__ import annotations

import importlib.util
import re
from functools import lru_cache
from pathlib import Path
from typing import Any

from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.services import atlases
from cosmx_platform.services.panel_profile import classify

# Official CosMx analysis-example reference bands (lenient–conservative counts)
# per panel class.  Reference starting points only — not hard compliance limits.
_BANDS: dict[str, tuple[float, float, str, int | None]] = {
    "1k": (20.0, 50.0, "1K", None),
    "mid": (50.0, 100.0, "6K", None),
    "wtx": (100.0, 200.0, "WTx", 256),
}
# Suggested default = the conservative end of the example band.  For WTx the
# example band ends at 200; the Bruker pass-rate note (>=256) is returned as
# floor_counts so the UI can mention it without silently overriding the band.
_SUGGEST = {"1k": 50, "mid": 100, "wtx": 200}
# Official analysis example: share of cells removed by the low-count filter
# (lenient / conservative).  Not a hard redline and not the final removal after
# later area / segmentation / FOV QC checks.
_COUNT_FILTER_REF = {"lenient_pct": 5, "conservative_pct": 10}


def _panel_n_genes(raw: str) -> int | None:
    s = str(raw or "").strip().lower()
    if not s:
        return None
    m = re.search(r"custom\(\s*(\d+)\s*\)", s)
    if m:
        try:
            return int(m.group(1))
        except ValueError:
            return None
    if any(k in s for k in ("wtx", "wta", "whole", "transcriptome")):
        return 19000
    if "6k" in s or "6000" in s:
        return 6000
    if "1k" in s or "1000" in s or "universal" in s:
        return 1000
    m = re.search(r"(\d{3,})", s)
    if m:
        try:
            return int(m.group(1))
        except ValueError:
            return None
    return None


def _panel_class(raw: str) -> str | None:
    n = _panel_n_genes(raw)
    if n is None:
        return None
    cls = classify(n)
    return str(cls["key"]) if cls else None


@lru_cache(maxsize=1)
def _tissue_markers() -> Any:
    """Load the analysis-side marker table without putting it on sys.path."""
    p = Path(__file__).resolve().parents[4] / "code" / "tissue_markers.py"
    if not p.is_file():
        return None
    try:
        spec = importlib.util.spec_from_file_location("_mxscope_tissue_markers", p)
        if spec is None or spec.loader is None:
            return None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    except Exception:  # noqa: BLE001 - reference card must never block submit
        return None


def _marker_info(organism: str, tissue: str) -> dict[str, Any]:
    """Which built-in marker set applies to this species + tissue."""
    out: dict[str, Any] = {
        "species": organism, "tissue": tissue, "mode": "merge", "custom": "",
        "lineages": [], "n_lineages": 0, "tissue_lineages": [],
        "subtypes": {}, "n_subtypes": 0,
    }
    if organism not in ("human", "mouse"):
        return out
    tm = _tissue_markers()
    if tm is None:
        return out
    try:
        lineages = tm.lineages_for(organism, tissue or "")
        parents = list(lineages.keys())
        tissue_extra = list(tm.tissue_lineages(tissue)) if tissue else []
        panel = tm.panel_for(tissue, organism, lineages) if tissue else {}
        subtypes = {str(k): sorted(v.keys()) for k, v in panel.items() if v}
    except Exception:  # noqa: BLE001
        return out
    out.update({
        "lineages": parents, "n_lineages": len(parents), "tissue_lineages": tissue_extra,
        "subtypes": subtypes, "n_subtypes": sum(len(v) for v in subtypes.values()),
    })
    return out


def _notes(cls_key: str | None, mixed_panel: bool, mixed_org: bool,
           atlas: dict[str, Any] | None, organism: str, tissue: str,
           marker: dict[str, Any] | None) -> tuple[list[str], list[str]]:
    zh: list[str] = []
    en: list[str] = []
    if cls_key == "1k":
        zh.append("1K 面板：官方分析示例低计数过滤参考带 20（宽松）–50（保守）counts，系统取保守值 min_counts=50。示例中低计数过滤细胞占比参考为宽松 ≤5%、保守 ≤10%（非硬性上限，之后还有面积/分割/FOV 质控）；请跑完后核对该占比与下游结果。")
        en.append("1K panel: official analysis-example low-count reference band 20 (lenient)–50 (conservative) counts; the conservative value min_counts=50 is used. Example share of cells filtered by the low-count cutoff: <=5% (lenient) / <=10% (conservative), not a hard limit and before later area/segmentation/FOV QC; check the actual share and downstream results after the run.")
    elif cls_key == "mid":
        zh.append("6K 面板：官方分析示例低计数过滤参考带 50（宽松）–100（保守）counts，系统取保守值 min_counts=100。示例中低计数过滤细胞占比参考为宽松 ≤5%、保守 ≤10%（非硬性上限，之后还有面积/分割/FOV 质控）；请跑完后核对该占比与下游结果。")
        en.append("6K panel: official analysis-example low-count reference band 50 (lenient)–100 (conservative) counts; the conservative value min_counts=100 is used. Example share of cells filtered by the low-count cutoff: <=5% (lenient) / <=10% (conservative), not a hard limit and before later area/segmentation/FOV QC; check the actual share and downstream results after the run.")
    elif cls_key == "wtx":
        zh.append("WTx 面板：官方分析示例低计数过滤参考带 100（宽松）–200（保守）counts（系统取 200）；官方 WTx 质量处理指南还按数据分布同时设置 counts 与 detected genes 上下限，低计数过滤细胞占比示例为宽松 ≤5%、保守 ≤10%（非硬性上限，后续还有面积/分割/FOV 质控）。Bruker 公开口径 counts≥256（通过率 96%），如需更严可手动改为 256。")
        en.append("WTx panel: official analysis-example low-count reference band 100 (lenient)–200 (conservative) counts (200 is used here); the official WTx quality guide also sets RNA count and detected-gene bounds from the data distribution, and quotes <=5% (lenient) / <=10% (conservative) of cells for the low-count filter (not a hard limit; later area/segmentation/FOV QC still runs). Bruker's public criterion is counts>=256 (96% pass rate) if a stricter cutoff is desired.")
    if mixed_panel:
        zh.append("所选样本的 panel 不一致，未自动套用单一 min_counts；请按各样本分别确认阈值或分批运行。")
        en.append("The selected samples have different panels, so no single min_counts was applied; confirm thresholds per sample or run them separately.")
    if mixed_org:
        zh.append("所选样本物种不一致：多样本整合不支持跨物种，请分任务分析。")
        en.append("The selected samples have different organisms; multi-sample integration does not support cross-species runs.")
    if cls_key or mixed_panel:
        zh.append("1K 面板自动按全基因降维（n_hvg 不裁剪）；6K/WTx 使用 n_hvg=2000。稳定性网格留空时会按报告实际工作点自动派生。")
        en.append("1K panels use all genes for PCA (n_hvg does not trim); 6K/WTx use n_hvg=2000. Empty stability grids are derived from the run's actual working point.")
    if not organism:
        zh.append("样本未登记物种：运行时会按基因符号大小写自动判定人/鼠并选择对应 marker 表；建议在样本列表点「编辑」补全物种。")
        en.append("Organism is not registered: human/mouse is detected from gene-symbol case at run time and selects the marker table; consider filling organism via Edit sample.")
    if marker and marker.get("n_lineages"):
        extra = ("、".join(marker.get("tissue_lineages") or []) if marker.get("tissue_lineages") else "")
        if marker.get("n_subtypes"):
            zh.append(f"marker 默认：{organism} 内置表（合并模式），共 {marker['n_lineages']} 个父谱系"
                      + (f"（含组织补充：{extra}）" if extra else "")
                      + f"，并启用 {marker['n_subtypes']} 个组织特异亚型；未使用自定义 marker。")
            en.append(f"Default markers: built-in {organism} table (merge mode), {marker['n_lineages']} parent lineages"
                      + (f" (tissue additions: {extra})" if extra else "")
                      + f" with {marker['n_subtypes']} tissue-specific subtypes; no custom markers.")
        else:
            zh.append(f"marker 默认：{organism} 通用内置表（{marker['n_lineages']} 个父谱系；未登记组织，不启用组织特异亚型）。")
            en.append(f"Default markers: built-in {organism} generic table ({marker['n_lineages']} parent lineages; no tissue registered, tissue-specific subtypes off).")
    if atlas:
        models = " + ".join(atlas.get("models") or [])
        dl = atlas.get("models_downloaded") or {}
        miss = [m for m, ok in dl.items() if ok is False]
        zh.append(f"参考转移默认：自动匹配 {models}（{atlas.get('level_label') or '按组织+物种匹配'}）"
                  + (f"；本地尚未缓存：{', '.join(miss)}，运行前会按需下载" if miss else "；本地已缓存"))
        en.append(f"Reference transfer default: auto-matched {models} ({atlas.get('level_label_en') or 'tissue + species'})"
                  + (f"; not cached locally yet: {', '.join(miss)}" if miss else "; cached locally"))
    elif not tissue:
        zh.append("样本未登记组织：参考转移无法按组织匹配（默认会跳过并写明原因），marker 只用通用表；建议在样本列表点编辑补全 tissue。")
        en.append("Tissue is not registered: reference transfer cannot match an atlas (it will be skipped with a reason) and markers use the generic table; fill tissue via Edit sample.")
    elif mixed_org:
        zh.append("所选样本物种不一致：参考转移各自按样本匹配，但多样本整合不支持跨物种。")
        en.append("Selected samples differ in organism: transfer matches each sample separately, while cross-species integration is not supported.")
    return zh, en


def suggest_defaults(dataset_ids: list[str], repo: SqliteRepo) -> dict[str, Any]:
    """Build the sample-matched default reference for the selected samples.

    Raises:
        ValueError: when no selected sample is registered.
    """
    ids = [str(x) for x in dataset_ids if str(x)]
    rows = {str(r.get("sample_id")): r for r in repo.all_samples()}
    picked = [rows[i] for i in ids if i in rows]
    if not picked:
        raise ValueError("所选样本未登记，无法生成默认参考")

    raw_panels = [str(r.get("panel") or "").strip() for r in picked]
    classes = [_panel_class(p) for p in raw_panels]
    unique_nonempty = {c for c in classes if c}
    mixed_panel = len(unique_nonempty) > 1 or (any(c is None for c in classes) and len(classes) > 1)
    cls_key = next(iter(unique_nonempty)) if len(unique_nonempty) == 1 and not any(c is None for c in classes) else None

    orgs = [str(r.get("organism") or "").strip().lower() for r in picked]
    org_set = {o for o in orgs if o}
    mixed_org = len(org_set) > 1
    organism = next(iter(org_set)) if len(org_set) == 1 and all(orgs) else ""

    tissues = [str(r.get("tissue") or "").strip() for r in picked]
    tis_set = {t for t in tissues if t}
    mixed_tissue = len(tis_set) > 1 or (any(not t for t in tissues) and len(tissues) > 1)
    tissue = next(iter(tis_set)) if len(tis_set) == 1 and all(tissues) else ""

    atlas: dict[str, Any] | None = None
    if organism and tissue and not mixed_tissue and not mixed_org:
        try:
            res = atlases.resolve_for_config({}, tissue, organism)
        except Exception:  # noqa: BLE001 - reference display must never block submit
            res = None
        if isinstance(res, dict) and res.get("models"):
            atlas = {
                "model": res.get("model") or "",
                "models": list(res.get("models") or []),
                "reason": res.get("reason") or "",
                "reason_en": res.get("reason_en") or "",
                "level_label": res.get("level_label") or "",
                "level_label_en": res.get("level_label_en") or "",
                "note": res.get("note") or "",
                "models_downloaded": dict(res.get("models_downloaded") or {}),
                "evidence_ok": res.get("evidence_ok"),
            }

    marker: dict[str, Any] | None = None
    if not mixed_org and (not mixed_tissue):
        marker = _marker_info(organism, tissue)
        marker["mixed"] = False
    else:
        marker = _marker_info("", "")
        marker["mixed"] = True

    qc_band = None
    suggested: dict[str, Any] = {}
    if cls_key and not mixed_panel:
        lo, hi, label, floor = _BANDS[cls_key]
        mc = _SUGGEST[cls_key]
        qc_band = {"class": cls_key, "label": label, "lo": lo, "hi": hi,
                   "cap_pct": _COUNT_FILTER_REF["conservative_pct"],
                   "cap_pct_lenient": _COUNT_FILTER_REF["lenient_pct"],
                   "floor_counts": floor, "suggested_min_counts": mc}
        suggested = {"qc.min_counts": mc, "integration.min_counts": mc}

    zh, en = _notes(cls_key, mixed_panel, mixed_org, atlas, organism, tissue, marker)
    return {
        "dataset_ids": ids,
        "panel": {
            "raw": raw_panels[0] if raw_panels else "",
            "class": cls_key,
            "label": _BANDS[cls_key][2] if cls_key else "",
            "mixed": bool(mixed_panel),
            "per_sample": {str(r.get("sample_id")): str(r.get("panel") or "")
                           for r in picked},
        },
        "organism": {"value": organism, "mixed": mixed_org},
        "tissue": {"value": tissue, "mixed": bool(mixed_tissue)},
        "atlas": atlas,
        "marker": marker,
        "qc_band": qc_band,
        "suggested": suggested,
        "notes": zh,
        "notes_en": en,
    }
