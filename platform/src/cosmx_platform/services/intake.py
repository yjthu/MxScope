"""接入契约（`ingest/manifest.json`）的读取与展示。

manifest 由远程的 `code/cosmx_intake.py` 在 ingest 阶段写出：它记录这个目录
来自哪个平台、panel 多大、有多少 FOV、有没有细胞边界，以及各字段该从哪个
文件映射到 canonical 布局。

平台只在报告里展示其中事实字段——不做判断、不改结论；真正决定能不能跑的是
`blocking`，它在 ingest 阶段就已经拦过一次了。
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

MANIFEST = Path("ingest") / "manifest.json"


def load(run_dir: str | Path) -> dict[str, Any]:
    """读 run 目录里的 manifest；没有（老任务）就返回空字典。"""
    p = Path(run_dir) / MANIFEST
    if not p.is_file():
        return {}
    try:
        d = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return d if isinstance(d, dict) else {}


def view(manifest: dict[str, Any]) -> dict[str, Any]:
    """压成模板直接可用的几个字段（缺失的字段不猜，留空）。"""
    if not manifest:
        return {}
    panel = manifest.get("panel") or {}
    spatial = manifest.get("spatial") or {}
    vendor = str(manifest.get("vendor") or "")
    label = {"cosmx": "CosMx SMI", "cosmx_partial": "CosMx SMI（三件套不全）",
             "xenium": "10x Xenium", "h5ad": "AnnData"}.get(
                 vendor, str(manifest.get("vendor_label") or vendor or "未识别"))
    return {
        "vendor": vendor,
        "vendor_label": label,
        "n_genes": panel.get("n_genes"),
        "n_controls": panel.get("n_controls"),
        "chemistry": panel.get("chemistry") or "",
        "n_fov": spatial.get("n_fov"),
        # 模板直接展示，单位写成 µ 更符合生物学写法（脚本侧仍是纯 ASCII 的 "um"）
        "coordinate_unit": str(spatial.get("coordinate_unit") or "").replace("um", "µm"),
        "has_boundaries": spatial.get("has_cell_boundaries"),
        "runnable": manifest.get("runnable"),
        "blocking": manifest.get("blocking") or [],
        "notes": manifest.get("notes") or [],
    }



def panel_threshold_hint(manifest: dict[str, Any],
                         thresholds: dict[str, Any] | None = None) -> str:
    """大 panel 的 min_counts 低于官方分析示例宽松参考时提示一句。

    官方分析示例（CosMx 1K/6K/WTx）的低计数过滤参考带：20–50 / 50–100 /
    100–200 counts；同一示例给出的低计数过滤细胞占比参考是宽松 ≤5%、保守
    ≤10%，并非强制红线，之后还有面积、分割和 FOV 质控。因此这里只在阈值
    低于该 panel 的宽松下界（6K <50、WTx <100）时提醒，不把保守参考值当硬性
    要求；大 panel 沿用更低阈值会保留更多低质量细胞，提示按分布复核。
    """
    panel = (manifest or {}).get("panel") or {}
    n_genes = int(panel.get("n_genes") or 0)
    if n_genes < 5000 or not thresholds:
        return ""
    try:
        mc = float(thresholds.get("min_counts"))
    except (TypeError, ValueError):
        return ""
    try:
        from cosmx_platform.services.panel_profile import classify
        key = str((classify(n_genes) or {}).get("key") or "")
    except Exception:  # noqa: BLE001 - hint only
        key = ""
    ref_lo = {"mid": 50, "wtx": 100}.get(key)
    if ref_lo is None or mc >= ref_lo:
        return ""
    return (f"本 panel 有 {n_genes:,} 个基因（{panel.get('chemistry') or '大 panel'}），"
            f"本次 min_counts={int(mc)}、min_genes={thresholds.get('min_genes')}，"
            f"低于官方分析示例的宽松参考 {ref_lo} counts（示例参考带：6K 50–100、"
            f"WTx 100–200）。该示例只把低计数过滤细胞占比宽松 ≤5% / 保守 ≤10% "
            "作为参考（非硬性上限，后续还有面积/分割/FOV 质控）；建议按本样本 "
            "counts 与 detected genes 分布复核后再定稿。")


def resolution(manifest: dict[str, Any], tissue: str = "",
               species: str = "human") -> dict[str, Any]:
    """本 panel 在这份组织上的分辨率上界（数量与名单都来自 manifest，平台不重算）。

    为什么要在报告里写这个：1K panel 上肾脏亚型的 marker 大多没测，读者看到
    「全是 Epithelial、没有亚型」会归因于算法。这是**数据的上限**，与算法无关，
    必须和注释结果分开讲。名字逐个列出来，用户才能核对「我关心的那类判没判」。
    """
    cov = ((manifest or {}).get("coverage") or {}).get(species) or {}
    if not cov:
        return {}
    tk = ""
    if tissue:
        from cosmx_platform.services.atlases import canon_tissue

        tk = canon_tissue(tissue)
    node = (cov.get("tissues") or {}).get(tk) if tk else {}
    lin = cov.get("lineages") or {}
    n_lin = len(lin)
    n_lin_ok = sum(1 for v in lin.values() if v.get("measurable"))
    out: dict[str, Any] = {
        "species": species,
        "tissue": tk,
        "n_panel_genes": cov.get("n_panel_genes"),
        "n_lineages": n_lin,
        "n_lineages_ok": n_lin_ok,
        "missing_lineages": [k for k, v in lin.items() if not v.get("measurable")],
    }
    if node:
        flat = {n: r for rows in (node.get("parents") or {}).values()
                for n, r in rows.items()}
        ok = [n for n, r in flat.items() if r.get("measurable")]
        out.update({"n_subtypes": node.get("n_subtypes"),
                    "n_subtypes_ok": len(ok), "subtypes_ok": ok,
                    "subtypes_missing": [n for n, r in flat.items()
                                         if not r.get("measurable")]})
    return out


def one_line(v: dict[str, Any]) -> str:
    """给报告的一句话摘要（模板里也有等价逻辑，这里供 API/日志用）。"""
    if not v:
        return ""
    bits = [str(v.get("vendor_label") or "")]
    if v.get("n_genes"):
        s = f"panel {v['n_genes']} 基因"
        if v.get("n_controls"):
            s += f" + {v['n_controls']} 负对照"
        bits.append(s)
    if v.get("n_fov"):
        bits.append(f"{v['n_fov']} 个 FOV")
    if v.get("has_boundaries") is not None:
        bits.append("有细胞边界" if v["has_boundaries"] else "无细胞边界")
    return "；".join(b for b in bits if b)
