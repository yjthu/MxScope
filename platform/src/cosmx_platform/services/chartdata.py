"""Prepare Plotly-ready JSON from run artifacts.

The frontend needs structured values, not base64 PNGs, to render interactive
charts. All functions degrade gracefully to empty data when a stage has not run.
"""
from __future__ import annotations

import re

import csv
import json
from pathlib import Path
from typing import Any

from cosmx_platform.config import Settings, get_settings
from cosmx_platform.config import run_dir


def _run_dir(run_id: str, s: Settings | None = None) -> Path:
    return run_dir(run_id, s or get_settings())


def _read_json(p: Path, default: Any = None) -> Any:
    if not p.exists():
        return default if default is not None else {}
    with p.open(encoding="utf-8") as f:
        return json.load(f)


def _read_csv(p: Path) -> list[dict[str, str]]:
    if not p.exists():
        return []
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _load_json(p: Path) -> dict[str, Any] | None:
    """读一个可能不存在的 JSON；坏了也当不存在，别让一个文件拖垮接口。"""
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:  # noqa: BLE001
        return None


def composition(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    """Final composition from adjudication, with confidence tiers."""
    d = _run_dir(run_id, s)
    summary = _read_json(d / "adjudicate" / "adjudication_summary.json")
    rows = _read_csv(d / "adjudicate" / "adjudication.csv")
    by_tier = {x["tier"]: x["n"] for x in summary.get("by_tier", [])}
    comp = summary.get("composition", [])
    mode = summary.get("mode", "")
    if mode == "dual" and summary.get("transfer_used") is False:
        mode = "marker_only"
    return {
        "labels": [c["final"] for c in comp],
        "values": [c["pct"] for c in comp],
        "tiers": [next((r["tier"] for r in rows if r["final"] == c["final"]), "")
                  for c in comp],
        "by_tier": by_tier,
        "mode": mode,
    }


def stability(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    """Per-lineage pct across all parameter settings."""
    rows = _read_csv(_run_dir(run_id, s) / "stability" / "stability_long.csv")
    lineages = sorted({r["lineage"] for r in rows})
    settings = sorted({f"mc{r['min_counts']}/r{r['resolution']}" for r in rows})
    series = {
        lin: [float(next((r["pct"] for r in rows
                          if r["lineage"] == lin and
                          f"mc{r['min_counts']}/r{r['resolution']}" == st), 0))
              for st in settings]
        for lin in lineages
    }
    return {"settings": settings, "series": series, "lineages": lineages}


def fov_qc(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    """FOV-level quality metrics for scatter plots."""
    rows = _read_csv(_run_dir(run_id, s) / "qc" / "fov_qc.csv")
    def nums(key: str) -> list[float]:
        out = []
        for r in rows:
            try:
                out.append(float(r.get(key, 0) or 0))
            except ValueError:
                out.append(0.0)
        return out
    return {
        "fov": [r.get("fov", "") for r in rows],
        "med_counts": nums("med_counts"),
        "low_frac": nums("low_frac"),
        "area": nums("Area"),
        "dapi": nums("Mean.DAPI"),
        "neg": nums("nCount_negprobes"),
        "indexed": [r.get("indexed", "") for r in rows],
    }


def gates(run_id: str, s: Settings | None = None) -> list[dict[str, str]]:
    ev = _read_json(_run_dir(run_id, s) / "evaluation" / "evaluation.json")
    out = []
    for g in ev.get("gates", []):
        out.append({"gate": g.get("gate", ""), "level": g.get("level", ""),
                    "detail": g.get("detail", "")})
    return out


def markers(run_id: str, s: Settings | None = None) -> list[dict[str, Any]]:
    """Cluster-level marker score table for a dot plot."""
    rows = _read_csv(_run_dir(run_id, s) / "annot" / "cluster_scores.csv")
    return [{k: v for k, v in r.items()} for r in rows[:20]]


def _gate_reason_en(gate: dict[str, Any], ev: dict[str, Any]) -> str | None:
    """把一条评估闸门理由翻成英文（用结构化字段重建，不依赖中文原句格式）。

    界面英文模式下如果直接显示 ``reasons``，会整段中文——0.3.30 前的
    ``WITH_CAVEATS`` 下面就是中文说明。这里按 evaluation.json 里的数值重建
    英文；老任务（没有 ``reasons_en`` 字段）也能用。
    """
    name = str(gate.get("gate") or "")
    level = str(gate.get("level") or "")
    detail = str(gate.get("detail") or "")
    if not detail:
        return None
    if name == "SAMPLE_COVERAGE":
        cov = ev.get("sample_coverage") or {}
        if not cov.get("available"):
            base = ("FOVindexing.csv not found; cannot check sample annotation coverage"
                    if "FOVindexing" in detail or not cov.get("note")
                    else "index table has no FOV column; cannot check sample annotation coverage")
        else:
            n_miss = int(cov.get("n_cells_unindexed") or 0)
            base = (f"sample annotation coverage {float(cov.get('coverage') or 0) * 100:.1f}%; "
                    f"{n_miss:,} cell(s) have no group label — filter or confirm before "
                    "group analysis")
        if "分组比较" in detail:
            base += ("; group comparison requires coverage >= 90%"
                     if "≥90" in detail else "; group comparison requires sample annotations")
        elif "构成描述" in detail:
            base += "; composition description is still usable but must be flagged"
        return base
    if name == "COORDINATES":
        conv = ev.get("coordinate_convention") or {}
        if conv.get("y_mirrored") is None:
            return "COORDINATES: cannot determine coordinate signs"
        mir = " (mirrored)" if conv.get("y_mirrored") else " (not mirrored)"
        return (f"COORDINATES: signs x={conv.get('sign_x', 0):+d}, "
                f"y={conv.get('sign_y', 0):+d}{mir}")
    if name == "SCHEMA_COUNTS":
        return ("SCHEMA_COUNTS: metadata has no nCount_RNA; computed from exprMat"
                if "nCount_RNA" in detail else "SCHEMA_COUNTS: expression matrix parsed")
    if name == "DEPTH":
        d = ev.get("depth") or {}
        med = float(d.get("median_counts") or 0)
        src = d.get("source") or "local"
        if level == "PASS":
            return f"DEPTH: median counts {med:.0f} >= {_min_counts(ev)} (source: {src})"
        frac = float(d.get("frac_cells_below_min") or 0) * 100
        out = (f"DEPTH: median counts {med:.0f} < {_min_counts(ev)}, "
               f"{frac:.1f}% of raw cells below threshold (source: {src})")
        low = d.get("low_depth_samples") or []
        if low:
            out += "; low-depth samples: " + ", ".join(str(x) for x in low)
        return (out + "; consider relaxing qc.min_counts for more cells, or use deeper sections")
    if name == "NEGATIVE_CONTROL":
        n = ev.get("negative_control") or {}
        pattern = n.get("pattern")
        n_flag = int(n.get("n_flagged") or 0)
        n_fov = int(n.get("n_fov") or 0)
        share = float(n.get("share_flagged") or 0) * 100
        thr = float(n.get("threshold") or 0)
        med = float(n.get("ratio_median") or 0)
        rmax = float(n.get("ratio_max") or 0)
        if n_flag == 0:
            return (f"NEGATIVE_CONTROL: negative-control/gene-count ratio median {med:.4f}, "
                    f"max {rmax:.4f}, below threshold {thr:.4f}")
        bits: list[str] = []
        if pattern == "global":
            bits.append(f"negative-control/gene-count ratio is elevated across the whole section "
                        f"(median {med:.3f}; {share:.1f}% of FOVs exceed threshold {thr:.3f}) — "
                        "low signal-to-noise throughout, not a local dirty region")
            qc = n.get("qc") or {}
            if qc.get("overall_retention") is not None:
                ret = float(qc["overall_retention"]) * 100
                bits.append(f"{ret:.1f}% of cells retained after QC")
                if ret < 10:
                    bits.append("too few usable cells; quantitative and spatial conclusions should "
                                "be downgraded — consider repeating or adding samples")
        else:
            head = (f"negative-control/gene-count ratio exceeds threshold {thr:.3f} in "
                    f"{n_flag}/{n_fov} FOVs ({share:.1f}%; median {med:.3f}, max {rmax:.3f})")
            if pattern == "contiguous":
                reg = n.get("region") or {}
                x0, x1 = (reg.get("x_pct") or [0, 0])
                y0, y1 = (reg.get("y_pct") or [0, 0])
                base = float(n.get("components_baseline") or 0)
                bits.append(head +
                            f", and they form one contiguous block (X {x0}–{x1}% / Y {y0}–{y1}%; "
                            f"random draws of the same size usually split into ~{base:.0f} components) "
                            "— a regional chemistry/tissue issue rather than random fluctuation")
            elif pattern == "scattered":
                nc = int(n.get("n_components") or 0)
                base = float(n.get("components_baseline") or 0)
                bits.append(head +
                            f", but scattered ({nc} components vs ~{base:.0f} for random draws) "
                            "— more likely random fluctuation or focus problems in a few FOVs")
            else:
                bits.append(head)
            qc = n.get("qc") or {}
            if pattern in ("contiguous", "scattered") and qc:
                fr = float(qc.get("flagged_retention") or 0) * 100
                oth = float(qc.get("other_retention") or 0) * 100
                ks = float(qc.get("flagged_kept_share") or 0) * 100
                bits.append(f"After QC the region keeps a median {fr:.1f}% (other FOVs {oth:.1f}%), "
                            f"contributing {ks:.1f}% of valid cells")
                if float(qc.get("flagged_kept_share") or 0) < 0.10:
                    bits.append("Composition description can still be used, but spatial analyses have "
                                "a hole in that region; state the uneven coverage")
                else:
                    bits.append("That region still contributes a substantial number of cells; its high "
                                "background affects quantification and spatial interpretation — flag it")
        if not n.get("actionable"):
            bits.insert(0, "Below action threshold (<10% and not contiguous)")
        return "NEGATIVE_CONTROL: " + "; ".join(bits)
    if name == "MIXED_LINEAGE":
        n_cl = int(gate.get("n_clusters") or 0)
        n_cells = int(gate.get("n_cells") or 0)
        share = float(gate.get("share") or 0) * 100
        ex = gate.get("clusters") or []
        parts = []
        for c in ex[:3]:
            parts.append(f"cluster {c.get('leiden')} ({int(c.get('n') or 0)} cells): "
                         f"{c.get('top1')} {float(c.get('s1') or 0):.2f} vs "
                         f"{c.get('top2')} {float(c.get('s2') or 0):.2f}, "
                         f"gap {float(c.get('margin') or 0):.2f}")
        out = (f"MIXED_LINEAGE: {n_cl} cluster(s) ({n_cells:,} cells, {share:.1f}%) are Unresolved "
               "with the top two marker lineages both strong (>=1) and nearly tied")
        if parts:
            out += " — " + "; ".join(parts)
        out += (" — looks like two lineages mixed in one cluster (often clustering resolution too "
                "low or doublets); raise cluster.resolution and re-check, or review these clusters "
                "manually")
        return out
    if name == "REFERENCE_TRANSFER":
        med = float(gate.get("median_conf") or 0)
        n_rel = int(gate.get("n_reliable") or 0)
        n_tot = int(gate.get("n_total") or 0)
        if gate.get("skipped"):
            # 不含 gate.reason：那里是后端拼的中文原因（可能带组织名），英文界面
            # 不能直接拼进去；具体原因看参考转移章的「本章没有参考结果」说明。
            return ("REFERENCE_TRANSFER: not used in adjudication — reference atlas was skipped "
                    "or none matched the tissue (see the reference-transfer chapter for the "
                    "reason); labels rest on marker evidence only. Specify a tissue-matched atlas "
                    "in transfer.model and rerun, or confirm clusters by manual review")
        if level != "PASS":
            return (f"REFERENCE_TRANSFER: too weak to serve as adjudication evidence "
                    f"(median cell confidence {med:.3f}; reliable clusters {n_rel}/{n_tot}); "
                    "directional hint only — switch to an atlas better matched to the panel/tissue")
        return (f"REFERENCE_TRANSFER: usable (median cell confidence {med:.3f}; "
                f"reliable clusters {n_rel}/{n_tot})")
    if name == "EXPECTED_LINEAGE":
        items = gate.get("items") or []
        n_req = int(gate.get("n_requested") or 0)
        names = ", ".join(str(i.get("name")) for i in items)
        if level == "PASS":
            return (f"EXPECTED_LINEAGE: all expected lineages detected "
                    f"({n_req}/{n_req}): {names}")
        parts = []
        for it in items:
            st = str(it.get("status") or "")
            if st == "detected":
                continue
            nm = str(it.get("name"))
            u = int(it.get("n_usable") or 0)
            p = int(it.get("n_present") or 0)
            if st == "markers_diluted":
                parts.append(f"{nm}: no cluster named {nm} and only {u}/{p} markers usable under "
                             "the current clustering (the rest diluted) — likely merged into "
                             "larger clusters; raise cluster.resolution or review manually")
            elif st == "panel_limited":
                parts.append(f"{nm}: panel has only {p} marker(s), below the 2-marker minimum "
                             "— panel limitation; confirm manually")
            elif st == "not_detected":
                parts.append(f"{nm}: markers usable but no cluster was named {nm} — verify whether "
                             "truly absent or too sparse/weak")
            elif st == "excluded_by_config":
                parts.append(f"{nm}: excluded by the frozen_types whitelist")
            else:
                parts.append(f"{nm}: not a known lineage name")
        return (f"EXPECTED_LINEAGE: {int(gate.get('n_missing') or 0)}/{n_req} expected lineage(s) "
                "not confirmed — " + "; ".join(parts))
    if name == "ADJUDICATION_CONFLICT":
        n_cl = int(gate.get("n_conflict_clusters") or 0)
        n_cells = int(gate.get("n_conflict_cells") or 0)
        share = float(gate.get("share") or 0) * 100
        rows = gate.get("clusters") or []
        parts = []
        for c in rows[:3]:
            parts.append(f"cluster {c.get('leiden')} ({int(c.get('n') or 0)} cells): marker "
                         f"{c.get('marker')} (margin {float(c.get('marker_margin') or 0):.2f}) "
                         f"vs reference transfer ({c.get('transfer')})")
        out = (f"ADJUDICATION_CONFLICT: {n_cl} conflicting cluster(s) ({n_cells:,} cells, "
               f"{share:.1f}%) — " + "; ".join(parts))
        return (out + "; the final label keeps the marker call by rule only and needs manual "
                "review — do not state it as a conclusion; check clustering resolution, whether "
                "the panel covers that lineage's markers, or whether the reference atlas matches")
    if name == "ADJUDICATION_CONFLICT":
        n_cl = int(gate.get("n_conflict_clusters") or 0)
        n_cells = int(gate.get("n_conflict_cells") or 0)
        share = float(gate.get("share") or 0) * 100
        rows = gate.get("clusters") or []
        parts = []
        for c in rows[:3]:
            parts.append(f"cluster {c.get('leiden')} ({int(c.get('n') or 0)} cells): marker "
                         f"{c.get('marker')} (margin {float(c.get('marker_margin') or 0):.2f}) "
                         f"vs reference transfer ({c.get('transfer')})")
        out = (f"ADJUDICATION_CONFLICT: {n_cl} conflicting cluster(s) ({n_cells:,} cells, "
               f"{share:.1f}%) — " + "; ".join(parts))
        return (out + "; the final label keeps the marker call by rule only and needs manual "
                "review — do not state it as a conclusion; check clustering resolution, whether "
                "the panel covers that lineage's markers, or whether the reference atlas matches")
    if name == "LOW_DEPTH_OVERRIDE":
        n_cl = int(gate.get("n_clusters") or gate.get("n_conflict_clusters") or 0)
        n_cells = int(gate.get("n_cells") or gate.get("n_conflict_cells") or 0)
        share = float(gate.get("share") or 0) * 100
        gm = float(gate.get("global_median_counts") or 0)
        rows = gate.get("clusters") or []
        parts = []
        for c in rows[:3]:
            parts.append(
                f"cluster {c.get('leiden')} ({int(c.get('n') or 0)} cells; median counts "
                f"{float(c.get('cluster_median_counts') or 0):.0f} = "
                f"{float(c.get('depth_ratio') or 0) * 100:.0f}% of global median "
                f"{gm:.0f}): marker {c.get('marker')} "
                f"(margin {float(c.get('marker_margin') or 0):.2f}) overrides reference "
                f"transfer {c.get('coarse') or c.get('transfer')} "
                f"(share {float(c.get('transfer_share') or 0):.2f})")
        out = (f"LOW_DEPTH_OVERRIDE: {n_cl} low-depth cluster(s) ({n_cells:,} cells, "
               f"{share:.1f}%) were labelled by strong marker evidence against the reference "
               f"transfer — " + "; ".join(parts))
        return (out + "; marker scores in low-depth clusters are easily driven by ambient "
                "RNA/low-quality cells — review these clusters (raise qc.min_counts or "
                "cluster.resolution and rerun, or inspect manually); do not present them as "
                "high-confidence main findings")
    if name == "AREA_CONSISTENCY":
        frac = gate.get("frac_abnormal")
        med, mx = gate.get("ratio_median"), gate.get("ratio_max")
        if frac is None or med is None:
            m = re.search(r"([\d.]+)%\s*（中位\s*([\d.]+)[，,]\s*最高\s*([\d.]+)）", detail)
            if m:
                frac, med, mx = float(m.group(1)) / 100.0, float(m.group(2)), float(m.group(3))
        if frac is None or med is None:
            return None
        out = (f"AREA_CONSISTENCY: {float(frac) * 100:.1f}% of FOVs show abnormal area/counts "
               f"ratio (median {float(med):.0f}, max {float(mx or 0):.0f})")
        if level == "BLOCK":
            return out + (" — blocks group comparison: cell area/coverage is inconsistent across "
                          "FOVs; check segmentation/cell-area QC before comparing groups")
        return out + (" — tissue/segmentation heterogeneity; composition description is usable, "
                      "but interpret spatial/area-based metrics with this caveat")
    if name == "MARKER_AMBIGUITY":
        frac = gate.get("frac_abnormal")
        med, mx = gate.get("amb_median"), gate.get("amb_max")
        if frac is None or med is None:
            m = re.search(r"([\d.]+)%\s*（中位\s*([\d.]+)[，,]\s*最高\s*([\d.]+)）", detail)
            if m:
                frac, med, mx = float(m.group(1)) / 100.0, float(m.group(2)), float(m.group(3))
        if frac is None or med is None:
            return None
        out = (f"MARKER_AMBIGUITY: {float(frac) * 100:.1f}% of FOVs have abnormal two-lineage "
               f"ambiguity (median {float(med):.3f}, max {float(mx or 0):.3f})")
        return out + (" — marker crosstalk/doublets or ambient RNA in those FOVs; review these "
                      "regions before using their marker calls")
    if name == "PLATFORM_RELATIVE":
        items = gate.get("items") or []
        plat = str(gate.get("platform") or "")
        if not items:
            # 老任务没有 items：detail 形如 "neg 0.230 vs 基线 0.040 (5.8×); area ..."
            for m in re.finditer(r"([a-z]+)\s+([\d.]+)\s+vs\s+基线\s+([\d.]+)\s+\(([\d.]+)×\)", detail):
                items.append({"metric": m.group(1), "value": float(m.group(2)),
                              "baseline": float(m.group(3)), "ratio": float(m.group(4))})
        if not items:
            return "PLATFORM_RELATIVE: relative metric flags within platform baseline"
        parts = ", ".join(
            f"{it.get('metric')} {float(it.get('value') or 0):.3f} vs baseline "
            f"{float(it.get('baseline') or 0):.3f} ({float(it.get('ratio') or 0):.1f}x)"
            for it in items)
        return (f"PLATFORM_RELATIVE: metric exceeds 1.5x the platform baseline"
                + (f" ({plat})" if plat else "") + f" — {parts}")
    if name == "DESIGN_CONFOUNDING":
        nb = gate.get("n_batches_per_group") or {}
        parts = ", ".join(f"{k} {int(v)}" for k, v in nb.items())
        if level == "PASS":
            return ("DESIGN_CONFOUNDING: groups are distinguishable from batch/sample "
                    f"(independent batches per group: {parts})")
        return ("DESIGN_CONFOUNDING: group is completely confounded with batch/sample "
                f"(a group has only one independent batch/sample: {parts}); group differences "
                "cannot be separated from batch or individual effects — add independent "
                "samples per group (at least 2, ideally 3+) with batches crossing groups, "
                "or limit to descriptive composition comparisons")
    if name == "STABILITY":
        return ("STABILITY: stability grid was not run (off by default in integrated mode; "
                "can be enabled in parameters)")
    return None


def _min_counts(ev: dict[str, Any]) -> str:
    t = ev.get("thresholds") or {}
    for k in ("min_counts", "counts_min", "min_counts_threshold"):
        if t.get(k) is not None:
            return f"{float(t[k]):.0f}"
    d = ev.get("depth") or {}
    if d.get("min_counts") is not None:
        return f"{float(d['min_counts']):.0f}"
    for g in ev.get("gates") or []:
        m = re.search(r"<\s*([\d.]+)", str(g.get("detail") or ""))
        if g.get("gate") == "DEPTH" and m:
            return f"{float(m.group(1)):.0f}"
    return "?"


def _reasons_en(ev: dict[str, Any]) -> list[str]:
    """与 ``reasons`` 逐项对齐的英文版本（结构化的门禁重建 + 谱系正则）。"""
    en_by_gate: dict[str, str] = {}
    for g in ev.get("gates", []):
        if g.get("level") in ("BLOCK", "WARN", "UNKNOWN") and g.get("detail"):
            txt = _gate_reason_en(g, ev)
            if txt:
                en_by_gate[str(g.get("gate") or "")] = txt
    out: list[str] = []
    for r in ev.get("reasons", []):
        r = str(r)
        head, sep, _rest = r.partition(": ")
        if sep and head in en_by_gate:
            out.append(en_by_gate[head])
            continue
        m = re.match(r"^不稳定谱系 (\d+)/(\d+): (.+)$", r)
        if m:
            out.append(f"Unstable lineages {m.group(1)}/{m.group(2)}: {m.group(3)}")
            continue
        m = re.match(r"^敏感谱系 (\d+)/(\d+): (.+)$", r)
        if m:
            out.append(f"Sensitive lineages {m.group(1)}/{m.group(2)}: {m.group(3)}")
            continue
        out.append(r)
    return out


def overview(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    ev = _read_json(_run_dir(run_id, s) / "evaluation" / "evaluation.json")
    reasons = ev.get("reasons", [])
    return {
        "verdict": ev.get("overall_verdict", ""),
        "n_cells": ev.get("n_cells", 0),
        "n_fov": ev.get("n_fov", 0),
        "reasons": reasons,
        "reasons_en": ev.get("reasons_en") or _reasons_en(ev),
    }


def marker_scores(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    """Per-lineage marker usability and expression for dot plot."""
    import json as _json
    d = _run_dir(run_id, s)
    summary = _read_json(d / "annot" / "annotation_summary.json")
    detail = summary.get("marker_detail", {}) or {}
    labels, lineages, values = [], [], []
    for ct, info in detail.items():
        for g, v in (info.get("max_cluster_mean") or {}).items():
            labels.append(g); lineages.append(ct); values.append(round(float(v), 3))
    return {"genes": labels, "lineages": lineages, "values": values,
            "assayable": summary.get("assayable_types", {}),
            "not_assayable": summary.get("not_assayable_types", {})}


def annotation_extra(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    """注释这一步「判到什么程度」的说明数据：组织/物种、亚型、marker 可检出性。

    为什么单独一个接口：页面上「细胞类型占比」只告诉你结果，用户真正会问的
    是「为什么 T 细胞一个都没有」「这个肾样本为什么不细分成足细胞和肾小管」。
    答案全在 annotation_summary 的 detectability / subtype.coverage 里，
    但那份 JSON 太大且是嵌套的，直接丢给前端不好读，这里压成几句话的量。
    """
    d = _run_dir(run_id, s) / "annot"
    summary = _read_json(d / "annotation_summary.json")
    sub = summary.get("subtype") or {}
    cov = sub.get("coverage") or {}
    parents = cov.get("parents") or {}

    # 亚型：先看产物表（逐细胞计数），没有就退回 summary 里的计数
    counts, unspecified = [], []
    for r in _read_csv(d / "subtype_counts.csv"):
        try:
            n = int(float(r.get("n_cells") or 0))
        except ValueError:
            n = 0
        name = str(r.get("celltype_subtype", ""))
        if not name:
            continue
        # 老产物没有 is_subtype 列：按命名后缀判断（脚本约定
        # 「父谱系_unspecified」表示没细分下去，「Unresolved」表示父谱系都没判）
        flag = r.get("is_subtype")
        real = (str(flag) in ("1", "True", "true") if flag not in (None, "")
                else not (name == "Unresolved" or name.endswith("_unspecified")
                          or name.startswith("Unresolved_")))
        row = {"subtype": name, "parent": str(r.get("parent", "")), "n": n}
        (counts if real else unspecified).append(row)
    counts = [c for c in counts if c["n"] > 0]
    counts.sort(key=lambda c: -c["n"])
    unspecified = [c for c in unspecified if c["n"] > 0]
    unspecified.sort(key=lambda c: -c["n"])

    measurable, total, gaps = [], 0, []
    for parent, subs in parents.items():
        for name, info in subs.items():
            total += 1
            if info.get("measurable"):
                measurable.append(f"{parent}/{name}")
            else:
                gaps.append(name)

    return {
        "species": summary.get("species", ""),
        "tissue": summary.get("tissue", ""),
        "panel": cov.get("panel") or sub.get("panel") or {},
        "subtype": {
            "counts": counts,
            # 没细分下去的细胞单独给：把它们混进亚型条形图，会让图里出现
            # 「Epithelial_unspecified」这种不是细胞类型的条目
            "unspecified": unspecified,
            "n_measured_clusters": sum(1 for c in counts if c["parent"]),
            "measurable": len(measurable),
            "total": total,
            "measurable_names": measurable,
            # 面板里没有基因、判不出来的亚型：如实列出来，别让「没细分」
            # 看起来像「没有亚型」
            "gaps": gaps,
        },
        "detectability": summary.get("detectability") or {},
        "assayable": summary.get("assayable_types") or {},
        "not_assayable": summary.get("not_assayable_types") or {},
        "thresholds": summary.get("thresholds") or {},
        # 组织专属父谱系（脑/心/肌肉等）：报告与页面要能说明「这几类是补进来的」
        "tissue_lineages": summary.get("tissue_lineages") or [],
        # 人工复核：逐簇当前标签 + 已生效的覆盖，供页面做「改名/锁定/回填」
        "clusters": cluster_labels(d),
        "override": summary.get("manual_override") or {},
        "smoothing": summary.get("spatial_smoothing") or {},
        "candidates": _candidate_labels(summary),
    }


def _candidate_labels(summary: dict[str, Any]) -> list[str]:
    """复核下拉的可选标签：可判定谱系 + 本组织亚型 + Unresolved。"""
    out: list[str] = []
    for c in list((summary.get("assayable_types") or {}).keys()):
        out.append(str(c))
    for _parent, subs in ((summary.get("subtype") or {}).get("panel") or {}).items():
        out += [str(x) for x in subs.keys()]
    out.append("Unresolved")
    seen, uniq = set(), []
    for c in out:
        if c and c not in seen:
            seen.add(c)
            uniq.append(c)
    return uniq


def cluster_labels(annot_dir: Path) -> list[dict[str, Any]]:
    """逐簇标签（复核面板用）：簇号、当前标签、margin、细胞数、是否人工改过。"""
    rows = []
    for r in _read_csv(annot_dir / "cluster_scores.csv"):
        try:
            n = int(float(r.get("n_cells") or 0))
        except (TypeError, ValueError):
            n = 0
        try:
            mg = float(r.get("margin") or 0)
        except (TypeError, ValueError):
            mg = 0.0
        # 老产物第一列表头是空的（pandas 没给 index 命名），按 csv.DictReader 的规则
        # 空表头就是键 ""。两种都兜住，否则复核面板会显示一排空簇号。
        cid = r.get("leiden") or r.get("cluster") or r.get("") or ""
        rows.append({"cluster": str(cid),
                     "label": str(r.get("label", "")), "margin": round(mg, 3),
                     "n_cells": n,
                     "manual": str(r.get("manual_override", "0")) in ("1", "True", "true")})
    rows.sort(key=lambda x: (len(x["cluster"]), x["cluster"]))
    return rows


def transfer(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    """Cluster-level reference-transfer labels and shares."""
    base = _run_dir(run_id, s) / "transfer"
    rows = _read_csv(base / "labeltransfer_by_cluster.csv")
    summary = _read_json(base / "labeltransfer_summary.json")
    out = {"clusters": [], "labels": [], "shares": [], "coarse": [],
           "atlas": _atlas_info(base, s, run_id)}
    # 「一张图为什么不画」比「画一张空图」有用：前端据此换成说明框。
    # usable=False 有两种来源——老产物没写 skipped_reason（就按有没有 share 判断），
    # 新产物写了明确的失败原因。
    out["skipped_reason"] = str(summary.get("skipped_reason") or "")
    out["skipped_reason_en"] = str(summary.get("skipped_reason_en")
                                   or summary.get("skipped_reason") or "")
    out["usable"] = bool(summary.get("n_models_used")) and not out["skipped_reason"]
    for r in rows:
        out["clusters"].append(str(r.get("leiden", "")))
        out["labels"].append(str(r.get("label", "")))
        try:
            out["shares"].append(float(r.get("share", 0) or 0))
        except ValueError:
            out["shares"].append(0.0)
        out["coarse"].append(str(r.get("coarse", "")))
    # 多模型共识：几票、一致率多少、有没有簇拿到证据。只有一个模型时这些
    # 字段也有意义（一致率=100%），前端按 n_models 决定要不要显示对照图。
    out["consensus"] = {
        "models": [m.get("model", "") for m in (summary.get("models") or [])],
        "n_models": int(summary.get("n_models_used") or 0),
        "compartment_only": summary.get("compartment_only_models") or [],
        "compartment_only_run": bool(summary.get("compartment_only_run")),
        "n_clusters_total": int(summary.get("n_clusters_total") or 0),
        "n_clusters_with_evidence": int(summary.get("n_clusters_with_evidence") or 0),
        "agreement": summary.get("cluster_level_agreement_coarse"),
        "mean_consensus_agreement": summary.get("mean_consensus_agreement"),
        "informative": bool(summary.get("informative")),
        "n_reliable": int(summary.get("n_reliable_clusters") or 0),
        "median_confidence": summary.get("median_cell_confidence"),
        "confidence_gate": summary.get("confidence_gate"),
        "panel_species": summary.get("panel_species", ""),
        # 每个模型自己的失败原因：图谱不存在、基因零重叠、加载失败都在这里，
        # 前端要能原样告诉用户「为什么没结果」，而不是让他去翻日志
        "model_errors": {str(m.get("model", "")): str(m.get("error") or "")[:300]
                         for m in (summary.get("models") or []) if m.get("error")},
        "model_errors_en": {str(m.get("model", "")): str(m.get("error_en") or m.get("error") or "")[:300]
                            for m in (summary.get("models") or []) if m.get("error")},
        "skipped_reason": str(summary.get("skipped_reason") or ""),
        "skipped_reason_en": str(summary.get("skipped_reason_en")
                                 or summary.get("skipped_reason") or ""),
    }
    # 逐簇投票明细（谁投了什么），前端点开一行就能看到分歧在哪
    votes = []
    for r in rows:
        try:
            n_models = int(float(r.get("n_models") or 0))
        except ValueError:
            n_models = 0
        try:
            agree = float(r.get("consensus_agreement") or 0)
        except ValueError:
            agree = 0.0
        votes.append({"leiden": str(r.get("leiden", "")), "n_models": n_models,
                      "agreement": agree,
                      "marker": str(r.get("marker_label", "")),
                      "primary_model": str(r.get("primary_model", "")),
                      "reliable": str(r.get("reliable", "")).lower() in ("true", "1")})
    out["votes"] = votes
    return out


def _atlas_info(base, s: Settings | None, run_id: str) -> dict[str, Any] | None:
    """本次用的参考图谱与匹配等级。

    新任务由 worker 落盘 ``atlas_choice.json``；旧任务没有这个文件，
    退回用 summary 里的模型名 + 样本注册表的组织现算一遍——页面上永远
    显示「这个图谱为什么被选中」，而不是只给一个模型文件名。
    """
    choice = _load_json(base / "atlas_choice.json")
    if choice:
        return choice
    summary = _load_json(base / "labeltransfer_summary.json")
    model = str((summary or {}).get("model") or "")
    if not model:
        return None
    try:
        from cosmx_platform.config import db_path
        from cosmx_platform.repositories.sqlite_repo import SqliteRepo
        from cosmx_platform.services import atlases
        from cosmx_platform.services.samples import load_samples
        repo = SqliteRepo(db_path())
        rec = repo.get_run(run_id)
        ids = list(getattr(rec, "dataset_ids", []) or []) if rec else []
        reg = load_samples()
        sample = reg.get(ids[0]) if ids else None
        info = atlases.resolve(
            tissue=getattr(sample, "tissue", "") if sample else "",
            organism=(getattr(sample, "organism", "") if sample else "")
            or str((summary or {}).get("panel_species") or ""),
            explicit=model)
        info["source"] = "inferred_from_summary"
        return info
    except Exception as exc:  # noqa: BLE001 - 只影响说明文字，不该让图表接口报错
        import logging
        logging.getLogger(__name__).debug("atlas infer failed: %s", exc)
        return {"model": model, "level": None, "level_label": "未知",
                "level_label_en": "unknown", "reason": "旧任务未记录图谱匹配信息",
                "reason_en": "Legacy run did not record atlas matching details",
                "evidence_ok": False}



def adjudication(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    """Per-cluster marker vs transfer comparison."""
    rows = _read_csv(_run_dir(run_id, s) / "adjudicate" / "adjudication.csv")
    out = {"clusters": [], "marker": [], "transfer": [], "final": [],
           "tier": [], "margin": []}
    for r in rows:
        out["clusters"].append(str(r.get("leiden", "")))
        out["marker"].append(str(r.get("marker_label", "")))
        out["transfer"].append(str(r.get("transfer_label", ""))[:24])
        out["final"].append(str(r.get("final", "")))
        out["tier"].append(str(r.get("tier", "")))
        try:
            out["margin"].append(float(r.get("marker_margin", 0) or 0))
        except ValueError:
            out["margin"].append(0.0)
    return out


def integration(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    """Batch composition by chip, available when integration was enabled."""
    d = _run_dir(run_id, s)
    p = d / "integration" / "integration_summary.json"
    data = _read_json(p, {})
    if not data:
        return {"enabled": False}
    return {"enabled": True, **data}


def segmentation(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    """Segmentation area/DAPI distributions when verify/rerun was used."""
    d = _run_dir(run_id, s)
    p = d / "segmentation" / "segmentation_summary.json"
    data = _read_json(p, {})
    if not data:
        return {"enabled": False}
    return {"enabled": True, **data}


def integration_matrix(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    """Cluster × sample percentage matrix for the integrated analysis."""
    d = _run_dir(run_id, s)
    rows = _read_csv(d / "integration" / "cluster_by_sample_pct.csv")
    if not rows:
        return {"enabled": False, "clusters": [], "samples": [], "values": []}
    samples = [k for k in rows[0] if k not in ("leiden", "cluster", "index")]
    clusters = [str(r.get("leiden") or r.get("cluster") or "") for r in rows]
    values = [[float(r.get(c) or 0) for c in samples] for r in rows]
    return {"enabled": True, "clusters": clusters, "samples": samples,
            "values": values}


def spatial(run_id: str, s: Settings | None = None) -> dict[str, Any]:
    """Neighbourhood enrichment matrix plus summary for the spatial module."""
    d = _run_dir(run_id, s)
    summary = _read_json(d / "spatial" / "spatial_summary.json")
    pairs = _read_csv(d / "spatial" / "spatial_enrichment.csv")
    if not summary or summary.get("status") != "ok":
        return {"enabled": False, "pairs": []}
    lineages = summary.get("lineages") or []
    idx = {n: i for i, n in enumerate(lineages)}
    k = len(lineages)
    mat = [[0.0] * k for _ in range(k)]
    for r in pairs:
        try:
            a, b = idx.get(r["lineage_a"]), idx.get(r["lineage_b"])
            val = float(r["log2_ratio"])
        except (KeyError, TypeError, ValueError):
            continue
        if a is None or b is None:
            continue
        mat[a][b] = mat[b][a] = val
    return {"enabled": True, "summary": summary, "pairs": pairs,
            "lineages": lineages, "matrix": mat}
