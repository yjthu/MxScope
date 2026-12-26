# -*- coding: utf-8 -*-
"""可靠性结论三件事：该拒就拒、拒绝得给原因、原因要指向可执行的调整。

- 混谱簇（最高两类 marker 都强且并列）→ MIXED_LINEAGE 闸门 + 建议提高分辨率/人工复核；
- 「两类都低」是 panel 没有判别信息，建议扩充 marker 而不是调聚类；
- 英文界面下新闸门的理由必须是英文（不能落回中文原句）。
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

CODE = Path(__file__).resolve().parents[2] / "code"


@pytest.fixture(scope="module")
def ev():
    if str(CODE) not in sys.path:
        sys.path.insert(0, str(CODE))
    spec = importlib.util.spec_from_file_location(
        "_ev_reliability", CODE / "cosmx_evaluator.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _run_with_scores(tmp_path: Path, rows: list[dict]) -> Path:
    run = tmp_path / "run"
    (run / "annot").mkdir(parents=True)
    out = run / "evaluation"
    out.mkdir()
    header = ["leiden", "label", "Endothelial", "SmoothMuscle_Pericyte",
              "Oligodendrocyte", "Plasma", "margin", "n_cells", "manual_override"]
    lines = [",".join(header)]
    for r in rows:
        lines.append(",".join(str(r.get(c, 0)) for c in header))
    (run / "annot" / "cluster_scores.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def test_mixed_lineage_gate_fires_on_strong_tie(ev, tmp_path) -> None:
    # 6K r=0.8 实测形状：内皮与壁细胞并列、整簇 405 细胞未定
    out = _run_with_scores(tmp_path, [
        {"leiden": "0", "label": "Oligodendrocyte", "Endothelial": -0.2,
         "SmoothMuscle_Pericyte": -0.1, "Oligodendrocyte": 1.5, "margin": 0.5,
         "n_cells": 4000},
        {"leiden": "3", "label": "Unresolved", "Endothelial": 2.214,
         "SmoothMuscle_Pericyte": 2.253, "Oligodendrocyte": -0.457, "margin": 0.039,
         "n_cells": 405},
    ])
    g = ev.mixed_lineage_gate(out)
    assert g is not None
    assert g["gate"] == "MIXED_LINEAGE"
    assert g["level"] == "WARN"
    assert g["n_clusters"] == 1 and g["n_cells"] == 405
    assert g["clusters"][0]["leiden"] == "3"
    assert "cluster.resolution" in g["detail"] and "人工复核" in g["detail"]
    # 差异分析用途下升级为 BLOCK
    assert ev.mixed_lineage_gate(out, diff=True)["level"] == "BLOCK"


def test_mixed_lineage_gate_ignores_weak_and_resolved(ev, tmp_path) -> None:
    # r=1.5 形状：未定簇最高分 0.51/0.50（信号弱）——不是「混了两个强谱系」
    out = _run_with_scores(tmp_path, [
        {"leiden": "4", "label": "Unresolved", "Endothelial": -0.3,
         "SmoothMuscle_Pericyte": 0.1, "Oligodendrocyte": 0.511, "Plasma": 0.505,
         "margin": 0.006, "n_cells": 442},
    ])
    assert ev.mixed_lineage_gate(out) is None
    # 没读过注释产物（只跑评估）→ 不误报
    assert ev.mixed_lineage_gate(tmp_path / "elsewhere" / "evaluation") is None


def test_unresolved_note_gives_actionable_advice(ev) -> None:
    from cosmx_platform.services import report

    strong = [{"leiden": "3", "label": "Unresolved", "n": 405, "s1": 2.25,
               "top1": "SmoothMuscle_Pericyte", "s2": 2.21, "top2": "Endothelial",
               "margin": 0.04, "override": False}]
    note = report._unresolved_note(strong, 0.25)
    assert "cluster.resolution" in note and "人工复核" in note

    weak = [{"leiden": "4", "label": "Unresolved", "n": 442, "s1": 0.2,
             "top1": "Oligodendrocyte", "s2": 0.1, "top2": "Plasma",
             "margin": 0.1, "override": False}]
    note2 = report._unresolved_note(weak, 0.25)
    assert "marker" in note2 and "换聚类参数也不会变好" in note2


def test_mixed_lineage_reason_is_english(ev) -> None:
    from cosmx_platform.services.chartdata import _reasons_en

    gate = {"gate": "MIXED_LINEAGE", "level": "WARN",
            "detail": "中文原句", "n_clusters": 1, "n_cells": 405,
            "share": 0.0703,
            "clusters": [{"leiden": "3", "n": 405,
                          "top1": "SmoothMuscle_Pericyte", "s1": 2.25,
                          "top2": "Endothelial", "s2": 2.21, "margin": 0.04}]}
    evj = {"overall_verdict": "WITH_CAVEATS", "gates": [gate],
           "reasons": ["MIXED_LINEAGE: 中文原句"]}
    en = _reasons_en(evj)
    assert len(en) == 1
    line = en[0]
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in line), line
    assert "MIXED_LINEAGE" in line and "cluster 3" in line and "cluster.resolution" in line


def _run_with_transfer(tmp_path: Path, summary: dict | None) -> Path:
    run = tmp_path / "run"
    out = run / "evaluation"
    out.mkdir(parents=True)
    if summary is not None:
        (run / "transfer").mkdir()
        (run / "transfer" / "labeltransfer_summary.json").write_text(
            json.dumps(summary, ensure_ascii=False), encoding="utf-8")
    return out


def test_reference_transfer_gate_reports_why_not_used(ev, tmp_path) -> None:
    # 组织不匹配被跳过（强制 Kidney 图谱到 6K 脑的实测形状）
    out = _run_with_transfer(tmp_path / "a", {
        "model": "Adult_Human_Kidney.pkl", "n_models_used": 0,
        "informative": False, "skipped_reason": "图谱不覆盖 brain",
        "n_clusters_total": 0, "n_clusters_with_evidence": 0})
    g = ev.reference_transfer_gate(out)
    assert g["gate"] == "REFERENCE_TRANSFER" and g["level"] == "WARN"
    assert g["skipped"] is True and "图谱不覆盖 brain" in g["detail"]
    assert "transfer.model" in g["detail"]
    # 跑了但置信度低（WTx r=0.5 形状）
    out2 = _run_with_transfer(tmp_path / "b", {
        "model": "Cells_Adult_Breast.pkl", "n_models_used": 1,
        "informative": False, "n_reliable_clusters": 0, "n_clusters_total": 6,
        "median_cell_confidence": 0.08})
    g2 = ev.reference_transfer_gate(out2)
    assert g2["level"] == "WARN" and g2["skipped"] is False
    assert "0/6" in g2["detail"]
    # 正常可用 → PASS
    out3 = _run_with_transfer(tmp_path / "c", {
        "model": "Adult_Human_MTG.pkl", "n_models_used": 2,
        "informative": True, "n_reliable_clusters": 13, "n_clusters_total": 15,
        "median_cell_confidence": 0.99})
    assert ev.reference_transfer_gate(out3)["level"] == "PASS"
    # 没有 transfer 产物（用户选 marker_only / 老任务）→ 不产生闸门
    assert ev.reference_transfer_gate(_run_with_transfer(tmp_path / "d", None)) is None


def test_reference_transfer_reason_is_english() -> None:
    from cosmx_platform.services.chartdata import _reasons_en

    gate = {"gate": "REFERENCE_TRANSFER", "level": "WARN", "skipped": True,
            "reason": "图谱不覆盖 brain", "detail": "中文", "median_conf": 0.0,
            "n_reliable": 0, "n_total": 0}
    en = _reasons_en({"overall_verdict": "WITH_CAVEATS", "gates": [gate],
                      "reasons": ["REFERENCE_TRANSFER: 中文"]})
    assert len(en) == 1 and "REFERENCE_TRANSFER" in en[0]
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in en[0]), en[0]
    assert "transfer.model" in en[0]


def _run_with_transfer(tmp_path: Path, summary: dict | None) -> Path:
    run = tmp_path / "run"
    out = run / "evaluation"
    out.mkdir(parents=True)
    if summary is not None:
        (run / "transfer").mkdir()
        (run / "transfer" / "labeltransfer_summary.json").write_text(
            json.dumps(summary, ensure_ascii=False), encoding="utf-8")
    return out


def test_reference_transfer_gate_reports_why_not_used(ev, tmp_path) -> None:
    # 组织不匹配被跳过（强制 Kidney 图谱到 6K 脑的实测形状）
    out = _run_with_transfer(tmp_path / "a", {
        "model": "Adult_Human_Kidney.pkl", "n_models_used": 0,
        "informative": False, "skipped_reason": "图谱不覆盖 brain",
        "n_clusters_total": 0, "n_clusters_with_evidence": 0})
    g = ev.reference_transfer_gate(out)
    assert g["gate"] == "REFERENCE_TRANSFER" and g["level"] == "WARN"
    assert g["skipped"] is True and "图谱不覆盖 brain" in g["detail"]
    assert "transfer.model" in g["detail"]
    # 跑了但置信度低（WTx r=0.5 形状）
    out2 = _run_with_transfer(tmp_path / "b", {
        "model": "Cells_Adult_Breast.pkl", "n_models_used": 1,
        "informative": False, "n_reliable_clusters": 0, "n_clusters_total": 6,
        "median_cell_confidence": 0.08})
    g2 = ev.reference_transfer_gate(out2)
    assert g2["level"] == "WARN" and g2["skipped"] is False
    assert "0/6" in g2["detail"]
    # 正常可用 → PASS
    out3 = _run_with_transfer(tmp_path / "c", {
        "model": "Adult_Human_MTG.pkl", "n_models_used": 2,
        "informative": True, "n_reliable_clusters": 13, "n_clusters_total": 15,
        "median_cell_confidence": 0.99})
    assert ev.reference_transfer_gate(out3)["level"] == "PASS"
    # 没有 transfer 产物（用户选 marker_only / 老任务）→ 不产生闸门
    assert ev.reference_transfer_gate(_run_with_transfer(tmp_path / "d", None)) is None


def test_reference_transfer_reason_is_english() -> None:
    from cosmx_platform.services.chartdata import _reasons_en

    gate = {"gate": "REFERENCE_TRANSFER", "level": "WARN", "skipped": True,
            "reason": "图谱不覆盖 brain", "detail": "中文", "median_conf": 0.0,
            "n_reliable": 0, "n_total": 0}
    en = _reasons_en({"overall_verdict": "WITH_CAVEATS", "gates": [gate],
                      "reasons": ["REFERENCE_TRANSFER: 中文"]})
    assert len(en) == 1 and "REFERENCE_TRANSFER" in en[0]
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in en[0]), en[0]
    assert "transfer.model" in en[0]


@pytest.fixture(scope="module")
def annot_mod():
    if str(CODE) not in sys.path:
        sys.path.insert(0, str(CODE))
    spec = importlib.util.spec_from_file_location(
        "_annot_reliability", CODE / "cosmx_annotate.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_expected_lineage_check_separates_causes(annot_mod) -> None:
    """WTx r=0.5 实测形状：T_NK 8 个 marker 只剩 CD3G 可用、无簇叫 T_NK。"""
    table = {"Epithelial": [], "T_NK": [], "B": [], "Myeloid": []}
    assayable = {"Epithelial": ["EPCAM", "KRT8"], "Myeloid": ["CD68", "LYZ"]}
    detail = {
        "T_NK": {"present": ["CD3D", "CD3E", "CD3G", "CD2", "NKG7", "GZMA", "TRAC", "IL7R"],
                 "usable": ["CD3G"]},
        "B": {"present": []},
        "Myeloid": {"present": ["CD68", "LYZ"]},
        "Epithelial": {"present": ["EPCAM", "KRT8"]},
    }
    labels = {"0": "Epithelial", "1": "Myeloid"}
    sizes = {"0": 5000, "1": 500}
    out = annot_mod.expected_lineages_check(
        ["Epithelial", "T_NK", "B", "Myeloid", "T-cells"], table, assayable,
        detail, labels, sizes, min_markers=2)
    it = out["items"]
    assert it["Epithelial"]["status"] == "detected" and it["Epithelial"]["n_cells"] == 5000
    assert it["T_NK"]["status"] == "markers_diluted"
    assert it["T_NK"]["n_clusters"] == 0 and len(it["T_NK"]["usable_markers"]) == 1
    assert "cluster.resolution" in it["T_NK"]["advice"]
    assert it["B"]["status"] == "panel_limited"
    assert "人工复核" in it["B"]["advice"]
    assert it["Myeloid"]["status"] == "detected"
    assert it["T-cells"]["status"] == "unknown_lineage"


def _run_with_expected(tmp_path: Path, expected: dict | None) -> Path:
    run = tmp_path / "run"
    out = run / "evaluation"
    (run / "annot").mkdir(parents=True)
    out.mkdir()
    summ = {"expected_lineages": expected} if expected is not None else {}
    (run / "annot" / "annotation_summary.json").write_text(
        json.dumps(summ, ensure_ascii=False), encoding="utf-8")
    return out


def test_expected_lineage_gate_warns_on_diluted(ev, tmp_path) -> None:
    items = {
        "T_NK": {"canonical": "T_NK", "status": "markers_diluted", "n_clusters": 0,
                 "usable_markers": ["CD3G"],
                 "present_in_panel": 8, "advice": "建议提高 cluster.resolution 重跑后复查"},
        "Epithelial": {"canonical": "Epithelial", "status": "detected",
                       "n_clusters": 3, "usable_markers": ["EPCAM", "KRT8"],
                       "present_in_panel": 2, "advice": ""},
    }
    g = ev.expected_lineage_gate(_run_with_expected(tmp_path / "a", {"items": items}))
    assert g["gate"] == "EXPECTED_LINEAGE" and g["level"] == "WARN"
    assert g["n_requested"] == 2 and g["n_missing"] == 1
    assert g["suggest"] == "raise_resolution"
    assert "T_NK" in g["detail"] and "cluster.resolution" in g["detail"]
    # 全部检出 → PASS
    ok = {"Epithelial": items["Epithelial"]}
    g2 = ev.expected_lineage_gate(_run_with_expected(tmp_path / "b", {"items": ok}))
    assert g2["level"] == "PASS"
    # 没有声明 → 不产生闸门
    assert ev.expected_lineage_gate(_run_with_expected(tmp_path / "c", None)) is None


def test_expected_lineage_reason_is_english() -> None:
    from cosmx_platform.services.chartdata import _reasons_en

    gate = {"gate": "EXPECTED_LINEAGE", "level": "WARN", "n_requested": 2, "n_missing": 1,
            "detail": "中文", "items": [
                {"name": "T_NK", "status": "markers_diluted", "n_usable": 1,
                 "n_present": 8, "n_clusters": 0},
                {"name": "Epithelial", "status": "detected", "n_usable": 2,
                 "n_present": 2, "n_clusters": 3}]}
    en = _reasons_en({"overall_verdict": "WITH_CAVEATS", "gates": [gate],
                      "reasons": ["EXPECTED_LINEAGE: 中文"]})
    assert len(en) == 1 and "EXPECTED_LINEAGE" in en[0]
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in en[0]), en[0]
    assert "T_NK" in en[0] and "cluster.resolution" in en[0]


def _run_with_design(tmp_path: Path, design: dict | None) -> Path:
    run = tmp_path / "run"
    (run / "integration").mkdir(parents=True)
    out = run / "evaluation"
    out.mkdir()
    if design is not None:
        (run / "integration" / "integration_summary.json").write_text(
            json.dumps({"design_check": design}, ensure_ascii=False), encoding="utf-8")
    return out


def test_design_confounding_gate_warns_on_single_sample_per_group(ev, tmp_path) -> None:
    design = {"confounded": True, "batch_key": "chip",
              "n_batches_per_group": {"HET": 1, "KO": 1},
              "group_batch_disjoint": True,
              "detail": "HET: 1 个样本 / 1 个独立批次；KO: 1 个样本 / 1 个独立批次"}
    g = ev.design_confounding_gate(_run_with_design(tmp_path / "a", design))
    assert g["gate"] == "DESIGN_CONFOUNDING" and g["level"] == "WARN"
    assert g["confounded"] is True
    assert "1 个独立批次" in g["detail"] and "组间差异" in g["detail"]
    # 每组多个独立批次 → PASS（批次数写在 detail 里）
    design2 = {"confounded": False, "batch_key": "chip",
               "n_batches_per_group": {"HET": 5, "KO": 5},
               "group_batch_disjoint": True,
               "detail": "HET: 5 个样本 / 5 个独立批次；KO: 5 个样本 / 5 个独立批次"}
    g2 = ev.design_confounding_gate(_run_with_design(tmp_path / "b", design2))
    assert g2["level"] == "PASS" and g2["confounded"] is False
    # 没有 design_check（老任务/未登记分组）不产生误报
    assert ev.design_confounding_gate(_run_with_design(tmp_path / "c", None)) is None


def test_design_confounding_reason_is_english() -> None:
    from cosmx_platform.services.chartdata import _reasons_en

    gate = {"gate": "DESIGN_CONFOUNDING", "level": "WARN", "detail": "中文",
            "confounded": True, "n_batches_per_group": {"HET": 1, "KO": 1}}
    en = _reasons_en({"overall_verdict": "WITH_CAVEATS", "gates": [gate],
                      "reasons": ["DESIGN_CONFOUNDING: 中文"]})
    assert len(en) == 1 and "DESIGN_CONFOUNDING" in en[0]
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in en[0]), en[0]
    assert "HET 1" in en[0] and "add independent" in en[0].lower()


def _run_with_design(tmp_path: Path, design: dict | None) -> Path:
    run = tmp_path / "run"
    (run / "integration").mkdir(parents=True)
    out = run / "evaluation"
    out.mkdir()
    if design is not None:
        (run / "integration" / "integration_summary.json").write_text(
            json.dumps({"design_check": design}, ensure_ascii=False), encoding="utf-8")
    return out


def test_design_confounding_gate_warns_on_single_sample_per_group(ev, tmp_path) -> None:
    design = {"confounded": True, "batch_key": "chip",
              "n_batches_per_group": {"HET": 1, "KO": 1},
              "group_batch_disjoint": True,
              "detail": "HET: 1 个样本 / 1 个独立批次；KO: 1 个样本 / 1 个独立批次"}
    g = ev.design_confounding_gate(_run_with_design(tmp_path / "a", design))
    assert g["gate"] == "DESIGN_CONFOUNDING" and g["level"] == "WARN"
    assert g["confounded"] is True
    assert "1 个独立批次" in g["detail"] and "组间差异" in g["detail"]
    # 每组多个独立批次 → PASS（批次数写在 detail 里）
    design2 = {"confounded": False, "batch_key": "chip",
               "n_batches_per_group": {"HET": 5, "KO": 5},
               "group_batch_disjoint": True,
               "detail": "HET: 5 个样本 / 5 个独立批次；KO: 5 个样本 / 5 个独立批次"}
    g2 = ev.design_confounding_gate(_run_with_design(tmp_path / "b", design2))
    assert g2["level"] == "PASS" and g2["confounded"] is False
    # 没有 design_check（老任务/未登记分组）不产生误报
    assert ev.design_confounding_gate(_run_with_design(tmp_path / "c", None)) is None


def test_design_confounding_reason_is_english() -> None:
    from cosmx_platform.services.chartdata import _reasons_en

    gate = {"gate": "DESIGN_CONFOUNDING", "level": "WARN", "detail": "中文",
            "confounded": True, "n_batches_per_group": {"HET": 1, "KO": 1}}
    en = _reasons_en({"overall_verdict": "WITH_CAVEATS", "gates": [gate],
                      "reasons": ["DESIGN_CONFOUNDING: 中文"]})
    assert len(en) == 1 and "DESIGN_CONFOUNDING" in en[0]
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in en[0]), en[0]
    assert "HET 1" in en[0] and "add independent" in en[0].lower()


def _run_with_adjudication(tmp_path: Path, rows: list[dict]) -> Path:
    run = tmp_path / "run"
    (run / "adjudicate").mkdir(parents=True)
    out = run / "evaluation"
    out.mkdir()
    import pandas as pd
    pd.DataFrame(rows).to_csv(run / "adjudicate" / "adjudication.csv", index=False)
    return out


def test_adjudication_conflict_gate_warns_and_is_silent_when_clean(ev, tmp_path) -> None:
    out = _run_with_adjudication(tmp_path / "a", [
        {"leiden": "0", "n": 765, "marker_label": "Epithelial", "marker_margin": 0.406,
         "transfer_label": "Oligo_4", "transfer_share": 0.94, "final": "Epithelial",
         "tier": "conflict", "note": "marker=Epithelial vs transfer=Oligodendrocyte"},
        {"leiden": "1", "n": 4396, "marker_label": "Oligodendrocyte", "marker_margin": 0.7,
         "transfer_label": "Oligo_4", "transfer_share": 0.95, "final": "Oligodendrocyte",
         "tier": "high", "note": ""},
    ])
    g = ev.adjudication_conflict_gate(out)
    assert g["gate"] == "ADJUDICATION_CONFLICT" and g["level"] == "WARN"
    assert g["n_conflict_clusters"] == 1 and g["n_conflict_cells"] == 765
    assert g["share"] == pytest.approx(765 / 5161, abs=1e-4)
    assert "人工复核" in g["detail"] and "Epithelial" in g["detail"]
    # 干净结果（无冲突簇）不产生闸门
    out2 = _run_with_adjudication(tmp_path / "b", [
        {"leiden": "0", "n": 100, "marker_label": "Neuron", "marker_margin": 2.0,
         "transfer_label": "Neuron", "transfer_share": 1.0, "final": "Neuron",
         "tier": "high", "note": ""}])
    assert ev.adjudication_conflict_gate(out2) is None
    assert ev.adjudication_conflict_gate(tmp_path / "missing" / "evaluation") is None


def test_adjudication_conflict_reason_is_english() -> None:
    from cosmx_platform.services.chartdata import _reasons_en

    gate = {"gate": "ADJUDICATION_CONFLICT", "level": "WARN", "detail": "中文",
            "n_conflict_clusters": 1, "n_conflict_cells": 765, "share": 0.128,
            "clusters": [{"leiden": "0", "n": 765, "marker": "Epithelial",
                          "marker_margin": 0.41,
                          "transfer": "marker=Epithelial vs transfer=Oligodendrocyte"}]}
    en = _reasons_en({"overall_verdict": "WITH_CAVEATS", "gates": [gate],
                      "reasons": ["ADJUDICATION_CONFLICT: 中文"]})
    assert len(en) == 1 and "ADJUDICATION_CONFLICT" in en[0]
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in en[0]), en[0]
    assert "765" in en[0] and "manual review" in en[0]


def _run_with_adjudication(tmp_path: Path, rows: list[dict]) -> Path:
    run = tmp_path / "run"
    (run / "adjudicate").mkdir(parents=True)
    out = run / "evaluation"
    out.mkdir()
    import pandas as pd
    pd.DataFrame(rows).to_csv(run / "adjudicate" / "adjudication.csv", index=False)
    return out


def test_adjudication_conflict_gate_warns_and_is_silent_when_clean(ev, tmp_path) -> None:
    out = _run_with_adjudication(tmp_path / "a", [
        {"leiden": "0", "n": 765, "marker_label": "Epithelial", "marker_margin": 0.406,
         "transfer_label": "Oligo_4", "transfer_share": 0.94, "final": "Epithelial",
         "tier": "conflict", "note": "marker=Epithelial vs transfer=Oligodendrocyte"},
        {"leiden": "1", "n": 4396, "marker_label": "Oligodendrocyte", "marker_margin": 0.7,
         "transfer_label": "Oligo_4", "transfer_share": 0.95, "final": "Oligodendrocyte",
         "tier": "high", "note": ""},
    ])
    g = ev.adjudication_conflict_gate(out)
    assert g["gate"] == "ADJUDICATION_CONFLICT" and g["level"] == "WARN"
    assert g["n_conflict_clusters"] == 1 and g["n_conflict_cells"] == 765
    assert g["share"] == pytest.approx(765 / 5161, abs=1e-4)
    assert "人工复核" in g["detail"] and "Epithelial" in g["detail"]
    # 干净结果（无冲突簇）不产生闸门
    out2 = _run_with_adjudication(tmp_path / "b", [
        {"leiden": "0", "n": 100, "marker_label": "Neuron", "marker_margin": 2.0,
         "transfer_label": "Neuron", "transfer_share": 1.0, "final": "Neuron",
         "tier": "high", "note": ""}])
    assert ev.adjudication_conflict_gate(out2) is None
    assert ev.adjudication_conflict_gate(tmp_path / "missing" / "evaluation") is None


def test_adjudication_conflict_reason_is_english() -> None:
    from cosmx_platform.services.chartdata import _reasons_en

    gate = {"gate": "ADJUDICATION_CONFLICT", "level": "WARN", "detail": "中文",
            "n_conflict_clusters": 1, "n_conflict_cells": 765, "share": 0.128,
            "clusters": [{"leiden": "0", "n": 765, "marker": "Epithelial",
                          "marker_margin": 0.41,
                          "transfer": "marker=Epithelial vs transfer=Oligodendrocyte"}]}
    en = _reasons_en({"overall_verdict": "WITH_CAVEATS", "gates": [gate],
                      "reasons": ["ADJUDICATION_CONFLICT: 中文"]})
    assert len(en) == 1 and "ADJUDICATION_CONFLICT" in en[0]
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in en[0]), en[0]
    assert "765" in en[0] and "manual review" in en[0]


def _run_depth_case(tmp_path: Path, rows: list[dict], counts_by_cluster: dict,
                    ratio_tr: float = 0.8) -> Path:
    """构造 run：adjudicate.csv + transfer/labeltransfer_by_cluster.csv + annot h5ad。

    counts_by_cluster: {leiden: (簇内中位 counts, 细胞数)}（同簇细胞 counts 相同）。
    """
    import anndata as ad
    import numpy as np
    import pandas as pd

    run = tmp_path / "run"
    (run / "adjudicate").mkdir(parents=True)
    (run / "transfer").mkdir(parents=True)
    (run / "annot").mkdir(parents=True)
    out = run / "evaluation"
    out.mkdir()
    pd.DataFrame(rows).to_csv(run / "adjudicate" / "adjudication.csv", index=False)
    tr = [{"leiden": r["leiden"], "coarse": r.get("_coarse", ""),
           "share": ratio_tr, "label": r.get("transfer_label", "")} for r in rows]
    pd.DataFrame(tr).to_csv(run / "transfer" / "labeltransfer_by_cluster.csv", index=False)
    obs_idx, leiden, cnt = [], [], []
    k = 0
    for cl, (med, n_cells) in counts_by_cluster.items():
        for _ in range(n_cells):
            obs_idx.append(f"c{k}")
            leiden.append(str(cl))
            cnt.append(float(med))
            k += 1
    a = ad.AnnData(X=np.zeros((len(obs_idx), 2), dtype=np.float32),
                   obs=pd.DataFrame({"leiden": pd.Categorical(leiden, categories=sorted(set(leiden))),
                                     "nCount_RNA": cnt}, index=obs_idx),
                   var=pd.DataFrame(index=["g1", "g2"]))
    a.write_h5ad(run / "annot" / "adata_annotated.h5ad")
    return out


def test_low_depth_override_gate_warns_only_on_shallow_cluster(ev, tmp_path) -> None:
    # 复现 6K r2.0 簇 1 形态：marker Epithelial(margin .68) 覆盖 transfer Oligodendrocyte；
    # 簇整体低深度（215 vs 全局 607=35%）；另有一个正常深度的覆盖簇（1672）不应被点名
    rows = [
        {"leiden": "1", "n": 8430, "marker_label": "Epithelial", "marker_margin": 0.683,
         "transfer_label": "Oligo_4", "transfer_share": 0.752, "final": "Epithelial",
         "tier": "high", "_coarse": "Oligodendrocyte"},
        {"leiden": "15", "n": 3600, "marker_label": "Neuron", "marker_margin": 1.185,
         "transfer_label": "Oligo_4", "transfer_share": 0.864, "final": "Neuron",
         "tier": "high", "_coarse": "Oligodendrocyte"},
        {"leiden": "2", "n": 1000, "marker_label": "Oligodendrocyte", "marker_margin": 1.0,
         "transfer_label": "Oligo_4", "transfer_share": 0.9, "final": "Oligodendrocyte",
         "tier": "high", "_coarse": "Oligodendrocyte"},
    ]
    out = _run_depth_case(tmp_path / "a", rows, {
        "1": (215, 900), "15": (1672, 600), "2": (610, 1500)})
    g = ev.adjudication_depth_gate(out)
    assert g is not None and g["gate"] == "LOW_DEPTH_OVERRIDE" and g["level"] == "WARN"
    assert g["n_clusters"] == 1 and g["n_cells"] == 8430
    assert g["clusters"][0]["leiden"] == "1"
    assert g["clusters"][0]["depth_ratio"] == pytest.approx(215 / 610.0, abs=0.01)
    assert "簇 1" in g["detail"] and "人工" not in g["detail"] or "人工核对" in g["detail"]
    assert "Epithelial" in g["detail"] and "Oligodendrocyte" in g["detail"]
    # 深度正常时（>=50% 全局中位）不告警
    out2 = _run_depth_case(tmp_path / "b", rows, {
        "1": (500, 900), "15": (1672, 600), "2": (610, 1500)})
    assert ev.adjudication_depth_gate(out2) is None
    # 与转移一致（没有覆盖）也不告警
    rows3 = [{"leiden": "1", "n": 8430, "marker_label": "Oligodendrocyte",
              "marker_margin": 1.0, "transfer_label": "Oligo_4", "transfer_share": 0.9,
              "final": "Oligodendrocyte", "tier": "high", "_coarse": "Oligodendrocyte"}]
    out3 = _run_depth_case(tmp_path / "c", rows3, {"1": (100, 200)})
    assert ev.adjudication_depth_gate(out3) is None
    # 缺文件不炸
    assert ev.adjudication_depth_gate(tmp_path / "missing" / "evaluation") is None


def test_low_depth_override_reason_is_english() -> None:
    from cosmx_platform.services.chartdata import _reasons_en

    gate = {"gate": "LOW_DEPTH_OVERRIDE", "level": "WARN", "detail": "中文",
            "n_clusters": 1, "n_cells": 8430, "share": 0.041,
            "global_median_counts": 607,
            "clusters": [{"leiden": "1", "n": 8430, "marker": "Epithelial",
                          "marker_margin": 0.68, "coarse": "Oligodendrocyte",
                          "transfer": "Oligo_4", "transfer_share": 0.75,
                          "cluster_median_counts": 215, "depth_ratio": 0.35}]}
    en = _reasons_en({"overall_verdict": "WITH_CAVEATS", "gates": [gate],
                      "reasons": ["LOW_DEPTH_OVERRIDE: 中文"]})
    assert len(en) == 1 and "LOW_DEPTH_OVERRIDE" in en[0]
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in en[0]), en[0]
    assert "8430" in en[0] and "35%" in en[0] and "Oligodendrocyte" in en[0]
