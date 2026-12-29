"""注释章的两份「解释」：逐簇分数与未定类成因。

未定类是这类数据里最大的类别（1K 肾脏 panel 实测 56% 细胞）。只给一个
Unresolved 标签，读者分不清是「panel 没判别信息」还是「两类混在一起」——
这两种情况的处置完全不同，所以报告必须把分数摆出来。
"""
from __future__ import annotations

import csv
from pathlib import Path

from cosmx_platform.services.report import _cluster_conf_rows, _unresolved_note


def _write(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def test_conf_rows_picks_top_two_and_recomputes_margin(tmp_path: Path) -> None:
    _write(tmp_path / "annot" / "cluster_scores.csv", [
        # 定类：上皮明显最高
        {"leiden": "0", "label": "Epithelial", "Epithelial": "0.39",
         "Fibroblast": "-0.20", "Myeloid": "-0.10", "margin": "0.59",
         "n_cells": "100", "manual_override": "0"},
        # 未定类：两类都低（连最高分都不到 0.5）
        {"leiden": "1", "label": "Unresolved", "Epithelial": "0.10",
         "Fibroblast": "-0.13", "Myeloid": "-0.30", "margin": "0.23",
         "n_cells": "200", "manual_override": "0"},
        # 未定类：分数够、但两类接近
        {"leiden": "2", "label": "Unresolved", "Epithelial": "2.10",
         "Fibroblast": "1.95", "Myeloid": "-0.5", "margin": "0.15",
         "n_cells": "300", "manual_override": "0"},
        {"leiden": "3", "label": "Myeloid", "Epithelial": "-0.4",
         "Fibroblast": "-0.2", "Myeloid": "1.80", "margin": "2.00",
         "n_cells": "50", "manual_override": "1"},
    ])
    rows = _cluster_conf_rows(tmp_path)
    assert len(rows) == 4
    c1 = next(r for r in rows if r["leiden"] == "1")
    assert (c1["top1"], c1["top2"]) == ("Epithelial", "Fibroblast")
    assert c1["s1"] == 0.10 and c1["margin"] == 0.23
    assert c1["override"] is False
    assert next(r for r in rows if r["leiden"] == "3")["override"] is True

    note = _unresolved_note(rows, 0.25)
    assert "2 个簇判为未定类" in note and "500" in note
    # 两种成因都要点到：只写「分数低」会把混合簇也说成没信息
    assert "没有判别信息" in note and "混合" in note


def test_conf_rows_tolerate_single_lineage_and_bad_cells(tmp_path: Path) -> None:
    _write(tmp_path / "annot" / "cluster_scores.csv", [
        {"leiden": "0", "label": "Epithelial", "Epithelial": "1.20",
         "margin": "1.20", "n_cells": "not-a-number", "manual_override": ""},
    ])
    rows = _cluster_conf_rows(tmp_path)
    assert rows[0]["top2"] == "" and rows[0]["margin"] is None
    assert rows[0]["n"] == 0          # 解析失败按 0，不抛异常


def test_no_unresolved_means_no_note(tmp_path: Path) -> None:
    _write(tmp_path / "annot" / "cluster_scores.csv", [
        {"leiden": "0", "label": "Epithelial", "Epithelial": "2.0",
         "Myeloid": "-1.0", "margin": "3.0", "n_cells": "10",
         "manual_override": "0"},
    ])
    assert _unresolved_note(_cluster_conf_rows(tmp_path), 0.25) == ""


def test_missing_file_returns_empty(tmp_path: Path) -> None:
    assert _cluster_conf_rows(tmp_path) == []


def _takeaways_with(spatial_s: dict) -> list[dict]:
    from cosmx_platform.services.report import _takeaways

    return _takeaways({}, {}, qc={"n_cells_kept": 100, "n_cells_raw": 200},
                       annotation={}, composition=[{"lineage": "X", "n": 1}],
                       verdict="REPORTABLE", transfer_usable=False,
                       spatial_s=spatial_s, stability=[])


def test_spatial_card_flags_insufficient() -> None:
    """只有一类谱系时，卡片不能说「最聚集 X」——那会被读成组织结论。"""
    rows = _takeaways_with({"status": "insufficient", "n_lineages": 1,
                            "n_edges": 12, "radius_um": 50,
                            "homophily_top": [{"lineage": "Epithelial", "ratio": 1.4}],
                            "top_enriched": []})
    card = next(r for r in rows if r["k"] == "空间邻域")
    assert "无从判断" in card["note"]
    assert card["tone"] == "muted"


def test_spatial_card_ignores_unresolved_pairs() -> None:
    """与未定类的富集是基线效应（正文也这么说），不能当「最强相邻」。"""
    rows = _takeaways_with({
        "status": "ok", "n_lineages": 2, "n_edges": 99, "radius_um": 50,
        "homophily_top": [{"lineage": "Epithelial", "ratio": 1.6}],
        "top_enriched": [
            {"lineage_a": "Epithelial", "lineage_b": "Unresolved", "z": 9.9},
        ]})
    card = next(r for r in rows if r["k"] == "空间邻域")
    assert "Unresolved" not in card["note"]
    assert "最聚集 Epithelial" in card["note"]


def test_spatial_card_reports_strongest_real_pair() -> None:
    rows = _takeaways_with({
        "status": "ok", "n_lineages": 3, "n_edges": 99, "radius_um": 40,
        "homophily_top": [{"lineage": "Epithelial", "ratio": 1.2}],
        "top_enriched": [
            {"lineage_a": "Epithelial", "lineage_b": "Unresolved", "z": 9.9},
            {"lineage_a": "Myeloid", "lineage_b": "Epithelial", "z": 3.4},
        ]})
    card = next(r for r in rows if r["k"] == "空间邻域")
    assert "Myeloid–Epithelial z=3.4" in card["note"]


def _takeaways_with(spatial_s: dict) -> list[dict]:
    from cosmx_platform.services.report import _takeaways

    return _takeaways({}, {}, qc={"n_cells_kept": 100, "n_cells_raw": 200},
                       annotation={}, composition=[{"lineage": "X", "n": 1}],
                       verdict="REPORTABLE", transfer_usable=False,
                       spatial_s=spatial_s, stability=[])


def test_spatial_card_flags_insufficient() -> None:
    """只有一类谱系时，卡片不能说「最聚集 X」——那会被读成组织结论。"""
    rows = _takeaways_with({"status": "insufficient", "n_lineages": 1,
                            "n_edges": 12, "radius_um": 50,
                            "homophily_top": [{"lineage": "Epithelial", "ratio": 1.4}],
                            "top_enriched": []})
    card = next(r for r in rows if r["k"] == "空间邻域")
    assert "无从判断" in card["note"]
    assert card["tone"] == "muted"


def test_spatial_card_ignores_unresolved_pairs() -> None:
    """与未定类的富集是基线效应（正文也这么说），不能当「最强相邻」。"""
    rows = _takeaways_with({
        "status": "ok", "n_lineages": 2, "n_edges": 99, "radius_um": 50,
        "homophily_top": [{"lineage": "Epithelial", "ratio": 1.6}],
        "top_enriched": [
            {"lineage_a": "Epithelial", "lineage_b": "Unresolved", "z": 9.9},
        ]})
    card = next(r for r in rows if r["k"] == "空间邻域")
    assert "Unresolved" not in card["note"]
    assert "最聚集 Epithelial" in card["note"]


def test_spatial_card_reports_strongest_real_pair() -> None:
    rows = _takeaways_with({
        "status": "ok", "n_lineages": 3, "n_edges": 99, "radius_um": 40,
        "homophily_top": [{"lineage": "Epithelial", "ratio": 1.2}],
        "top_enriched": [
            {"lineage_a": "Epithelial", "lineage_b": "Unresolved", "z": 9.9},
            {"lineage_a": "Myeloid", "lineage_b": "Epithelial", "z": 3.4},
        ]})
    card = next(r for r in rows if r["k"] == "空间邻域")
    assert "Myeloid–Epithelial z=3.4" in card["note"]


def test_calib_staleness_needs_all_three_fingerprints() -> None:
    """标定产物是不是本 revision 的：边距、阈值、簇数三样都要对得上。

    只比阈值和簇数会漏：实测演示任务里那份产物阈值同为 0.25、已解析簇数也恰好
    相同，但最小簇边距是 0.373（本 revision 是 0.01）——数据完全不同。
    """
    from cosmx_platform.services.report import _calib_is_stale

    rows = [
        {"leiden": "0", "label": "Epithelial", "margin": 1.67, "n": 10},
        {"leiden": "1", "label": "Myeloid", "margin": 2.60, "n": 10},
        {"leiden": "2", "label": "Unresolved", "margin": 0.01, "n": 10},
    ]
    fresh = {"current_min_margin": 0.25, "n_clusters_resolved": 2,
             "min_margin_observed": 0.01}
    assert _calib_is_stale(fresh, rows, 0.25) is False

    # 边距不同（其余两项相同）→ 陈旧
    old = {"current_min_margin": 0.25, "n_clusters_resolved": 2,
           "min_margin_observed": 0.373}
    assert _calib_is_stale(old, rows, 0.25) is True

    # 阈值改过 → 陈旧
    assert _calib_is_stale({**fresh, "current_min_margin": 0.20}, rows, 0.25) is True

    # 簇数不同 → 陈旧
    assert _calib_is_stale({**fresh, "n_clusters_resolved": 5}, rows, 0.25) is True

    # 字段缺失 / 类型不对 → 一律当陈旧（宁可少说一句，也别安错结论）
    assert _calib_is_stale({}, rows, 0.25) is True
    assert _calib_is_stale({"min_margin_observed": None}, rows, 0.25) is True
