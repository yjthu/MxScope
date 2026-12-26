"""Panel 覆盖矩阵：这份基因面板能判到什么分辨率。

这张矩阵存在的理由：1K panel 上肾脏亚型的 marker 一个都没测，用户看到
「全是 Epithelial、没有亚型」会以为算法不行。矩阵把「数据上限」和「算法结论」
分开，报告与预检都据此写话。
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

CODE = Path(__file__).resolve().parents[2] / "code"
if str(CODE) not in sys.path:
    sys.path.insert(0, str(CODE))

import panel_coverage as pc  # noqa: E402
import tissue_markers as tm  # noqa: E402


KIDNEY_SUBTYPE_TOTAL = sum(len(s) for s in tm.TISSUE_PANELS["kidney"].values())


def test_empty_panel_calls_nothing() -> None:
    cov = pc.matrix([], "human")
    assert cov["n_panel_genes"] == 0
    assert all(not v["measurable"] for v in cov["lineages"].values())
    kidney = cov["tissues"]["kidney"]
    assert kidney["n_measurable"] == 0
    assert kidney["n_subtypes"] == KIDNEY_SUBTYPE_TOTAL
    assert "可判 0/" in pc.one_line(cov, "kidney")


def test_only_ccrcc_markers_makes_only_ccrcc_measurable() -> None:
    """1K 肾脏 panel 的真实处境：只有 ccRCC 凑得出 2 个 marker。"""
    cov = pc.matrix(["NDUFA4L2", "VEGFA", "HIF1A"], "human")
    kidney = cov["tissues"]["kidney"]
    flat = {n: r for rows in kidney["parents"].values() for n, r in rows.items()}
    assert flat["ccRCC_tumor"]["measurable"] is True
    assert flat["PT_proximal_tubule"]["measurable"] is False
    assert flat["Podocyte"]["present"] == []
    assert kidney["n_measurable"] == 1
    line = pc.one_line(cov, "kidney")
    assert "ccRCC_tumor" in line and "1/" in line


def test_single_marker_is_not_enough() -> None:
    """一个 marker 就能判亚型的话，注释阶段会靠单基因下结论。"""
    cov = pc.matrix(["NPHS1"], "human")
    pod = cov["tissues"]["kidney"]["parents"]["Epithelial"]["Podocyte"]
    assert pod["n_present"] == 1 and pod["measurable"] is False
    assert pod["missing"]  # 缺的要列出来，报告要能说「缺哪几个」


def test_match_is_case_insensitive_and_keeps_panel_spelling() -> None:
    """CosMx 导出是全大写，marker 表按符号惯例写；名字对不上就等于没测。"""
    cov = pc.matrix(["nphs1", "Nphs2", "PODXL"], "human")
    pod = cov["tissues"]["kidney"]["parents"]["Epithelial"]["Podocyte"]
    assert pod["measurable"] is True
    assert sorted(pod["present"]) == ["Nphs2", "PODXL", "nphs1"]


def test_species_fix_applies_for_mouse() -> None:
    """鼠的 Cyp3a11 与人的 CYP3A4 不同名，覆盖矩阵必须按物种换名后再算。"""
    human = pc.matrix(["CYP3A4", "ALB"], "human")["tissues"]["liver"]
    mouse = pc.matrix(["Cyp3a11", "Alb"], "mouse")["tissues"]["liver"]
    h_hep = human["parents"]["Epithelial"]["Hepatocyte"]
    m_hep = mouse["parents"]["Epithelial"]["Hepatocyte"]
    assert h_hep["measurable"] and m_hep["measurable"]
    # 人 panel 上的 CYP3A4 在鼠表里换成 Cyp3a11，不能拿来直接匹配人名的表
    assert pc.matrix(["CYP3A4", "ALB"], "mouse")["tissues"]["liver"][
        "parents"]["Epithelial"]["Hepatocyte"]["n_present"] == 1


def test_matrix_covers_every_tissue_and_is_json_dumpable() -> None:
    cov = pc.matrix(["EPCAM", "CDH1", "COL1A1"], "human")
    assert set(cov["tissues"]) == set(tm.TISSUE_PANELS)
    json.dumps(cov)  # 要能原样写进 manifest
    # 不给组织时只讲粗谱系；给了表里没有的组织要明说「没有内置亚型面板」，
    # 不然读者会以为亚型也没问题
    assert pc.one_line(cov, "") == "粗谱系可判 1/8"
    assert "不在组织表里" in pc.one_line(cov, "不存在的组织")


def test_read_panel_genes_drops_ids_and_controls(tmp_path: Path) -> None:
    import gzip

    f = tmp_path / "exprMat_file.csv.gz"
    header = ["fov", "cell_ID", "EPCAM", "CDH1", "Negative1", "NegPrb2",
              "SystemControl3"]
    with gzip.open(f, "wt", encoding="utf-8", newline="") as fh:
        fh.write(",".join(header) + "\n")
        fh.write(",".join(["1", "c1", "3", "1", "0", "0", "0"]) + "\n")
    assert pc.read_panel_genes(f) == ["EPCAM", "CDH1"]


def test_read_panel_genes_from_plain_list(tmp_path: Path) -> None:
    f = tmp_path / "genes.txt"
    f.write_text("EPCAM\n\nCDH1\n", encoding="utf-8")
    assert pc.read_panel_genes(f) == ["EPCAM", "CDH1"]


def test_unknown_panel_has_no_subtype_note() -> None:
    cov = pc.matrix(["EPCAM", "CDH1", "COL1A1"], "human")
    assert "没有内置亚型面板" in pc.one_line(cov, "gallbladder")
