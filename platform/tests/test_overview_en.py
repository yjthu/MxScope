# -*- coding: utf-8 -*-
"""英文界面的评估理由（``reasons_en``）不能是中文。

问题现场：切到 EN 后，结果页 ``WITH_CAVEATS`` 下面那段说明还是中文——原因不是
翻译表漏 key，而是 evaluation.json 里的 ``reasons`` 是后端拼的中文句子（带数字与
样本名），前端逐句翻译根本匹配不上。现在由 ``chartdata`` 用结构化字段重建英文。
"""
from __future__ import annotations


def test_overview_reasons_en_are_english() -> None:
    from cosmx_platform.services.chartdata import _reasons_en

    ev = {
        "overall_verdict": "WITH_CAVEATS",
        "thresholds": {"min_counts": 100},
        "sample_coverage": {"available": False, "warning": False},
        "coordinate_convention": {"sign_x": 1, "sign_y": -1, "y_mirrored": True},
        "depth": {"median_counts": 52, "frac_cells_below_min": 0.723,
                  "source": "qc_summary.json"},
        "negative_control": {
            "pattern": "contiguous", "n_flagged": 23, "n_fov": 80,
            "share_flagged": 0.287, "threshold": 0.101, "ratio_median": 0.034,
            "ratio_max": 0.788, "actionable": True,
            "region": {"x_pct": [17, 94], "y_pct": [55, 95]},
            "components_baseline": 12,
            "qc": {"flagged_retention": 0.0, "other_retention": 0.248,
                   "flagged_kept_share": 0.021},
        },
        "gates": [
            {"gate": "SAMPLE_COVERAGE", "level": "UNKNOWN",
             "detail": "未找到 FOVindexing.csv；无法检查样本标注覆盖率"},
            {"gate": "COORDINATES", "level": "PASS", "detail": "符号 x=+1, y=-1（镜像）"},
            {"gate": "DEPTH", "level": "WARN",
             "detail": "中位 counts 52 < 100，72.3% 原始细胞低于阈值"},
            {"gate": "NEGATIVE_CONTROL", "level": "WARN",
             "detail": "负对照/基因计数比值 23/80 个 FOV（28.7%）超过阈值 0.101"},
        ],
        "reasons": [
            "SAMPLE_COVERAGE: 未找到 FOVindexing.csv；无法检查样本标注覆盖率",
            "DEPTH: 中位 counts 52 < 100，72.3% 原始细胞低于阈值",
            "NEGATIVE_CONTROL: 负对照/基因计数比值 23/80 个 FOV（28.7%）超过阈值 0.101",
            "敏感谱系 1/3: Epithelial, Myeloid",
        ],
    }
    en = _reasons_en(ev)
    assert len(en) == len(ev["reasons"])
    for line in en:
        assert not any("\u4e00" <= ch <= "\u9fff" for ch in line), line
    assert "FOVindexing.csv not found" in en[0]
    assert "52 < 100" in en[1] and "72.3%" in en[1]
    assert "23/80" in en[2] and "block" in en[2]
    assert "Sensitive lineages 1/3" in en[3]


def test_legacy_gate_reasons_have_english_fallbacks() -> None:
    """AREA_CONSISTENCY / MARKER_AMBIGUITY / PLATFORM_RELATIVE 也要有英文。

    这三条在真实数据上会直接决定 WITH_CAVEATS（WTx 全量、D4 10-FOV 的 AREA_CONSISTENCY
    都出现过）。以前没写英文重建，英文界面的 reasons 会原样退回中文整句。
    老任务没有结构化字段，所以同时验证「只有中文 detail」时的回退解析。
    """
    from cosmx_platform.services.chartdata import _reasons_en

    ev = {
        "overall_verdict": "WITH_CAVEATS",
        "gates": [
            {"gate": "AREA_CONSISTENCY", "level": "WARN",
             "detail": "Area/counts 异常 FOV 占比 20.4%（中位 4，最高 61）",
             "frac_abnormal": 0.204, "ratio_median": 4.0, "ratio_max": 61.0, "n_fov": 392},
            {"gate": "MARKER_AMBIGUITY", "level": "WARN",
             "detail": "双谱系歧义异常 FOV 占比 18.0%（中位 0.050，最高 0.120）"},
            {"gate": "PLATFORM_RELATIVE", "level": "WARN",
             "detail": "neg 0.230 vs 基线 0.040 (5.8×)", "platform": "cosmx",
             "n_baseline_samples": 12, "items": []},
        ],
        "reasons": [
            "AREA_CONSISTENCY: Area/counts 异常 FOV 占比 20.4%（中位 4，最高 61）",
            "MARKER_AMBIGUITY: 双谱系歧义异常 FOV 占比 18.0%（中位 0.050，最高 0.120）",
            "PLATFORM_RELATIVE: neg 0.230 vs 基线 0.040 (5.8×)",
        ],
    }
    en = _reasons_en(ev)
    assert len(en) == 3
    for line in en:
        assert not any("\u4e00" <= ch <= "\u9fff" for ch in line), line
    assert "20.4%" in en[0] and "AREA_CONSISTENCY" in en[0]
    assert "18.0%" in en[1] and "0.050" in en[1]
    assert "0.230" in en[2] and "5.8x" in en[2]
