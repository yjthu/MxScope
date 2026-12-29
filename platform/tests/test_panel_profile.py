"""Panel 档位 × 阈值匹配：只看比值，不给「推荐阈值」。

用户的判断是这件事的设计前提：**换一份样本，counts 分布就变**，所以任何
固定推荐值都会在别的样本上变成错的。这里钉住四条：
  1. 有厂商官方口径的档位（WTx 的 2^8=256）以官方为准，不套 1K 的「2 倍中位」；
  2. 没有官方口径的档位才用比值，且比值按**本任务**中位算；
  3. 未知档位不给判断（宁可沉默，也不编一个参照）；
  4. 结论里必须能看出「这是按本次分布算的」。
"""
from __future__ import annotations

import pytest

from cosmx_platform.services import panel_profile as pp


def test_1k_at_habit_ratio_is_not_flagged() -> None:
    r = pp.assess(n_genes=1000, median_counts=52, median_genes=40,
                  min_counts=100, min_genes=20)
    assert r["panel_key"] == "1k"
    assert r["verdict"] == "habit" and r["tone"] == "ok"
    assert r["ratio"] == 1.92
    assert r["habit_counts"] == 104        # 中位 2 倍
    assert r["warn"] == ""                 # 正常时第 7 章不多说一句


def test_wtx_with_1k_threshold_is_flagged() -> None:
    """WTx 上沿用 100 counts：比值 0.04，且低于官方 2^8 口径。"""
    r = pp.assess(n_genes=18933, median_counts=2249, median_genes=1441,
                  min_counts=100, min_genes=20)
    assert r["verdict"] == "below_official" and r["tone"] == "warn"
    assert "256" in r["warn"] and "低于该口径" in r["warn"]
    # 官方口径档位不提供「2 倍中位」参照，否则会把真实浅测细胞砍掉
    assert r["habit_counts"] is None


def test_wtx_at_official_floor_is_accepted() -> None:
    r = pp.assess(n_genes=18933, median_counts=2249, median_genes=1441,
                  min_counts=256, min_genes=100)
    assert r["verdict"] == "official" and r["tone"] == "ok"
    assert r["warn"] == ""
    # 比值很低（0.11）但符合官方口径，不能被判成「偏松」
    assert r["ratio"] == 0.11


def test_wtx_way_above_median_is_tight() -> None:
    r = pp.assess(n_genes=18933, median_counts=2249, median_genes=1441,
                  min_counts=20000, min_genes=100)
    assert r["verdict"] == "tight" and "偏浅" in r["warn"]


def test_mid_panel_has_no_public_reference() -> None:
    r = pp.assess(n_genes=6000, median_counts=400, median_genes=200,
                  min_counts=400, min_genes=80)
    assert r["panel_key"] == "mid"
    assert r["ref_median_counts"] is None      # 没有就承认没有
    assert "没有可引用" in r["source"]


@pytest.mark.parametrize("n_genes", [None, 0, 300, 99999])
def test_unknown_panel_gives_no_verdict(n_genes) -> None:
    assert pp.assess(n_genes=n_genes, median_counts=50, median_genes=40,
                     min_counts=100, min_genes=20) == {}


def test_missing_distribution_degrades_to_unknown() -> None:
    r = pp.assess(n_genes=1000, median_counts=None, median_genes=None,
                  min_counts=100, min_genes=20)
    assert r["verdict"] == "unknown" and r["ratio"] is None


def test_floats_print_as_integers() -> None:
    """报告里出现 min_counts = 100.0 会像另一套参数。"""
    r = pp.assess(n_genes=1000, median_counts=52.0, median_genes=40.0,
                  min_counts=100.0, min_genes=20.0)
    assert r["min_counts"] == 100 and isinstance(r["min_counts"], int)
    assert r["median_counts"] == 52
