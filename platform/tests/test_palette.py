"""色板容量：类型变多时颜色必须仍然互不相同、且可复现。

这几条是「换样本 / 换注册表就撞色」那类问题的回归闸门——之前 ``palette(n)``
超过 8 类就从头循环，第 9 类和第 1 类同色。
"""
from __future__ import annotations

import sys
from pathlib import Path

CODE = Path(__file__).resolve().parents[2] / "code"
if str(CODE) not in sys.path:
    sys.path.insert(0, str(CODE))

from plotstyle import (  # noqa: E402
    PALETTE,
    _rgb,
    _rgb_dist,
    lineage_color,
    palette,
    warm_lineage_colors,
)


def test_palette_unique_up_to_40():
    for n in range(1, 41):
        cols = palette(n)
        assert len(cols) == n, f"palette({n}) 长度不对：{len(cols)}"
        assert len(set(cols)) == n, f"palette({n}) 有重复颜色"


def test_palette_keeps_brand_colors_first():
    assert palette(8) == PALETTE
    assert palette(0) == []


def test_many_lineages_get_distinct_colors():
    names = ["Epithelial", "Fibroblast", "Endothelial", "T_NK", "B", "Plasma",
             "Myeloid", "SmoothMuscle_Pericyte", "Proliferating", "Unresolved"]
    names += [f"Subtype_{i:02d}" for i in range(20)]
    warm_lineage_colors(names)
    cols = [lineage_color(n) for n in names]
    assert len(set(cols)) == len(cols), "30 个谱系里有重复颜色"
    # 两两之间至少看得出差别（RGB 欧氏距离）
    worst = min(_rgb_dist(_rgb(a), _rgb(b))
                for i, a in enumerate(cols) for b in cols[i + 1:])
    assert worst >= 30, f"最小色差只有 {worst:.1f}，太接近"


def test_lineage_color_is_stable_and_pinned():
    assert lineage_color("Epithelial") == PALETTE[0]
    assert lineage_color("未定类") == lineage_color("Unresolved")
    first = lineage_color("SomeNewType")
    assert lineage_color("some new type") == first, "同一类型的两种写法应同色"
    assert lineage_color("SomeNewType") == first, "同名必须永远同色"
