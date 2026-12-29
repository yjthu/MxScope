"""蛋白单模态（归一化 / 聚类 / 规则分型）的口径测试。

这里不追求「跑出好看的簇」，而是钉住三件会影响结论的事：

1. CLR 归一化真的去掉了**细胞整体亮度**、保留了**细胞内相对高低**；
2. 分型判不出来时必须写 Unresolved（和 RNA 侧「边距不足标未定类」同一原则）；
3. 聚类输出的三样东西（簇、UMAP、簇数）形状一致，能被下游直接消费。
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from cosmx_platform.services import protein


def _norm_matrix() -> pd.DataFrame:
    """两个簇：A 高 EpCAM，B 高 CD68，C 全是背景，D 两个都中等（应判不出）。"""
    rows = []
    idx = []
    for tag, spec in {
        "A": {"EpCAM": 8.0, "CD68": 1.0, "CD3": 1.0, "Vimentin": 2.0},
        "B": {"EpCAM": 1.0, "CD68": 8.0, "CD3": 1.0, "Vimentin": 2.0},
        "C": {"EpCAM": 1.0, "CD68": 1.0, "CD3": 1.0, "Vimentin": 1.0},
        "D": {"EpCAM": 5.0, "CD68": 5.0, "CD3": 1.0, "Vimentin": 2.0},
    }.items():
        for i in range(10):
            rows.append({**spec, "EpCAM": spec["EpCAM"] + i * 0.01})
            idx.append(f"{tag}{i}")
    m = pd.DataFrame(rows, index=idx)
    # 模拟「某个细胞整体偏亮」：不改变细胞内的相对高低
    m.loc[[f"A{i}" for i in range(10)]] *= 3.0
    return m


def test_normalize_clr_removes_cell_level_brightness() -> None:
    m = _norm_matrix()
    z = protein.normalize(_bundle_like(m), method="clr")
    # 逐细胞中心化：每行均值应接近 0
    assert np.allclose(z.mean(axis=1).to_numpy(), 0.0, atol=1e-8)
    # A 簇整体乘了 3 倍，CLR 之后与原值仍应同序：EpCAM 依然最高
    assert z.loc["A0":"A9", "EpCAM"].mean() > z.loc["A0":"A9", "CD68"].mean()


def test_normalize_arcsinh_is_monotone_and_unknown_method_raises() -> None:
    m = _norm_matrix()
    y = protein.normalize(_bundle_like(m), method="arcsinh")
    assert y.shape == m.shape
    # 单调：原值大的，归一化后也不能变小
    assert y["EpCAM"].loc["A0"] > y["EpCAM"].loc["B0"]
    with pytest.raises(ValueError, match="未知归一化方法"):
        protein.normalize(_bundle_like(m), method="bogus")


def test_phenotype_assigns_clear_blocks_and_flags_ties() -> None:
    # phenotype 吃的是**归一化后**的矩阵：直接喂原始强度会让「整体偏亮」
    # 的簇在所有签名上都得分偏高，从而全都判成 Unresolved。
    m = protein.normalize(_bundle_like(_norm_matrix()), method="clr")
    clusters = pd.Series([i[0] for i in m.index], index=m.index)
    out = protein.phenotype(m, clusters)

    got = {r["cluster"]: r["label"] for r in out["clusters"]}
    assert got["A"] == "Epithelial"
    assert got["B"] == "Myeloid"
    # C 簇在所有签名上都不高于平均 → 证据不足，必须写 Unresolved。
    # 注意它的 z 分数可能还不低（别人更低），真正挡掉它的是 CLR 绝对值。
    assert got["C"] == "Unresolved"
    c = next(r for r in out["clusters"] if r["cluster"] == "C")
    assert c["score_abs"] is not None and abs(c["score_abs"]) < 0.25
    assert out["unassigned_frac"] > 0


def test_phenotype_reports_which_markers_justified_the_call() -> None:
    m = protein.normalize(_bundle_like(_norm_matrix()), method="clr")
    clusters = pd.Series([i[0] for i in m.index], index=m.index)
    out = protein.phenotype(m, clusters)
    epi = next(r for r in out["clusters"] if r["cluster"] == "A")
    assert epi["markers"] == ["EpCAM"]      # 面板里只有这一个可用 marker
    assert epi["rival"] in ("Tumor", "Myeloid", "Stromal", "T cell", "NK",
                            "B cell", "Plasma", "Adipocyte", "Endothelial",
                            "Proliferating", "")


def test_cluster_returns_consumable_parts() -> None:
    """簇 / UMAP / 簇数必须一一对应；UMAP 是 2 列，索引与输入一致。"""
    pytest.importorskip("scanpy")
    rng = np.random.default_rng(0)
    n, k = 240, 8
    blocks = []
    for b in range(3):
        base = rng.normal(b * 2.0, 0.5, (n // 3, k))
        blocks.append(base)
    x = np.vstack(blocks)
    norm = pd.DataFrame(x, index=[f"c{i}" for i in range(n)],
                        columns=[f"M{j}" for j in range(k)])

    out = protein.cluster(norm, resolution=0.5, n_pcs=5, seed=0)
    assert out["clusters"].index.equals(norm.index)
    assert out["umap"].shape == (n, 2)
    assert list(out["umap"].columns) == ["umap1", "umap2"]
    assert out["n_clusters"] == out["clusters"].nunique()
    # 三个明显分开的块，至少不该塌成 1 个簇
    assert out["n_clusters"] >= 2


class _BundleLike:
    """最小替身：normalize 只用到 matrix 与 analytes。"""

    def __init__(self, matrix: pd.DataFrame) -> None:
        self.matrix = matrix
        self.analytes = list(matrix.columns)
        self.isotypes: list[str] = []
        self.channels: list[str] = []
        self.cells = pd.DataFrame({"cell_key": matrix.index})
        self.warnings: list[str] = []


def _bundle_like(matrix: pd.DataFrame) -> _BundleLike:
    return _BundleLike(matrix)


def test_phenotype_leaves_true_tie_unresolved() -> None:
    """两个签名完全对称时（打平），不能靠浮点误差挑一个出来。

    构造：P 只高 EpCAM、Q 只高 CD68、R 两者等高。P/Q 对称意味着两列的
    边际分布完全一致，逐 marker 标准化后 R 的两个签名得分必然相等 →
    边距为 0 → Unresolved。
    """
    rows, idx = [], []
    for tag, epi, cd68 in (("P", 8.0, 1.0), ("Q", 1.0, 8.0), ("R", 5.0, 5.0)):
        for i in range(10):
            rows.append({"EpCAM": epi, "CD68": cd68, "UNMAPPED1": 1.0})
            idx.append(f"{tag}{i}")
    m = protein.normalize(_bundle_like(pd.DataFrame(rows, index=idx)),
                          method="clr")
    clusters = pd.Series([i[0] for i in idx], index=m.index)
    out = protein.phenotype(m, clusters)
    got = {r["cluster"]: r for r in out["clusters"]}
    assert got["R"]["label"] == "Unresolved"
    assert abs(got["R"]["margin"]) < 0.05
