"""负对照闸门的区域诊断：连片 / 零散 / 全片三种形态要能分开。

背景：旧闸门只报「N% FOV 异常（中位 x）」，读者无法判断这是全片背景偏高、
某一整块区域脏、还是几个零散 FOV 的噪声，而三者的处置完全不同。这里锁住
判定逻辑，避免以后改阈值时又把三种情况混成一个数字。
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

CODE = Path(__file__).resolve().parents[2] / "code"


@pytest.fixture(scope="module")
def ev():
    import sys

    # 评估脚本是「远程服务器上执行的独立脚本」，模块级 import 了同目录的
    # cosmx_reader；测试里要先把 code/ 放进 sys.path 才能加载。
    if str(CODE) not in sys.path:
        sys.path.insert(0, str(CODE))
    spec = importlib.util.spec_from_file_location(
        "_ev_under_test", CODE / "cosmx_evaluator.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _adata(n_row: int, n_col: int, cells: int = 8):
    """造一块规则 FOV 网格：每个 FOV 若干细胞，坐标按 500 µm 排布。"""
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp

    fov, xs, ys = [], [], []
    for r in range(n_row):
        for c in range(n_col):
            name = str(r * n_col + c + 1)
            for i in range(cells):
                fov.append(name)
                xs.append(c * 500.0 + i * 2.0)     # 同列内几微米的抖动
                ys.append(r * 500.0 + i * 1.5)
    n = len(fov)
    # 每细胞 100 个基因计数、若干对照计数（下面按 FOV 覆盖）
    X = sp.csr_matrix(np.ones((n, 100), dtype=np.float32) * 1.0)
    a = ad.AnnData(X=X)
    a.obs = pd.DataFrame({"fov": fov}, index=[f"c{i}" for i in range(n)])
    a.obsm["spatial"] = np.c_[xs, ys]
    a.obs["n_ctrl"] = np.zeros(n, dtype=float)
    return a


def _set(a, fovs, neg_per_cell: float) -> None:
    f = a.obs["fov"].to_numpy()
    a.obs.loc[[i for i, v in zip(a.obs.index, f) if v in fovs], "n_ctrl"] = neg_per_cell


def _total(a) -> np.ndarray:
    return np.asarray(a.X.sum(axis=1)).ravel()


def test_clean_slide_passes(ev) -> None:
    a = _adata(4, 5)
    gate, detail = ev.negative_control_diagnostic(a, _total(a), a.obs["n_ctrl"].to_numpy(),
                                                  {}, diff=False)
    assert gate["level"] == "PASS"
    assert detail["n_flagged"] == 0
    assert detail["pattern"] == "none"


def test_contiguous_block_is_one_region(ev) -> None:
    """底部一整行背景高：应判连成一块，而不是 5 个独立异常。"""
    a = _adata(4, 5)
    _set(a, {"16", "17", "18", "19", "20"}, 20.0)     # 最后一行
    gate, detail = ev.negative_control_diagnostic(a, _total(a), a.obs["n_ctrl"].to_numpy(),
                                                  {}, diff=False)
    assert detail["n_flagged"] == 5
    assert detail["n_components"] == 1
    assert detail["pattern"] == "contiguous"
    assert gate["level"] == "WARN"
    assert "连成一块" in gate["detail"]


def test_global_background_is_not_a_region(ev) -> None:
    """全片都高：不能说「某一区域脏」，也不能靠位置判读。"""
    a = _adata(4, 5)
    f = a.obs["fov"].to_numpy()
    a.obs.loc[[i for i, v in zip(a.obs.index, f) if int(v) % 2 == 0], "n_ctrl"] = 30.0
    a.obs.loc[[i for i, v in zip(a.obs.index, f) if int(v) % 2 == 1], "n_ctrl"] = 60.0
    gate, detail = ev.negative_control_diagnostic(a, _total(a), a.obs["n_ctrl"].to_numpy(),
                                                  {}, diff=True)
    assert detail["pattern"] == "global"
    assert "全片信噪比不足" in gate["detail"]
    assert gate["level"] == "BLOCK"        # 分组比较时全片背景高直接阻断


def test_single_stray_fov_is_not_actionable(ev) -> None:
    """1 个 FOV 偏高，占 5%：属随机波动，不该升级成警告。"""
    a = _adata(4, 5)
    _set(a, {"7"}, 40.0)
    gate, detail = ev.negative_control_diagnostic(a, _total(a), a.obs["n_ctrl"].to_numpy(),
                                                  {}, diff=False)
    assert detail["n_flagged"] == 1
    assert detail["actionable"] is False
    assert gate["level"] == "PASS"
    assert "未达处置阈值" in gate["detail"]


def test_qc_retention_uses_declared_thresholds(ev) -> None:
    """按 qc summary 的阈值复算保留率：高背景 FOV 应几乎留不下细胞。"""
    a = _adata(4, 5, cells=10)
    _set(a, {"16", "17", "18", "19", "20"}, 50.0)     # 对照占 50/100 → 超过 5%
    qc = {"thresholds": {"min_counts": 50, "min_genes": 5, "max_pct_ctrl": 5.0},
          "n_cells_kept": 150}
    gate, detail = ev.negative_control_diagnostic(a, _total(a), a.obs["n_ctrl"].to_numpy(),
                                                  qc, diff=False)
    assert detail["n_flagged"] == 5
    assert detail["qc"]["flagged_retention"] == 0.0
    assert detail["qc"]["other_retention"] == 1.0
    assert detail["qc"]["flagged_kept_share"] == 0.0
    assert "空间类分析在该区域存在空洞" in gate["detail"]


def test_empty_grid_does_not_crash(ev) -> None:
    """没有坐标时退化成「零散」，不能抛异常。"""
    a = _adata(3, 3)
    del a.obsm["spatial"]
    gate, detail = ev.negative_control_diagnostic(a, _total(a), a.obs["n_ctrl"].to_numpy(),
                                                  {}, diff=False)
    assert detail["pattern"] in ("none", "scattered")
    assert gate["level"] in ("PASS", "WARN")


def test_global_reports_overall_retention(ev) -> None:
    """全片偏高时「其余 FOV」可能只剩两三个，必须改成全片保留率。"""
    a = _adata(4, 5, cells=10)
    f = a.obs["fov"].to_numpy()
    for i, v in zip(a.obs.index, f):
        a.obs.loc[i, "n_ctrl"] = 60.0 if int(v) % 5 else 4.0   # 4% 才过得了 5% 上限
    qc = {"thresholds": {"min_counts": 50, "min_genes": 5, "max_pct_ctrl": 5.0},
          "n_cells_kept": 40}
    gate, detail = ev.negative_control_diagnostic(a, _total(a), a.obs["n_ctrl"].to_numpy(),
                                                  qc, diff=False)
    assert detail["pattern"] == "global"
    assert detail["qc"]["overall_retention"] == 0.2      # 只有 %5==0 的 4 个 FOV 过关
    assert "全片保留 20.0%" in gate["detail"]
