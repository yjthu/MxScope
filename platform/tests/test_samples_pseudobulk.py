# -*- coding: utf-8 -*-
"""多样本差异的两个关键前提：主对象标签是最终裁决结果、pseudobulk 用原始 counts。

- worker 在 adjudicate 之后要把最终簇标签写回主 h5ad，否则下游模块按 p1 的
  初步 celltype（Proliferating/Unassigned）分组；
- `de_between` 的 pseudobulk 必须优先用 counts 层（p1 的 X 是 log1p CP10K，
  直接求和不是计数）。
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
CODE = ROOT / "code"
SCRIPTS = ROOT / "platform" / "remote_scripts"


def _mk_h5ad(path: Path, cells: int = 4):
    import anndata as ad
    import scipy.sparse as sp

    X = sp.csr_matrix(np.arange(cells * 3, dtype=np.float32).reshape(cells, 3) + 1)
    a = ad.AnnData(X=X)
    a.var_names = ["G1", "G2", "G3"]
    a.obs = pd.DataFrame({
        "leiden": ["0", "0", "1", "1"][:cells],
        "celltype": ["Unassigned", "Unassigned", "Proliferating", "Proliferating"][:cells],
    }, index=[f"c{i}" for i in range(cells)])
    a.write_h5ad(path)
    return a


def test_apply_adjudicated_labels_writes_final_and_keeps_preliminary(tmp_path) -> None:
    spec = importlib.util.spec_from_file_location(
        "_worker_under_test", ROOT / "platform/src/cosmx_platform/workers/worker.py")
    mod = importlib.util.module_from_spec(spec)
    # worker 顶部 import 平台包，测试里把 platform/src 放进 sys.path
    if str(ROOT / "platform" / "src") not in sys.path:
        sys.path.insert(0, str(ROOT / "platform" / "src"))
    spec.loader.exec_module(mod)

    h5 = tmp_path / "p1.h5ad"
    _mk_h5ad(h5)
    adj = tmp_path / "adjudication.csv"
    pd.DataFrame({"leiden": ["0", "1"], "final": ["Epithelial", "Myeloid"]}).to_csv(adj, index=False)

    n = mod._apply_adjudicated_labels(str(h5), str(adj))
    assert n == 4
    import anndata as ad
    a = ad.read_h5ad(h5)
    assert list(a.obs["celltype"].astype(str)) == ["Epithelial", "Epithelial", "Myeloid", "Myeloid"]
    assert "celltype_preliminary" in a.obs.columns
    assert list(a.obs["celltype_preliminary"].astype(str))[:2] == ["Unassigned", "Unassigned"]
    # 没有裁决文件时不动主对象
    assert mod._apply_adjudicated_labels(str(h5), str(tmp_path / "missing.csv")) == 0


def test_pseudobulk_uses_counts_layer_not_log_x(tmp_path) -> None:
    import anndata as ad
    import scipy.sparse as sp

    if str(SCRIPTS) not in sys.path:
        sys.path.insert(0, str(SCRIPTS))
    spec = importlib.util.spec_from_file_location("_de_between_under_test",
                                                 SCRIPTS / "de_between.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    cells, genes = 4, 3
    X = sp.csr_matrix(np.full((cells, genes), 1.5, dtype=np.float32))       # log 值
    counts = sp.csr_matrix(np.arange(cells * genes, dtype=np.float32).reshape(cells, genes) + 1)
    a = ad.AnnData(X=X)
    a.layers["counts"] = counts
    a.var_names = ["G1", "G2", "G3"]
    a.obs["celltype"] = ["Epithelial", "Epithelial", "Myeloid", "Myeloid"]
    p = tmp_path / "s1.h5ad"
    a.write_h5ad(p)

    sums, det, ncells, genes = mod.pseudobulk(str(p), "celltype", min_cells=2)
    # 第一类两行 counts: [1,2,3]+[4,5,6] = [5,7,9]
    assert np.allclose(sums["Epithelial"], [5, 7, 9])
    assert not np.allclose(sums["Epithelial"], [3, 3, 3])   # 不是 X 求和
    assert ncells["Epithelial"] == 2
