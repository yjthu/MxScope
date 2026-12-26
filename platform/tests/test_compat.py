"""跨版本的兼容垫片：scipy 稀疏数组的 ``getnnz``。

背景：scipy 1.14 起 ``kneighbors_graph`` 等返回 ``csr_array``（新稀疏数组类型），
它没有 ``spmatrix.getnnz``；而 scanpy 1.11（Python 3.11 上能装到的最高版本）
内部仍按矩阵调用 ``d.getnnz(axis=1)``，于是蛋白聚类直接抛
``AttributeError: 'csr_array' object has no attribute 'getnnz'``。

这组测试只保证「垫片补上后行为与矩阵版一致」，与 scipy 具体版本无关。
"""
from __future__ import annotations

import scipy.sparse as sp

from cosmx_platform.services.protein import _sparse_getnnz_shim


def test_getnnz_shim_matches_matrix_behaviour() -> None:
    _sparse_getnnz_shim()
    arr = sp.csr_array([[1.0, 0.0], [0.0, 2.0], [3.0, 4.0]])
    mat = arr.tocsr().asformat("csr") if not hasattr(arr, "getnnz") else None
    assert arr.getnnz(axis=1).tolist() == [1, 1, 2]
    assert arr.getnnz() == 4
    if mat is not None:
        assert arr.getnnz(axis=1).tolist() == mat.getnnz(axis=1).tolist()


def test_getnnz_shim_is_idempotent() -> None:
    _sparse_getnnz_shim()
    first = sp.csr_array.getnnz
    _sparse_getnnz_shim()
    assert sp.csr_array.getnnz is first


def test_getnnz_shim_allows_scanpy_neighbors_on_small_data() -> None:
    """真正会踩坑的调用：小样本时 scanpy 走 sklearn 稀疏距离矩阵那条分支。"""
    import anndata as ad
    import numpy as np
    import scanpy as sc

    _sparse_getnnz_shim()
    rng = np.random.default_rng(0)
    a = ad.AnnData(rng.random((40, 30)).astype("float32"))
    sc.tl.pca(a, n_comps=10, svd_solver="arpack", random_state=0)
    sc.pp.neighbors(a, n_neighbors=5, use_rep="X_pca", random_state=0)
    assert "neighbors" in a.uns
