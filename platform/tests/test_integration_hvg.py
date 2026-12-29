# -*- coding: utf-8 -*-
"""整合 HVG 参数的面板口径：1K 用全基因、大 panel 才按 n_hvg 筛选、0=不筛选。"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]


def _mod():
    spec = importlib.util.spec_from_file_location(
        "_integ_hvg", ROOT / "code" / "cosmx_integration.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _adata(n: int = 160, g: int = 400, signal_genes: int = 250):
    rng = np.random.default_rng(0)
    X = rng.poisson(0.5, size=(n, g)).astype(np.float32)
    scale = np.linspace(0.2, 3.0, n)[:, None]
    k = min(signal_genes, g)
    X[:, :k] = rng.poisson(0.5 * scale, size=(n, k)).astype(np.float32)
    a = ad.AnnData(X=sp.csr_matrix(X))
    a.var_names = [f"g{i}" for i in range(g)]
    a.obs["sample"] = ["s1"] * (n // 2) + ["s2"] * (n // 2)
    return a


def test_small_panel_uses_all_genes() -> None:
    """1K 面板（1000 基因 ≤ hvg_min_vars）不再被截成 999 个，全基因参与。"""
    mod = _mod()
    a = _adata(g=100)          # 模拟 1K 面板
    applied, n_sel = mod._select_hvg(a, 2000, 3000, "sample")
    assert applied is False and n_sel == 100
    assert bool(a.var["highly_variable"].all())


def test_large_panel_selects_n_hvg() -> None:
    mod = _mod()
    a = _adata()
    applied, n_sel = mod._select_hvg(a, 250, 100, "sample")
    assert applied is True and n_sel == 250
    assert int(a.var["highly_variable"].sum()) == 250


def test_zero_n_hvg_disables_filtering() -> None:
    mod = _mod()
    a = _adata()
    applied, n_sel = mod._select_hvg(a, 0, 100, "sample")
    assert applied is False and n_sel == a.n_vars
    assert bool(a.var["highly_variable"].all())


def test_tiny_selection_falls_back_to_all_genes() -> None:
    """选中不足 200 个时退回全基因（与旧逻辑兼容，避免小 panel 退化）。"""
    mod = _mod()
    a = _adata()
    applied, n_sel = mod._select_hvg(a, 50, 100, "sample")
    assert applied is False and n_sel == a.n_vars


def test_integration_summary_exposes_hvg_metadata() -> None:
    src = (ROOT / "code" / "cosmx_integration.py").read_text(encoding="utf-8")
    assert '"n_hvg_requested"' in src and '"hvg_applied"' in src
    assert "--hvg-min-vars" in src
    schema = (ROOT / "platform" / "config" / "param_schema.yaml").read_text(encoding="utf-8")
    assert "只有 6K / 全转录组（WTA）这类大 panel 才会真正筛选" in schema


def test_design_check_flags_complete_confounding() -> None:
    mod = _mod()
    # 两样本 1 组 1 个（实测 d4_confounded_2 设计）→ 完全混杂
    dc = mod._design_check(
        ["mc_P1", "mc_P3"], "chip",
        {"mc_P1": "P1", "mc_P3": "P3"},
        {"mc_P1": "KO", "mc_P3": "HET"})
    assert dc["confounded"] is True
    assert dc["n_batches_per_group"] == {"KO": 1, "HET": 1}
    assert "完全混杂" in dc["detail"]
    # 5 vs 5 十只小鼠：每组 5 个独立批次 → 不混杂（批次嵌套于分组仅作信息）
    present = [f"mc_P{i}" for i in range(1, 11)]
    groups = {p: ("KO" if i < 5 else "HET") for i, p in enumerate(present)}
    batches = {p: f"chip{i}" for i, p in enumerate(present)}
    dc2 = mod._design_check(present, "chip", batches, groups)
    assert dc2["confounded"] is False
    assert dc2["n_batches_per_group"] == {"KO": 5, "HET": 5}
    assert dc2["group_batch_disjoint"] is True
    # 未登记分组不产生误报
    assert mod._design_check(["a", "b"], "chip", {"a": "1", "b": "2"}, {}) is None


def test_design_check_flags_complete_confounding() -> None:
    mod = _mod()
    # 两样本 1 组 1 个（实测 d4_confounded_2 设计）→ 完全混杂
    dc = mod._design_check(
        ["mc_P1", "mc_P3"], "chip",
        {"mc_P1": "P1", "mc_P3": "P3"},
        {"mc_P1": "KO", "mc_P3": "HET"})
    assert dc["confounded"] is True
    assert dc["n_batches_per_group"] == {"KO": 1, "HET": 1}
    assert "完全混杂" in dc["detail"]
    # 5 vs 5 十只小鼠：每组 5 个独立批次 → 不混杂（批次嵌套于分组仅作信息）
    present = [f"mc_P{i}" for i in range(1, 11)]
    groups = {p: ("KO" if i < 5 else "HET") for i, p in enumerate(present)}
    batches = {p: f"chip{i}" for i, p in enumerate(present)}
    dc2 = mod._design_check(present, "chip", batches, groups)
    assert dc2["confounded"] is False
    assert dc2["n_batches_per_group"] == {"KO": 5, "HET": 5}
    assert dc2["group_batch_disjoint"] is True
    # 未登记分组不产生误报
    assert mod._design_check(["a", "b"], "chip", {"a": "1", "b": "2"}, {}) is None

def test_exact_knn_graph_has_nonzero_weights() -> None:
    """Small datasets use the exact-kNN graph builder: weights must be real
    distances (not zeros) and metadata must be present for Leiden/UMAP."""
    mod = _mod()
    a = _adata(n=120, g=20)
    rng = np.random.default_rng(1)
    a.obsm["X_pca"] = rng.normal(size=(a.n_obs, 8)).astype(np.float32)
    mod._build_knn_graph(a, n_neighbors=15, use_rep="X_pca", random_state=0)
    d = a.obsp["distances"]
    c = a.obsp["connectivities"]
    assert a.uns["neighbors"]["params"]["n_neighbors"] == 15
    assert a.uns["neighbors"]["connectivities_key"] == "connectivities"
    assert d.nnz > 0 and float(d.data.max()) > 0.0
    assert c.nnz > 0 and float(c.data.max()) > 0.0
    # the nearest neighbour must be closer than the farthest stored neighbour
    row0 = d.getrow(0).data
    assert float(row0.min()) > 0.0 and float(row0.max()) > float(row0.min())
