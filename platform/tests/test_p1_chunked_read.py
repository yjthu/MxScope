# -*- coding: utf-8 -*-
"""p1 表达矩阵分块读取、runner 线程上限与整合脚本退出保护。"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]


def _load_p1():
    spec = importlib.util.spec_from_file_location(
        "_p1_chunk_probe", ROOT / "code" / "cosmx_p1_pipeline.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _write_expr_dir(tmp_path: Path) -> Path:
    d = tmp_path / "mix"
    d.mkdir()
    rows = []
    for fov in (1, 2, 2.0, 3):
        for j in range(2):
            rows.append({"fov": fov, "cell_ID": f"{fov}_{j}",
                         "GeneA": fov + j, "GeneB": 2.0, "NegativeA": 1.0})
    df = pd.DataFrame(rows)
    df.to_csv(d / "exprMat_file.csv.gz", index=False, compression="gzip")
    meta = df[["fov", "cell_ID"]].copy()
    meta["Area"] = 100.0
    meta["CenterX_global_px"] = 10.0
    meta["CenterY_global_px"] = 20.0
    meta.to_csv(d / "metadata_file.csv.gz", index=False, compression="gzip")
    pd.DataFrame({"FOV": [1, 2, 3], "Sample position": [1, 1, 2],
                  "FFPE ID": ["P1", "P1", "P2"], "Genotype": ["WT", "WT", "KO"]}
                 ).to_csv(d / "FOVindexing.csv", index=False)
    return d


def test_read_expression_csr_matches_full_read_across_chunks(tmp_path: Path):
    p1 = _load_p1()
    d = _write_expr_dir(tmp_path)
    expr_p = d / "exprMat_file.csv.gz"
    full = pd.read_csv(expr_p, low_memory=False)
    genes = ["GeneA", "GeneB"]
    ctrls = ["NegativeA"]
    fov, cid, X, nc = p1._read_expression_csr(
        expr_p, "fov", "cell_ID", genes, ctrls, chunk_rows=3)
    assert list(fov) == list(full["fov"].values)
    assert list(cid) == list(full["cell_ID"].values)
    assert np.array_equal(X.toarray(), full[genes].to_numpy(dtype=np.float32))
    assert np.allclose(nc, full[ctrls].sum(axis=1).to_numpy(dtype=np.float32))

    # 拆分样本按 FOV 过滤（1 / 1.0 / "1" 归一后只保留 fov=2 的 4 行）
    fov2, cid2, X2, nc2 = p1._read_expression_csr(
        expr_p, "fov", "cell_ID", genes, ctrls, keep_fovs={"2"}, chunk_rows=2)
    assert len(fov2) == 4 and set(fov2) == {2} and X2.shape == (4, 2)
    assert list(cid2) == ["2_0", "2_1", "2.0_0", "2.0_1"]


def test_load_cosmx_dir_never_reads_expression_matrix_in_one_piece(tmp_path: Path,
                                                                  monkeypatch):
    p1 = _load_p1()
    d = _write_expr_dir(tmp_path)
    real_read = pd.read_csv

    def guarded_read(path, *a, **kw):
        if "exprMat_file" in str(path):
            assert kw.get("chunksize") or kw.get("nrows") == 0, \
                "exprMat 不应再全量 read_csv（会 OOM）"
        return real_read(path, *a, **kw)

    monkeypatch.setattr(p1.pd, "read_csv", guarded_read)
    adata, gene_cols, ctrl_cols, inputs = p1._load_cosmx_dir(d)
    assert adata.shape == (8, 2)
    assert list(adata.var_names) == ["GeneA", "GeneB"]
    assert gene_cols == ["GeneA", "GeneB"] and ctrl_cols == ["NegativeA"]
    assert list(adata.obs["n_ctrl"]) == [1.0] * 8
    assert "fov_sample_id" in adata.obs.columns


def test_integration_preimports_umap_and_exits_without_cleanup():
    src = (ROOT / "code" / "cosmx_integration.py").read_text(encoding="utf-8")
    assert "_UMAP_PREIMPORTED" in src and "import umap" in src
    # os._exit 只在主入口、写完产物并刷新输出后调用
    tail = src[src.index('if __name__ == "__main__":'):]
    assert "sys.stdout.flush()" in tail and "os._exit(" in tail
    assert "raise SystemExit(main())" not in tail


def test_runner_blas_threads_capped_at_constant(monkeypatch):
    import os
    from types import SimpleNamespace
    import cosmx_platform.config as cfg
    from cosmx_platform.services import runner as runner_mod

    r = runner_mod.AnalysisRunner.__new__(runner_mod.AnalysisRunner)
    r.s = SimpleNamespace(home=Path("/tmp"), config_dir=Path("/tmp"))
    monkeypatch.setattr(cfg, "max_parallel_runs", lambda _s=None: 1)
    monkeypatch.setattr(os, "cpu_count", lambda: 128)
    assert r._thread_env()["OMP_NUM_THREADS"] == str(runner_mod.AnalysisRunner.BLAS_THREADS_MAX)
    assert r._thread_env()["NUMBA_NUM_THREADS"] == str(runner_mod.AnalysisRunner.BLAS_THREADS_MAX)
    assert runner_mod.AnalysisRunner.BLAS_THREADS_MAX == 8
