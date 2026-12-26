# -*- coding: utf-8 -*-
"""扩展模块读「原始计数」而不是 z-score：联合对象上的回归。

背景：同一个任务的主对象有两种形态——单样本 p1 的 ``X`` 是 log-normalized
（没有 counts 层），整合对象的 ``X`` 是 z-score（−4 到 +9）、原始计数在
``layers['counts']``。扩展模块原本一律 ``a.X``，于是在整合任务上：

* ``spatial_qm`` / ``spatial_gene`` 直接抛异常（稠密矩阵没有 ``tocsr``、
  backed 的 ``h5py Dataset`` 没有 ``sum`` 与 ``todense``）；
* ``diff_expr`` / ``lr_comm`` / ``gene_export`` 不报错，但差异倍数、配体受体
  均值算在 z-score 上，数值能出来、含义全错。

这里钉住三件事：取值优先级、稠密化兼容、以及一个真实脚本（空间可变基因）
在 z-score + counts 层的对象上能跑完并给出正数结果。
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "platform" / "remote_scripts"


def _joint_h5ad(path: Path, n: int = 180, p: int = 30) -> Path:
    """造一个「像整合对象」的 h5ad：X 是 z-score，counts 层是原始计数。"""
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp

    rng = np.random.default_rng(0)
    counts = rng.poisson(3.0, size=(n, p)).astype("float32")
    genes = [f"G{i:02d}" for i in range(p)]
    xy = rng.uniform(0, 2000, size=(n, 2)).astype("float32")
    # 空间结构要在坐标上而不是行号上：左半区高表达这 5 个基因，
    # 这样 Moran's I 才真的高——否则排名是噪声，测试断言没有意义。
    left = xy[:, 0] < 1000
    counts[left, :5] += rng.poisson(20, size=(int(left.sum()), 5))
    obs = pd.DataFrame({"fov": ["1"] * n, "leiden": ["0"] * n},
                       index=[f"c{i}" for i in range(n)])
    a = ad.AnnData(X=sp.csr_matrix(counts), obs=obs,
                   var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    a.obsm["spatial"] = xy
    a.layers["counts"] = a.X.copy()
    # X 换成 z-score：均值 0、有负值，与真实整合对象一致
    z = (counts - counts.mean(axis=0)) / (counts.std(axis=0) + 1e-6)
    a.X = sp.csr_matrix(z.astype("float32"))
    a.write_h5ad(path)
    return path


def test_expr_matrix_prefers_counts() -> None:
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp

    sys.path.insert(0, str(SCRIPTS))
    from modutil import expr_matrix

    a = ad.AnnData(X=sp.csr_matrix(np.array([[-1.0, 2.0], [0.5, -0.5]])))
    a.layers["counts"] = sp.csr_matrix(np.array([[0.0, 7.0], [3.0, 0.0]]))
    got = expr_matrix(a).toarray()
    assert got.tolist() == [[0.0, 7.0], [3.0, 0.0]]

    # 没有 counts 层时退回 X（单样本 p1 就是这种）
    b = ad.AnnData(X=sp.csr_matrix(np.array([[1.0, 2.0]])))
    assert expr_matrix(b).toarray().tolist() == [[1.0, 2.0]]


def test_as_dense_and_row_sums_accept_both_shapes() -> None:
    import scipy.sparse as sp

    sys.path.insert(0, str(SCRIPTS))
    from modutil import as_dense, row_sums

    dense = np.array([[1.0, 0.0], [0.0, 4.0]])
    sparse = sp.csr_matrix(dense)
    assert np.allclose(as_dense(dense), dense)
    assert np.allclose(as_dense(sparse), dense)
    assert row_sums(dense).tolist() == [1.0, 4.0]
    assert row_sums(sparse).tolist() == [1.0, 4.0]


def test_spatial_gene_runs_on_zscored_joint_object(tmp_path: Path) -> None:
    """真实脚本跑一遍：以前会崩在 h5py Dataset 的 .sum() 上。"""
    h5 = _joint_h5ad(tmp_path / "joint.h5ad")
    out = tmp_path / "sg"
    p = subprocess.run(
        [sys.executable, str(SCRIPTS / "spatial_genes.py"),
         "--h5ad", str(h5), "--out", str(out), "--k", "5", "--min-cells", "10",
         "--top", "5"],
        capture_output=True, text=True, encoding="utf-8", timeout=600)
    assert p.returncode == 0, (p.stderr or p.stdout)[-2000:]

    rows = (out / "spatial_genes.csv").read_text(encoding="utf-8").splitlines()
    assert rows and rows[0].startswith("rank,gene")
    # 高表达那 5 个基因必须有正的 Moran's I，且 pct_expressed 是真实检出比例
    import csv

    with open(out / "spatial_genes.csv", encoding="utf-8") as fh:
        got = list(csv.DictReader(fh))
    assert len(got) >= 5
    top = {r["gene"] for r in got[:5]}
    assert len(top & {f"G{i:02d}" for i in range(5)}) >= 3
    assert all(float(r["pct_expressed"]) > 0 for r in got)
    meta = json.loads((out / "svg_summary.json").read_text(encoding="utf-8"))
    assert meta["n_genes"] >= 5 and meta["n_cells"] == 180
    # 空间结构的基因必须排第一：这只有在 counts（而不是 z-score）上才算得出来
    assert meta["top_gene"] in {f"G{i:02d}" for i in range(5)}
