"""聚类/质控阶段的第二种入口：canonical h5ad。

`--dir`（厂商原始三件套）与 `--h5ad`（已规范化的 AnnData）必须产出等价结果，
否则「同一份数据换个入口」就会得到两套结论。这里用一份小合成数据把三件事
钉住：能跑通、拒绝标准化矩阵、产出的 qc_summary 字段齐全。
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

CODE = Path(__file__).resolve().parents[2] / "code"


def _write_h5ad(path: Path, *, negative: bool = False, no_fov: bool = False) -> Path:
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    rng = np.random.default_rng(0)
    n, g = 240, 40
    X = sp.csr_matrix(rng.poisson(6, size=(n, g)).astype("float32"))
    if negative:
        dense = X.toarray()
        dense[0, 0] = -1.0
        X = sp.csr_matrix(dense)
    a = ad.AnnData(X=X)
    obs = pd.DataFrame({"n_ctrl": rng.poisson(1, size=n).astype("float32")},
                       index=[str(i) for i in range(n)])
    if not no_fov:
        obs["fov"] = [str(i % 6 + 1) for i in range(n)]
    obs["cell_ID"] = [str(i + 1) for i in range(n)]
    a.obs = obs
    # 6 个 FOV 铺成 3x2 网格，坐标单位 µm
    xy = np.array([[c * 500.0 + (i % 10) * 2.0, r * 500.0 + (i % 10) * 2.0]
                   for i, (r, c) in enumerate([(0, 0), (0, 1), (0, 2),
                                               (1, 0), (1, 1), (1, 2)] * 40)])
    a.obsm["spatial"] = xy[:n].astype("float32")
    a.write_h5ad(path)
    return path


def _run(script: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(script), *args],
                          capture_output=True, text=True, encoding="utf-8",
                          errors="replace", cwd=str(script.parent))


def test_h5ad_entry_produces_qc_and_clusters(tmp_path) -> None:
    h5 = _write_h5ad(tmp_path / "canon.h5ad")
    out = tmp_path / "p1"
    r = _run(CODE / "cosmx_p1_pipeline.py", "--h5ad", str(h5),
             "--out", str(out), "--min-counts", "5", "--min-genes", "3",
             "--max-pct-ctrl", "90", "--n-pcs", "10")
    assert r.returncode == 0, (r.stdout + r.stderr)[-1500:]
    qc = json.loads((out / "qc_summary.json").read_text(encoding="utf-8"))
    assert qc["n_cells_raw"] == 240
    assert qc["n_cells_kept"] > 100
    assert qc["spatial_source"] == "obsm"
    assert qc["spatial_coords"] == qc["n_cells_kept"]
    # h5ad 入口不知道探针数，必须留 None 而不是 0（0 会被读成「没有负对照」）
    assert qc["n_controls"] is None
    assert (out / "adata_p1.h5ad").is_file()
    import anndata as _ad
    a = _ad.read_h5ad(out / "adata_p1.h5ad")
    assert float(a.obsp["distances"].data.max()) > 0.0
    assert float(a.obsp["connectivities"].data.max()) > 0.0
    prov = json.loads((out / "provenance.json").read_text(encoding="utf-8"))
    assert "canon.h5ad" in prov["inputs"]


def test_h5ad_entry_rejects_scaled_matrix(tmp_path) -> None:
    h5 = _write_h5ad(tmp_path / "neg.h5ad", negative=True)
    r = _run(CODE / "cosmx_p1_pipeline.py", "--h5ad", str(h5),
             "--out", str(tmp_path / "p1b"), "--min-counts", "5")
    assert r.returncode != 0
    assert "含负值" in (r.stdout + r.stderr)


def test_h5ad_entry_requires_fov(tmp_path) -> None:
    h5 = _write_h5ad(tmp_path / "nofov.h5ad", no_fov=True)
    r = _run(CODE / "cosmx_p1_pipeline.py", "--h5ad", str(h5),
             "--out", str(tmp_path / "p1c"), "--min-counts", "5")
    assert r.returncode != 0
    assert "缺 fov" in (r.stdout + r.stderr)


def test_needs_one_input(tmp_path) -> None:
    r = _run(CODE / "cosmx_p1_pipeline.py", "--out", str(tmp_path / "p1d"))
    assert r.returncode != 0
    assert "--dir 或 --h5ad" in (r.stdout + r.stderr)


def test_stage_args_switch_to_h5ad_input(tmp_path) -> None:
    """输入是 .h5ad 时，支持它的阶段要传 --h5ad，而不是把文件当目录传 --dir。"""
    from cosmx_platform.config import load_analysis_config
    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    h5 = tmp_path / "sample.h5ad"
    h5.write_bytes(b"stub")
    for name in ("qc", "cluster"):
        args = STAGES[name].args(cfg, {"dataset_path": str(h5),
                                       "run_dir": str(tmp_path / "run")})
        assert "--h5ad" in args and str(h5) in args
        assert "--dir" not in args

    # 目录输入仍然走 --dir
    d = tmp_path / "dir"
    d.mkdir()
    args = STAGES["cluster"].args(cfg, {"dataset_path": str(d),
                                   "run_dir": str(tmp_path / "run")})
    assert "--dir" in args and "--h5ad" not in args


def test_input_kind_distinguishes_file_and_dir(tmp_path) -> None:
    """preflight 与阶段跳过共用这一个判据：目录 / 单个 h5ad / 不存在。"""
    from cosmx_platform.workers.worker import input_kind

    d = tmp_path / "d"
    d.mkdir()
    f = tmp_path / "a.h5ad"
    f.write_bytes(b"stub")
    assert input_kind(d) == "dir"
    assert input_kind(f) == "h5ad"
    assert input_kind(tmp_path / "nope") == "missing"
    assert input_kind("") == "missing"
    assert input_kind(None) == "missing"
    # 后缀大小写不敏感：Windows 上导出常见 .H5AD
    up = tmp_path / "b.H5AD"
    up.write_bytes(b"stub")
    assert input_kind(up) == "h5ad"


def test_skip_stage_for_h5ad_input(tmp_path) -> None:
    """h5ad 输入只跳过 reader；ingest 仍要跑（写接入契约给报告读）。"""
    from cosmx_platform.workers.worker import skip_stage_for_h5ad

    f = tmp_path / "a.h5ad"
    f.write_bytes(b"stub")
    d = tmp_path / "dir"
    d.mkdir()
    ctx_h5 = {"dataset_path": str(f)}
    assert skip_stage_for_h5ad("ingest", ctx_h5) == ""     # 改成只写契约
    assert skip_stage_for_h5ad("reader", ctx_h5)
    for name in ("qc", "cluster", "annotate", "report"):
        assert skip_stage_for_h5ad(name, ctx_h5) == ""
    # 目录输入：什么都不跳
    ctx_dir = {"dataset_path": str(d)}
    assert skip_stage_for_h5ad("ingest", ctx_dir) == ""
    assert skip_stage_for_h5ad("reader", ctx_dir) == ""


def test_n_hvg_is_passed_and_zero_means_off(tmp_path) -> None:
    """HVG 数是参数：默认往下传，设 0 时也要传（脚本据此关闭筛选）。"""
    from cosmx_platform.config import load_analysis_config
    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    args = STAGES["cluster"].args(cfg, {"dataset_path": "D", "run_dir": str(tmp_path)})
    assert "--n-hvg" in args
    assert int(args[args.index("--n-hvg") + 1]) == int(cfg.cluster.get("n_hvg", 2000))

    cfg.cluster["n_hvg"] = 0
    args0 = STAGES["cluster"].args(cfg, {"dataset_path": "D", "run_dir": str(tmp_path)})
    assert "--n-hvg" in args0 and args0[args0.index("--n-hvg") + 1] == "0"


def test_ingest_stage_writes_contract_for_h5ad_input(tmp_path) -> None:
    """h5ad 输入时 ingest 不再被跳过，但要拿到 --h5ad 而不是 --dir。

    拿错参数的话脚本会把一个文件当目录拷，manifest 也不会写出来——
    报告第 2 章随之少两段。
    """
    from cosmx_platform.config import load_analysis_config
    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    ctx = {"dataset_path": str(tmp_path / "x.h5ad"),
           "dataset_id": "s1", "run_dir": str(tmp_path)}
    args = STAGES["ingest"].args(cfg, ctx)
    assert "--h5ad" in args and "--dir" not in args
    assert args[args.index("--h5ad") + 1].endswith("x.h5ad")
    # 契约必须写进 run 目录，sync 才能拉回给报告
    assert "--manifest-out" in args
    mout = Path(args[args.index("--manifest-out") + 1])
    assert mout.name == "manifest.json" and mout.parent.name == "ingest"

    # 目录输入仍走 --dir
    d = tmp_path / "dir"
    d.mkdir()
    args2 = STAGES["ingest"].args(cfg, {"dataset_path": str(d),
                                        "dataset_id": "s1", "run_dir": str(tmp_path)})
    assert "--dir" in args2 and "--h5ad" not in args2


def _write_h5ad_with_controls(path: Path, *, cached: bool = True):
    """外部 h5ad 把负对照探针留在 var_names/X 里（还带一份 NEGR1 真基因）。"""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    rng = np.random.default_rng(7)
    n = 120
    genes = [f"Gene{i}" for i in range(8)] + ["NEGR1"]
    ctrls = ["NegativeA", "NegativeB", "NegPrb1", "negprb_lower"]
    X = sp.csr_matrix(rng.poisson(8, size=(n, len(genes) + len(ctrls))).astype("float32"))
    a = ad.AnnData(X=X)
    a.var_names = genes + ctrls
    obs = pd.DataFrame(index=[str(i) for i in range(n)])
    obs["fov"] = [str(i % 4 + 1) for i in range(n)]
    obs["cell_ID"] = [str(i + 1) for i in range(n)]
    if cached:
        obs["total_counts"] = np.asarray(X.sum(axis=1)).ravel().astype("float32")
        obs["n_genes_by_counts"] = np.asarray((X > 0).sum(axis=1)).ravel().astype("float32")
    a.obs = obs
    xy = np.array([[(i % 4) * 500.0 + (i % 7) * 2.0,
                    ((i // 4) % 5) * 500.0 + (i % 7) * 1.5] for i in range(n)],
                  dtype="float32")
    a.obsm["spatial"] = xy
    a.write_h5ad(path)
    return genes, ctrls, X


def test_strip_control_genes_helper_keeps_gene_matrix_and_cached_stats() -> None:
    import sys

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    if str(CODE) not in sys.path:
        sys.path.insert(0, str(CODE))
    from cosmx_reader import is_control, strip_control_genes

    assert is_control("NegativeA") and is_control("negprb_1")
    assert is_control("FalseCode1") and not is_control("NEGR1")

    X = sp.csr_matrix(np.array([[10, 1, 2, 0], [0, 3, 4, 5], [1, 0, 0, 7]],
                               dtype="float32"))
    a = ad.AnnData(X=X, layers={"counts": X.copy()})
    a.var_names = ["G1", "G2", "NegativeA", "NegPrb1"]
    a.varm["loadings"] = np.arange(8, dtype="float32").reshape(4, 2)
    a.obs["n_ctrl"] = [2.0, 0.0, 3.0]       # row0 已聚合（等于对照和）→ 不重复加
    a.obs["total_counts"] = [13.0, 12.0, 8.0]
    a.obs["n_genes_by_counts"] = [3.0, 3.0, 2.0]
    a.obs["pct_ctrl"] = [0.0, 0.0, 0.0]
    a.raw = a.copy()

    out = strip_control_genes(a)
    assert out["n_removed"] == 2 and out["genes"] == ["NegativeA", "NegPrb1"]
    assert out["n_ctrl_added"] is True         # rows 1/2 were not pre-aggregated
    assert a.shape == (3, 2) and list(a.var_names) == ["G1", "G2"]
    assert a.layers["counts"].shape == (3, 2)
    assert a.varm["loadings"].shape == (2, 2)
    assert a.raw is not None and list(a.raw.var_names) == ["G1", "G2"]
    assert np.allclose(a.obs["n_ctrl"].to_numpy(), [2.0, 9.0, 10.0])
    assert np.allclose(a.obs["total_counts"].to_numpy(), [11.0, 3.0, 1.0])
    assert np.allclose(a.obs["n_genes_by_counts"].to_numpy(), [2.0, 1.0, 1.0])
    assert np.allclose(a.obs["pct_ctrl"].to_numpy(),
                       100.0 * np.array([2.0, 9.0, 10.0]) / np.array([11.0, 3.0, 1.0]))
    # 再次调用是幂等的（已无对照列）
    before = a.obs["n_ctrl"].to_numpy().copy()
    again = strip_control_genes(a)
    assert again["n_removed"] == 0 and np.allclose(a.obs["n_ctrl"], before)


def test_h5ad_entry_auto_strips_negative_control_genes(tmp_path) -> None:
    """canonical h5ad 里残留 Negative*/NegPrb* 列：p1 与 fov QC 入口都自动剥离。"""
    import anndata as ad
    import numpy as np
    import pandas as pd

    h5 = tmp_path / "with_controls.h5ad"
    genes, ctrls, X = _write_h5ad_with_controls(h5, cached=True)
    ctrl_sum = np.asarray(X[:, len(genes):].sum(axis=1)).ravel()
    gene_sum = np.asarray(X[:, :len(genes)].sum(axis=1)).ravel()

    out = tmp_path / "p1_ctrl"
    r = _run(CODE / "cosmx_p1_pipeline.py", "--h5ad", str(h5), "--out", str(out),
             "--min-counts", "1", "--min-genes", "1", "--max-pct-ctrl", "100",
             "--n-pcs", "5")
    assert r.returncode == 0, (r.stdout + r.stderr)[-2000:]
    qc = json.loads((out / "qc_summary.json").read_text(encoding="utf-8"))
    assert qc["n_controls"] == len(ctrls)
    assert qc["n_genes"] == len(genes)
    assert qc["n_cells_kept"] == 120

    a = ad.read_h5ad(out / "adata_p1.h5ad")
    assert list(a.var_names) == genes                 # NEGR1 kept, controls gone
    assert not any(t.lower().startswith(("negative", "negprb")) for t in a.var_names)
    assert np.allclose(a.obs["n_ctrl"].to_numpy(dtype=float), ctrl_sum)
    # 过滤后 counts/百分比按剩余基因重算，负对照只作为 n_ctrl 参与质控
    assert np.allclose(a.obs["total_counts"].to_numpy(dtype=float), gene_sum)
    assert np.allclose(a.obs["pct_ctrl"].to_numpy(dtype=float),
                       100.0 * ctrl_sum / np.maximum(gene_sum, 1.0))

    # FOV 级质控入口同样剥离（nCount_negprobes 来自 obs.n_ctrl，不来自基因列）
    outq = tmp_path / "fovqc"
    rq = _run(CODE / "cosmx_fov_qc.py", "--h5ad", str(h5), "--out", str(outq))
    assert rq.returncode == 0, (rq.stdout + rq.stderr)[-2000:]
    fov = pd.read_csv(outq / "fov_qc.csv")
    assert "nCount_negprobes" in fov.columns
    assert float(fov["nCount_negprobes"].max()) > 0.0
    summ = json.loads((outq / "fov_qc_summary.json").read_text(encoding="utf-8"))
    assert summ["n_fov"] == 4

    # 接入契约：检测到残留负对照并说明自动剥离，报告面板基因数按真基因计
    import sys
    if str(CODE) not in sys.path:
        sys.path.insert(0, str(CODE))
    import cosmx_intake
    val = cosmx_intake.validate_canonical(h5)
    assert val["runnable"] is True
    assert val["control_probes"]["n_in_var_names"] == len(ctrls)
    assert all(c["ok"] for c in val["checks"])
    desc = cosmx_intake.describe_h5ad(h5)
    assert desc["panel"]["n_genes"] == len(genes)
    assert any("负对照探针" in n for n in desc["notes"])


def _write_h5ad_with_controls(path: Path, *, cached: bool = True):
    """外部 h5ad 把负对照探针留在 var_names/X 里（还带一份 NEGR1 真基因）。"""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    rng = np.random.default_rng(7)
    n = 120
    genes = [f"Gene{i}" for i in range(8)] + ["NEGR1"]
    ctrls = ["NegativeA", "NegativeB", "NegPrb1", "negprb_lower"]
    X = sp.csr_matrix(rng.poisson(8, size=(n, len(genes) + len(ctrls))).astype("float32"))
    a = ad.AnnData(X=X)
    a.var_names = genes + ctrls
    obs = pd.DataFrame(index=[str(i) for i in range(n)])
    obs["fov"] = [str(i % 4 + 1) for i in range(n)]
    obs["cell_ID"] = [str(i + 1) for i in range(n)]
    if cached:
        obs["total_counts"] = np.asarray(X.sum(axis=1)).ravel().astype("float32")
        obs["n_genes_by_counts"] = np.asarray((X > 0).sum(axis=1)).ravel().astype("float32")
    a.obs = obs
    xy = np.array([[(i % 4) * 500.0 + (i % 7) * 2.0,
                    ((i // 4) % 5) * 500.0 + (i % 7) * 1.5] for i in range(n)],
                  dtype="float32")
    a.obsm["spatial"] = xy
    a.write_h5ad(path)
    return genes, ctrls, X


def test_strip_control_genes_helper_keeps_gene_matrix_and_cached_stats() -> None:
    import sys

    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    if str(CODE) not in sys.path:
        sys.path.insert(0, str(CODE))
    from cosmx_reader import is_control, strip_control_genes

    assert is_control("NegativeA") and is_control("negprb_1")
    assert is_control("FalseCode1") and not is_control("NEGR1")

    X = sp.csr_matrix(np.array([[10, 1, 2, 0], [0, 3, 4, 5], [1, 0, 0, 7]],
                               dtype="float32"))
    a = ad.AnnData(X=X, layers={"counts": X.copy()})
    a.var_names = ["G1", "G2", "NegativeA", "NegPrb1"]
    a.varm["loadings"] = np.arange(8, dtype="float32").reshape(4, 2)
    a.obs["n_ctrl"] = [2.0, 0.0, 3.0]       # row0 已聚合（等于对照和）→ 不重复加
    a.obs["total_counts"] = [13.0, 12.0, 8.0]
    a.obs["n_genes_by_counts"] = [3.0, 3.0, 2.0]
    a.obs["pct_ctrl"] = [0.0, 0.0, 0.0]
    a.raw = a.copy()

    out = strip_control_genes(a)
    assert out["n_removed"] == 2 and out["genes"] == ["NegativeA", "NegPrb1"]
    assert out["n_ctrl_added"] is True         # rows 1/2 were not pre-aggregated
    assert a.shape == (3, 2) and list(a.var_names) == ["G1", "G2"]
    assert a.layers["counts"].shape == (3, 2)
    assert a.varm["loadings"].shape == (2, 2)
    assert a.raw is not None and list(a.raw.var_names) == ["G1", "G2"]
    assert np.allclose(a.obs["n_ctrl"].to_numpy(), [2.0, 9.0, 10.0])
    assert np.allclose(a.obs["total_counts"].to_numpy(), [11.0, 3.0, 1.0])
    assert np.allclose(a.obs["n_genes_by_counts"].to_numpy(), [2.0, 1.0, 1.0])
    assert np.allclose(a.obs["pct_ctrl"].to_numpy(),
                       100.0 * np.array([2.0, 9.0, 10.0]) / np.array([11.0, 3.0, 1.0]))
    # 再次调用是幂等的（已无对照列）
    before = a.obs["n_ctrl"].to_numpy().copy()
    again = strip_control_genes(a)
    assert again["n_removed"] == 0 and np.allclose(a.obs["n_ctrl"], before)


def test_h5ad_entry_auto_strips_negative_control_genes(tmp_path) -> None:
    """canonical h5ad 里残留 Negative*/NegPrb* 列：p1 与 fov QC 入口都自动剥离。"""
    import anndata as ad
    import numpy as np
    import pandas as pd

    h5 = tmp_path / "with_controls.h5ad"
    genes, ctrls, X = _write_h5ad_with_controls(h5, cached=True)
    ctrl_sum = np.asarray(X[:, len(genes):].sum(axis=1)).ravel()
    gene_sum = np.asarray(X[:, :len(genes)].sum(axis=1)).ravel()

    out = tmp_path / "p1_ctrl"
    r = _run(CODE / "cosmx_p1_pipeline.py", "--h5ad", str(h5), "--out", str(out),
             "--min-counts", "1", "--min-genes", "1", "--max-pct-ctrl", "100",
             "--n-pcs", "5")
    assert r.returncode == 0, (r.stdout + r.stderr)[-2000:]
    qc = json.loads((out / "qc_summary.json").read_text(encoding="utf-8"))
    assert qc["n_controls"] == len(ctrls)
    assert qc["n_genes"] == len(genes)
    assert qc["n_cells_kept"] == 120

    a = ad.read_h5ad(out / "adata_p1.h5ad")
    assert list(a.var_names) == genes                 # NEGR1 kept, controls gone
    assert not any(t.lower().startswith(("negative", "negprb")) for t in a.var_names)
    assert np.allclose(a.obs["n_ctrl"].to_numpy(dtype=float), ctrl_sum)
    # 过滤后 counts/百分比按剩余基因重算，负对照只作为 n_ctrl 参与质控
    assert np.allclose(a.obs["total_counts"].to_numpy(dtype=float), gene_sum)
    assert np.allclose(a.obs["pct_ctrl"].to_numpy(dtype=float),
                       100.0 * ctrl_sum / np.maximum(gene_sum, 1.0))

    # FOV 级质控入口同样剥离（nCount_negprobes 来自 obs.n_ctrl，不来自基因列）
    outq = tmp_path / "fovqc"
    rq = _run(CODE / "cosmx_fov_qc.py", "--h5ad", str(h5), "--out", str(outq))
    assert rq.returncode == 0, (rq.stdout + rq.stderr)[-2000:]
    fov = pd.read_csv(outq / "fov_qc.csv")
    assert "nCount_negprobes" in fov.columns
    assert float(fov["nCount_negprobes"].max()) > 0.0
    summ = json.loads((outq / "fov_qc_summary.json").read_text(encoding="utf-8"))
    assert summ["n_fov"] == 4

    # 接入契约：检测到残留负对照并说明自动剥离，报告面板基因数按真基因计
    import sys
    if str(CODE) not in sys.path:
        sys.path.insert(0, str(CODE))
    import cosmx_intake
    val = cosmx_intake.validate_canonical(h5)
    assert val["runnable"] is True
    assert val["control_probes"]["n_in_var_names"] == len(ctrls)
    assert all(c["ok"] for c in val["checks"])
    desc = cosmx_intake.describe_h5ad(h5)
    assert desc["panel"]["n_genes"] == len(genes)
    assert any("负对照探针" in n for n in desc["notes"])
