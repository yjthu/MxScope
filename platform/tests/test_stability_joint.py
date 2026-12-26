# -*- coding: utf-8 -*-
"""整合模式下的参数稳定性网格：读联合对象、按样本分层抽样。

为什么单列一个测试：``stability.in_integrated`` 的语义是「整合模式下也跑」，
而整合模式的主对象是 ``integration/adata_integrated.h5ad``（一个文件），
网格原本只认厂商目录（``--dir``）。参数说明写着能开，一开就把文件当目录读，
整个任务判死——这类「选项写了但走不通」的问题只有真跑才暴露。
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

CODE = Path(__file__).resolve().parents[2] / "code"


def _joint_h5ad(path: Path, n_per_sample: int = 120) -> Path:
    """造一个两样本联合对象：带 counts 层、带 sample_id，marker 够判两类。"""
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp

    # 8 个 marker + 22 个填充基因：网格的固定过滤是「检出基因 ≥ 20」，
    # 基因太少（比如只有 10 个）会把所有细胞滤掉，测试就测不到网格本身。
    genes = ["EPCAM", "KRT8", "KRT18", "KRT19",
             "LYZ", "CD68", "FCGR3A", "AIF1"] + [f"G{i:02d}" for i in range(22)]
    rng = np.random.default_rng(0)
    rows = []
    for _sid in ("s1", "s2"):
        n = n_per_sample
        # 一半上皮（上皮 marker 高），一半髓系（髓系 marker 高）；填充基因给足深度
        X = rng.poisson(4.0, size=(n, len(genes))).astype("float32")
        epi = slice(0, 4)
        mye = slice(4, 8)
        X[: n // 2, epi] += rng.poisson(25, size=(n // 2, 4))
        X[n // 2:, mye] += rng.poisson(25, size=(n - n // 2, 4))
        rows.append(pd.DataFrame(X, columns=genes))
    X = np.vstack([r.to_numpy() for r in rows])
    obs = pd.DataFrame(
        {"sample_id": ["s1"] * n_per_sample + ["s2"] * n_per_sample,
         "fov": ["1"] * n_per_sample + ["1"] * n_per_sample},
        index=[f"c{i}" for i in range(X.shape[0])])
    a = ad.AnnData(X=sp.csr_matrix(X), obs=obs,
                   var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    a.layers["counts"] = a.X.copy()
    a.write_h5ad(path)
    return path


def test_grid_reads_joint_object(tmp_path: Path) -> None:
    h5 = _joint_h5ad(tmp_path / "joint.h5ad")
    out = tmp_path / "stab"
    p = subprocess.run(
        [sys.executable, str(CODE / "cosmx_stability_grid.py"),
         "--h5ad", str(h5), "--out", str(out),
         "--max-cells", "0", "--min-counts", "50", "--resolutions", "0.8",
         "--n-pcs", "5"],
        capture_output=True, text=True, encoding="utf-8", timeout=600)
    assert p.returncode == 0, (p.stderr or p.stdout)[-2000:]

    meta = json.loads((out / "stability_meta.json").read_text(encoding="utf-8"))
    assert meta["scope"] == "joint"
    assert meta["samples"] == ["s1", "s2"]      # 两个样本都在
    assert meta["n_subsampled"] == 240          # max_cells=0 表示不抽样
    # 联合对象没有负对照基因：必须记下来，否则读者会以为 pct_ctrl 那条过滤生效了
    assert meta["negative_controls"] == "absent"
    assert (out / "stability_long.csv").is_file()


def test_grid_subsamples_each_sample(tmp_path: Path) -> None:
    """抽样必须按样本分层：只抽到一个样本的话「两样本一致」就测不出来了。"""
    h5 = _joint_h5ad(tmp_path / "joint.h5ad")
    out = tmp_path / "stab_sub"
    p = subprocess.run(
        [sys.executable, str(CODE / "cosmx_stability_grid.py"),
         "--h5ad", str(h5), "--out", str(out),
         "--max-cells", "100", "--min-counts", "50", "--resolutions", "0.8",
         "--n-pcs", "5"],
        capture_output=True, text=True, encoding="utf-8", timeout=600)
    assert p.returncode == 0, (p.stderr or p.stdout)[-2000:]
    meta = json.loads((out / "stability_meta.json").read_text(encoding="utf-8"))
    assert meta["samples"] == ["s1", "s2"]
    assert meta["n_subsampled"] <= 240


def test_grid_requires_an_input(tmp_path: Path) -> None:
    """--dir 与 --h5ad 都没给时要直接报错，不能默认去读某个目录。"""
    p = subprocess.run(
        [sys.executable, str(CODE / "cosmx_stability_grid.py"),
         "--out", str(tmp_path / "x")],
        capture_output=True, text=True, encoding="utf-8", timeout=120)
    assert p.returncode != 0
    assert "--dir" in (p.stderr or "")


def test_integrated_mode_points_grid_at_joint_object() -> None:
    """整合模式下平台必须把 --h5ad（联合对象）发给网格，而不是主样本目录。

    发目录的话，判定结论（来自联合聚类）与稳定性证据（来自单个样本）就答的
    不是同一道题，读者无法据此判断「多参数下结论稳不稳」。
    """
    from cosmx_platform.config import load_analysis_config
    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    cfg.dataset_ids = ["s1", "s2"]
    cfg.integration.enabled = True
    cfg.integration.dataset_ids = ["s1", "s2"]
    cfg.stability["enabled"] = True
    cfg.stability["in_integrated"] = True
    ctx = {"dataset_path": "/data/raw/s1", "run_dir": "/runs/r1",
           "h5ad": "/runs/r1/integration/adata_integrated.h5ad"}
    args = STAGES["stability"].args(cfg, ctx)
    assert args[args.index("--h5ad") + 1].endswith("adata_integrated.h5ad")
    assert "--dir" not in args
    assert "--max-cells" in args
    assert int(args[args.index("--max-cells") + 1]) == int(cfg.stability["max_cells"])

    # 单样本：仍读厂商目录，且不该出现 --h5ad
    cfg2 = load_analysis_config()
    cfg2.dataset_ids = ["s1"]
    ctx2 = {"dataset_path": "/data/raw/s1", "run_dir": "/runs/r1"}
    args2 = STAGES["stability"].args(cfg2, ctx2)
    assert args2[args2.index("--dir") + 1] == "/data/raw/s1"
    assert "--h5ad" not in args2


def test_stability_args_forward_lineage_scope_and_hvg() -> None:
    """稳定性网格必须与注释/聚类阶段同一口径：组织、物种、谱系白名单、HVG。"""
    from cosmx_platform.config import load_analysis_config
    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    cfg.dataset_ids = ["s1"]
    cfg.annotate["organism"] = "human"
    cfg.annotate["tissue"] = "brain"
    cfg.annotate["frozen_types"] = ["Neuron", "Astrocyte"]
    cfg.cluster["n_hvg"] = 1500
    args = STAGES["stability"].args(cfg, {"dataset_path": "/data/raw/s1", "run_dir": "/runs/r1"})
    assert args[args.index("--tissue") + 1] == "brain"
    assert args[args.index("--species") + 1] == "human"
    assert args[args.index("--types") + 1] == "Neuron,Astrocyte"
    assert args[args.index("--n-hvg") + 1] == "1500"
    # 没写 organism/tissue 时不能凭空下发（否则旧行为被组织表改变）
    cfg2 = load_analysis_config()
    cfg2.dataset_ids = ["s1"]
    args2 = STAGES["stability"].args(cfg2, {"dataset_path": "/data/raw/s1", "run_dir": "/runs/r1"})
    assert "--tissue" not in args2 and "--species" not in args2 and "--types" not in args2


def test_grid_uses_tissue_lineage_table_and_marks_sample_h5ad(tmp_path: Path) -> None:
    """--species/--tissue 取组织特异谱系（脑含 Astrocyte/Neuron），单样本 h5ad
    不能标成联合对象；meta 记录实际谱系口径。"""
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp

    genes = ["AQP4", "GFAP", "SNAP25", "RBFOX3", "PLP1", "MOG"] + [f"G{i:02d}" for i in range(28)]
    n = 120
    rng = np.random.default_rng(1)
    X = rng.poisson(4.0, size=(n, len(genes))).astype("float32")
    X[:60, 0:2] += 20    # Astrocyte
    X[60:, 2:4] += 20    # Neuron
    obs = pd.DataFrame({"fov": ["1"] * n, "cell_ID": [str(i) for i in range(n)],
                        "n_ctrl": np.zeros(n)}, index=[f"c{i}" for i in range(n)])
    a = ad.AnnData(X=sp.csr_matrix(X), obs=obs,
                   var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    a.layers["counts"] = a.X.copy()
    h5 = tmp_path / "p1.h5ad"
    a.write_h5ad(h5)
    out = tmp_path / "stab"
    p = subprocess.run(
        [sys.executable, str(CODE / "cosmx_stability_grid.py"),
         "--h5ad", str(h5), "--out", str(out), "--max-cells", "60",
         "--min-counts", "5", "--resolutions", "0.8", "--n-pcs", "5",
         "--species", "human", "--tissue", "brain", "--n-hvg", "0"],
        capture_output=True, text=True, encoding="utf-8", timeout=600)
    assert p.returncode == 0, (p.stderr or p.stdout)[-2000:]
    meta = json.loads((out / "stability_meta.json").read_text(encoding="utf-8"))
    assert meta["scope"] == "sample_h5ad"
    assert meta["n_total"] == n and meta["n_subsampled"] == 60
    assert "Astrocyte" in meta["frozen_types"] and "Neuron" in meta["frozen_types"]
    assert "brain" in meta["lineage_source"] and meta["species"] == "human"
    assert meta["n_hvg"] == 0


# ---------------------------------------------------------------- v2 判据
@pytest.fixture(scope="module")
def ev_v2():
    import importlib.util

    if str(CODE) not in sys.path:
        sys.path.insert(0, str(CODE))
    spec = importlib.util.spec_from_file_location("_ev_stab_v2",
                                                  CODE / "cosmx_evaluator.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _long(points: dict) -> "object":
    import pandas as pd

    rows = []
    for (mc, res), comp in points.items():
        for lin, pct in comp.items():
            rows.append({"min_counts": mc, "resolution": res, "n_pcs": 30,
                         "lineage": lin, "n": int(1000 * pct / 100),
                         "pct": float(pct), "total_cells": 1000, "n_clusters": 8})
    return pd.DataFrame(rows)


def _pts(base: dict, mc_list, res_list, at=None) -> dict:
    """at: {(mc,res): {lineage: pct}} 覆盖个别参数点。"""
    out = {}
    for mc in mc_list:
        for res in res_list:
            c = dict(base)
            c.update((at or {}).get((mc, res), {}))
            out[(mc, res)] = c
    return out


def test_stability_v2_direction_pass_and_qc_axis_is_disclosure_only(ev_v2) -> None:
    """QC 轴（min_counts）改变人群只披露不降档；Unresolved 与稀有谱系不进 major。"""
    base = {"Oligodendrocyte": 45.0, "Neuron": 25.0, "Astrocyte": 12.0,
            "Myeloid": 8.0, "Unresolved": 6.0, "Endothelial": 4.0}
    # 推断轴（mc=100）完全不变；QC 轴 mc=130 时 Unresolved 变 18
    pts = _pts(base, (50, 100, 130), (0.67, 1.0, 1.33),
               at={(130, r): {"Unresolved": 18.0, "Oligodendrocyte": 33.0}
                   for r in (0.67, 1.0, 1.33)})
    out = ev_v2.summarize_stability_v2(_long(pts), op_mc=100, op_res=1.0)
    assert out["level"] == "PASS"
    assert out["events"] == []
    assert "Unresolved" not in out["majors"]
    assert "Endothelial" not in out["majors"]      # 中位 4% < 5%，稀有谱系不判档
    assert out["center_missing"] == []
    assert out["qc_band"]["rows"]                  # QC 带仍然披露
    # QC 带的细胞数随阈值变化要被记录
    assert set(out["qc_band"]["total_cells"]) == {"50", "100", "130"}


def test_stability_v2_presence_flip_sensitive_and_unstable(ev_v2) -> None:
    base = {"Oligodendrocyte": 45.0, "Neuron": 25.0, "Astrocyte": 12.0,
            "Myeloid": 8.0, "Unresolved": 10.0}
    at = {(mc, 1.0): {"Neuron": 4.0, "Oligodendrocyte": 66.0} for mc in (50, 100, 130)}
    pts = _pts(base, (50, 100, 130), (1.0, 1.5, 2.0), at=at)
    out = ev_v2.summarize_stability_v2(_long(pts), op_mc=100, op_res=1.5)
    assert out["level"] == "SENSITIVE"
    ev = [e for e in out["events"] if e["type"] == "presence_flip"]
    assert ev and ev[0]["lineage"] == "Neuron" and ev[0]["severity"] == "SENSITIVE"
    # 跌破 1 个百分点 → 不稳定
    at2 = {(mc, 1.0): {"Neuron": 0.5, "Oligodendrocyte": 69.5} for mc in (50, 100, 130)}
    out2 = ev_v2.summarize_stability_v2(_long(_pts(base, (50, 100, 130), (1.0, 1.5, 2.0), at=at2)),
                                        op_mc=100, op_res=1.5)
    assert out2["level"] == "UNSTABLE" and out2["n_unstable"] == 1


def test_stability_v2_rank_flip_and_annotation_degradation(ev_v2) -> None:
    base = {"Oligodendrocyte": 40.0, "Neuron": 30.0, "Astrocyte": 12.0,
            "Myeloid": 8.0, "Unresolved": 10.0}
    at = {(mc, 2.0): {"Oligodendrocyte": 28.0, "Neuron": 42.0} for mc in (50, 100, 130)}
    out = ev_v2.summarize_stability_v2(_long(_pts(base, (50, 100, 130), (1.0, 1.5, 2.0), at=at)),
                                       op_mc=100, op_res=1.5)
    assert out["level"] == "SENSITIVE"
    rf = [e for e in out["events"] if e["type"] == "rank_flip"]
    assert rf and set(rf[0]["pair"]) == {"Oligodendrocyte", "Neuron"}
    # Unresolved 超过 max(2×中位, 15) → 注释退化
    at2 = {(mc, 2.0): {"Unresolved": 22.0, "Oligodendrocyte": 32.0, "Neuron": 26.0}
           for mc in (50, 100, 130)}
    out2 = ev_v2.summarize_stability_v2(_long(_pts(base, (50, 100, 130), (1.0, 1.5, 2.0), at=at2)),
                                        op_mc=100, op_res=1.5)
    types = [e["type"] for e in out2["events"]]
    assert "annotation_degraded" in types


def test_stability_v2_center_missing_is_flagged(ev_v2) -> None:
    base = {"Oligodendrocyte": 45.0, "Neuron": 25.0, "Astrocyte": 12.0,
            "Myeloid": 8.0, "Unresolved": 10.0}
    pts = _pts(base, (50, 90, 130), (0.6, 0.8, 1.0))
    out = ev_v2.summarize_stability_v2(_long(pts), op_mc=100, op_res=1.5)
    assert out["center_missing"] == ["min_counts", "resolution"]
    assert out["operating_point"] == {"min_counts": 90.0, "resolution": 1.0}
