"""Resource-aware run admission (memory/CPU aware queueing)."""
from __future__ import annotations

import os
from pathlib import Path
from types import SimpleNamespace

from cosmx_platform.services import scheduling
from cosmx_platform.services.runner import AnalysisRunner
from cosmx_platform.services.scheduling import Demand


def _rec(*ids: str):
    return SimpleNamespace(dataset_ids=list(ids))


def test_estimate_by_cells_scales_with_panel():
    samples = {
        "s6k": {"sample_id": "s6k", "n_cells": 190_000, "panel": "6K", "data_root": ""},
        "s1k": {"sample_id": "s1k", "n_cells": 100_000, "panel": "1K", "data_root": ""},
    }
    big = scheduling.estimate_run_demand(_rec("s6k"), samples)
    small = scheduling.estimate_run_demand(_rec("s1k"), samples)
    assert big.cells == 190_000 and big.source == "cells"
    # 190k * 0.22 MB ~= 42 GB: must not fit twice on a 64 GB host
    assert 35.0 <= big.mem_gb <= 50.0
    assert big.cpu_slots == 2
    # 1K panel is ~0.3x per cell
    assert small.mem_gb < big.mem_gb / 3
    assert small.cpu_slots == 2


def test_estimate_uses_split_manifest_cells():
    samples = {
        "child": {"sample_id": "child", "n_cells": 0, "panel": "6K",
                  "fov_subset": '{"sample_id": "A", "n_cells": 50000}'},
    }
    d = scheduling.estimate_run_demand(_rec("child"), samples)
    assert d.cells == 50_000
    assert 10.0 <= d.mem_gb <= 14.0


def test_estimate_uses_exprmat_size_when_cells_unknown(tmp_path: Path):
    sdir = tmp_path / "data" / "s1"
    sdir.mkdir(parents=True)
    (sdir / "sample_exprMat_file.csv.gz").write_bytes(b"x" * (200 * 1024 * 1024))
    samples = {"s1": {"sample_id": "s1", "n_cells": 0, "panel": "6K",
                      "data_root": str(tmp_path / "data")}}
    d = scheduling.estimate_run_demand(_rec("s1"), samples)
    assert d.source == "matrix"
    # 200 MB * 90 + base ~= 20 GB
    assert 15.0 <= d.mem_gb <= 25.0


def test_estimate_panel_fallback_remote():
    samples = {"s1": {"sample_id": "s1", "n_cells": 0, "panel": "6K",
                      "data_root": "/nonexistent/remote"}}
    d = scheduling.estimate_run_demand(_rec("s1"), samples)
    assert d.source == "panel"
    assert d.mem_gb == 37.5  # base 1.5 + 36 fallback


def _hw(total: float, avail: float, cores: int = 8):
    return SimpleNamespace(total_mem_gb=total, available_mem_gb=avail, cpu_count=cores)


def test_can_start_respects_memory_budget_and_parallel_cap():
    heavy = Demand(mem_gb=40.0, cpu_slots=2)
    hw = _hw(64.0, 60.0, 8)
    ok, why = scheduling.can_start(heavy, {}, hw, 4)
    assert ok, why
    active = {"r1": heavy}
    ok, why = scheduling.can_start(heavy, active, hw, 4)
    assert not ok and "内存预算" in why
    # parallel ceiling alone blocks even tiny jobs
    light = Demand(mem_gb=4.0, cpu_slots=1)
    assert not scheduling.can_start(light, {"a": light}, hw, 1)[0]


def test_can_start_respects_available_memory_and_cpu_slots():
    d = Demand(mem_gb=20.0, cpu_slots=2)
    ok, why = scheduling.can_start(d, {}, _hw(64.0, 16.0, 8), 4)
    assert not ok and "空闲内存" in why
    # two light jobs are fine, adding a third heavy one exhausts 2-core host
    active = {"l1": Demand(mem_gb=4.0, cpu_slots=1), "l2": Demand(mem_gb=4.0, cpu_slots=1)}
    ok, why = scheduling.can_start(Demand(mem_gb=4.0, cpu_slots=1), active,
                                   _hw(64.0, 60.0, 2), 8)
    assert not ok and "CPU 槽位" in why


def test_runner_thread_env_scales_with_parallel_limit(monkeypatch):
    import cosmx_platform.config as cfg
    s = SimpleNamespace(home=Path("/tmp"), config_dir=Path("/tmp"))
    r = AnalysisRunner.__new__(AnalysisRunner)
    r.s = s
    monkeypatch.setattr(cfg, "max_parallel_runs", lambda _s=None: 4)
    monkeypatch.setattr(os, "cpu_count", lambda: 16)
    env = r._thread_env()
    assert env["OMP_NUM_THREADS"] == "4"
    assert env["OPENBLAS_NUM_THREADS"] == "4"
    assert env["LOKY_MAX_CPU_COUNT"] == "4"
    assert env["NUMBA_NUM_THREADS"] == "4"
    assert env["NUMBA_NUM_THREADS"] == "4"
    monkeypatch.setattr(cfg, "max_parallel_runs", lambda _s=None: 4)
    monkeypatch.setattr(os, "cpu_count", lambda: 128)
    assert r._thread_env()["OMP_NUM_THREADS"] == "8"   # BLAS_THREADS_MAX 上限
    monkeypatch.setattr(cfg, "max_parallel_runs", lambda _s=None: 1)
    monkeypatch.setattr(os, "cpu_count", lambda: 16)
    assert r._thread_env()["OMP_NUM_THREADS"] == "8"   # 16 核也不超过 8
    assert AnalysisRunner.BLAS_THREADS_MAX == 8
    monkeypatch.setattr(cfg, "max_parallel_runs", lambda _s=None: 4)
    monkeypatch.setattr(os, "cpu_count", lambda: 8)
    assert r._thread_env()["OMP_NUM_THREADS"] == "2"
    assert r._thread_env()["NUMBA_NUM_THREADS"] == "2"


def test_runner_run_local_forces_thread_env_over_ambient(monkeypatch, tmp_path):
    """run_local 必须强制覆盖父进程已有的线程变量（OMP/OPENBLAS/NUMBA 等）。"""
    import sys as _sys
    from pathlib import Path as _Path
    import cosmx_platform.config as cfg
    from cosmx_platform.services import cancel as _cancel
    from cosmx_platform.services.runner import AnalysisRunner as _AR

    r = _AR.__new__(_AR)
    r.s = SimpleNamespace(home=tmp_path, config_dir=tmp_path, ssh_password="")
    monkeypatch.setattr(cfg, "max_parallel_runs", lambda _s=None: 1)
    monkeypatch.setattr(os, "cpu_count", lambda: 16)
    monkeypatch.setenv("OMP_NUM_THREADS", "99")
    monkeypatch.setenv("OPENBLAS_NUM_THREADS", "99")
    monkeypatch.setenv("NUMBA_NUM_THREADS", "99")
    monkeypatch.setattr(_cancel, "current_key", lambda: None)
    code = ("import os;print(os.environ.get('OMP_NUM_THREADS'),"
            "os.environ.get('OPENBLAS_NUM_THREADS'),"
            "os.environ.get('NUMBA_NUM_THREADS'))")
    out = r.run_local([_sys.executable, "-c", code], timeout=60)
    assert out.ok, out.stderr
    assert out.stdout.strip().splitlines()[-1] == "8 8 8"
    assert r._thread_env()["NUMBA_NUM_THREADS"] == "2"


def test_runner_run_local_forces_thread_env_over_ambient(monkeypatch, tmp_path):
    """run_local 必须强制覆盖父进程已有的线程变量（OMP/OPENBLAS/NUMBA 等）。"""
    import sys as _sys
    from pathlib import Path as _Path
    import cosmx_platform.config as cfg
    from cosmx_platform.services import cancel as _cancel
    from cosmx_platform.services.runner import AnalysisRunner as _AR

    r = _AR.__new__(_AR)
    r.s = SimpleNamespace(home=tmp_path, config_dir=tmp_path, ssh_password="")
    monkeypatch.setattr(cfg, "max_parallel_runs", lambda _s=None: 1)
    monkeypatch.setattr(os, "cpu_count", lambda: 16)
    monkeypatch.setenv("OMP_NUM_THREADS", "99")
    monkeypatch.setenv("OPENBLAS_NUM_THREADS", "99")
    monkeypatch.setenv("NUMBA_NUM_THREADS", "99")
    monkeypatch.setattr(_cancel, "current_key", lambda: None)
    code = ("import os;print(os.environ.get('OMP_NUM_THREADS'),"
            "os.environ.get('OPENBLAS_NUM_THREADS'),"
            "os.environ.get('NUMBA_NUM_THREADS'))")
    out = r.run_local([_sys.executable, "-c", code], timeout=60)
    assert out.ok, out.stderr
    assert out.stdout.strip().splitlines()[-1] == "8 8 8"
