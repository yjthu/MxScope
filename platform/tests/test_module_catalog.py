"""模块目录要按任务区分结果。

多任务并存时，若目录接口取「全库最近 200 条」执行记录，就会把 A 任务的模块结果
挂到 B 任务的卡片上：界面显示「已完成」，点进去是另一个样本的图。用户没法察觉，
尤其在只读演示实例里，看起来像 B 也能跑出结果。
"""
from __future__ import annotations

from pathlib import Path

import pytest


class _FakeRepo:
    def __init__(self, jobs):
        self._jobs = jobs

    def module_jobs(self, module_id=None, run_id=None, limit=50, **_kw):
        rows = [j for j in self._jobs
                if (module_id is None or j["module_id"] == module_id)
                and (run_id is None or j["run_id"] == run_id)]
        return rows[:limit]

    def get_run(self, run_id):
        return None


def _job(module_id: str, run_id: str, status: str = "DONE") -> dict:
    return {"job_id": f"{module_id}-{run_id}", "module_id": module_id,
            "run_id": run_id, "status": status, "created_at": "2026-12-08T00:00:00"}


@pytest.fixture()
def modules_mod(monkeypatch):
    from cosmx_platform.services import modules as m

    jobs = [_job("niche", "run_a"), _job("spatial_qm", "run_a"),
            _job("niche", "run_b", "FAILED")]
    monkeypatch.setattr(m, "_repo", lambda: _FakeRepo(jobs))
    monkeypatch.setattr(m, "_sweep_stale", lambda: None)
    return m


def test_catalog_scopes_jobs_to_run(modules_mod) -> None:
    cat = {x["id"]: x for x in modules_mod.catalog("run_a")}
    assert (cat["niche"].get("last_done") or {}).get("run_id") == "run_a"
    # run_b 里 niche 是 FAILED，不该被当成 run_a 的完成结果
    assert cat["niche"]["last_job"]["run_id"] == "run_a"

    cat_b = {x["id"]: x for x in modules_mod.catalog("run_b")}
    assert cat_b["niche"]["last_job"]["run_id"] == "run_b"
    assert cat_b["niche"]["last_done"] is None       # 只有失败记录
    assert cat_b["spatial_qm"]["last_job"] is None     # 这个模块在 run_b 没跑过


def test_catalog_without_run_id_keeps_global_latest(modules_mod) -> None:
    cat = {x["id"]: x for x in modules_mod.catalog()}
    assert cat["niche"]["last_job"]["run_id"] in ("run_a", "run_b")
