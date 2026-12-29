"""Stopping runs, configurable worker parallelism and runtime settings."""
from __future__ import annotations

import json
import sys
import threading
import time
from pathlib import Path
from types import SimpleNamespace

import pytest
from fastapi.testclient import TestClient

import cosmx_platform.main as main_mod
from cosmx_platform.config import load_analysis_config, max_parallel_runs
from cosmx_platform.main import app
from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.services import cancel
from cosmx_platform.services.runner import AnalysisRunner, RunResult
from cosmx_platform.workers import worker as wk


@pytest.fixture
def repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SqliteRepo:
    r = SqliteRepo(tmp_path / "runs.db")
    monkeypatch.setattr(main_mod, "_repo", r)
    return r


def _cfg() -> dict:
    return load_analysis_config().model_dump(mode="json")


def test_stop_queued_run_marks_stopped_and_removes_from_queue(repo: SqliteRepo):
    repo.create_run("sg", ["s1"], _cfg())
    c = TestClient(app)
    r = c.post("/api/v1/runs/sg/stop")
    assert r.status_code == 200, r.text
    assert r.json()["status"] == "STOPPED"
    rec = repo.get_run("sg")
    assert rec.status == "STOPPED"
    assert repo.pending() == []
    # stopping again is a clear 409 instead of silently rewriting history
    assert c.post("/api/v1/runs/sg/stop").status_code == 409
    assert c.post("/api/v1/runs/missing/stop").status_code == 404


def test_stopped_status_is_terminal(repo: SqliteRepo):
    repo.create_run("term", ["s1"], _cfg())
    repo.update_status("term", 1, "STOPPED", "stopping")
    # A late worker stage must not resurrect a stopped run.
    repo.update_status("term", 1, "RUNNING", "qc")
    repo.update_status("term", 1, "FAILED", "qc", error="killed")
    assert repo.get_run("term").status == "STOPPED"


def test_local_runner_cancel_kills_child(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    cfg = tmp_path / "config"
    cfg.mkdir()
    (cfg / "base.yaml").write_text("analysis://n  remote_mode: false\n", encoding="utf-8")
    s = SimpleNamespace(home=tmp_path, config_dir=cfg, ssh_password="")
    monkeypatch.setattr("cosmx_platform.services.runner.get_settings", lambda: s)
    r = AnalysisRunner(s)
    key = "cancel-test:1"
    box: list[RunResult] = []

    def _work() -> None:
        tok = cancel.CURRENT_JOB.set(key)
        try:
            box.append(r.run_local([sys.executable, "-c", "import time; time.sleep(30)"], timeout=30))
        finally:
            cancel.CURRENT_JOB.reset(tok)

    t = threading.Thread(target=_work)
    t.start()
    time.sleep(0.7)
    cancel.request(key)
    t.join(timeout=10)
    cancel.clear(key)
    assert not t.is_alive(), "runner did not stop promptly"
    assert box and box[0].stopped and box[0].returncode == -9


def test_cross_process_cancel_via_state_checker(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """API and worker are separate processes: STOPPED in the DB must stop the child."""
    cfg = tmp_path / "config"
    cfg.mkdir()
    (cfg / "base.yaml").write_text("analysis://n  remote_mode: false\n", encoding="utf-8")
    s = SimpleNamespace(home=tmp_path, config_dir=cfg, ssh_password="")
    monkeypatch.setattr("cosmx_platform.services.runner.get_settings", lambda: s)
    r = AnalysisRunner(s)
    key = "cross-proc:1"
    flag = {"stop": False}
    box: list[RunResult] = []
    cancel.set_checker(lambda k: k == key and flag["stop"])
    cancel.clear(key)

    def _work() -> None:
        tok = cancel.CURRENT_JOB.set(key)
        try:
            box.append(r.run_local([sys.executable, "-c", "import time; time.sleep(30)"], timeout=30))
        finally:
            cancel.CURRENT_JOB.reset(tok)

    t = threading.Thread(target=_work)
    try:
        t.start()
        time.sleep(0.7)
        assert t.is_alive()
        flag["stop"] = True  # simulates another process writing status=STOPPED
        t.join(timeout=10)
        assert not t.is_alive(), "external STOPPED state did not stop the child"
        assert box and box[0].stopped and box[0].returncode == -9
    finally:
        cancel.set_checker(None)
        cancel.clear(key)


def test_worker_db_cancelled_reads_run_and_module_status(tmp_path: Path):
    repo = SqliteRepo(tmp_path / "dbcheck.db")
    repo.create_run("cx", ["s1"], _cfg())
    assert not wk._db_cancelled(repo, "cx:1")
    repo.update_status("cx", 1, "STOPPED", "stopping")
    assert wk._db_cancelled(repo, "cx:1")
    assert not wk._db_cancelled(repo, "cx:2")
    repo.create_module_job("mj", "lowdepth", "cx", "s1", {}, str(tmp_path / "out"))
    assert not wk._db_cancelled(repo, "module:mj")
    repo.update_module_job("mj", status="STOPPED")
    assert wk._db_cancelled(repo, "module:mj")


def test_worker_cancel_between_stages(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    import yaml
    cfg = tmp_path / "config"
    cfg.mkdir()
    (cfg / "base.yaml").write_text(yaml.safe_dump({
        "analysis": {"remote_mode": False, "remote_data_root": "/r",
                     "remote_runs_root": "/runs"}}), encoding="utf-8")
    (tmp_path / "data" / "raw" / "s1").mkdir(parents=True)
    monkeypatch.setattr(wk, "get_settings", lambda: type(
        "S", (), {"home": tmp_path, "config_dir": cfg})())
    repo = SqliteRepo(tmp_path / "w.db")
    repo.create_run("w1", ["s1"], {**_cfg(), "confirm_mode": "auto"})
    rec = repo.get_run("w1")

    class CancellingRunner:
        def __init__(self) -> None:
            self.calls = []

        def execute(self, script, args, timeout=7200):
            self.calls.append(script)
            cancel.request(wk.job_key("w1", 1))
            return RunResult(False, "", "STOPPED_BY_USER", -9)

    runner = CancellingRunner()
    cancel.clear(wk.job_key("w1", 1))
    wk._run_record(repo, runner, rec)
    assert repo.get_run("w1").status == "STOPPED"
    assert len(runner.calls) == 1  # later stages never started


def test_queue_reorder_updates_worker_pop_order(repo: SqliteRepo):
    """排队任务可上移/下移；worker 领取顺序与接口返回的位置一致，新任务排在队尾。"""
    for rid in ("qa", "qb", "qc"):
        repo.create_run(rid, ["s1"], _cfg())
    c = TestClient(app)
    rows = {r["run_id"]: r for r in c.get("/api/v1/runs").json()}
    assert [rows[k]["queue_pos"] for k in ("qa", "qb", "qc")] == [1, 2, 3]
    assert [run.run_id for run in repo.pending()] == ["qa", "qb", "qc"]

    r = c.post("/api/v1/runs/qc/queue/move", json={"direction": "up"})
    assert r.status_code == 200 and r.json()["moved"] is True and r.json()["position"] == 2
    assert [run.run_id for run in repo.pending()] == ["qa", "qc", "qb"]

    r = c.post("/api/v1/runs/qc/queue/move", json={"direction": "up"})
    assert r.status_code == 200 and r.json()["position"] == 1
    assert [run.run_id for run in repo.pending()] == ["qc", "qa", "qb"]

    # 队首再上移是 no-op，不是报错
    r = c.post("/api/v1/runs/qc/queue/move", json={"direction": "up"})
    assert r.status_code == 200 and r.json()["moved"] is False

    # 排过序之后新提交的任务必须排在队尾
    repo.create_run("qd", ["s1"], _cfg())
    assert [run.run_id for run in repo.pending()] == ["qc", "qa", "qb", "qd"]
    rows = {r["run_id"]: r for r in c.get("/api/v1/runs").json()}
    assert rows["qd"]["queue_pos"] == 4

    # 已开始/已结束的任务不能调队列顺序
    repo.update_status("qa", 1, "RUNNING", "qc")
    assert c.post("/api/v1/runs/qa/queue/move", json={"direction": "down"}).status_code == 409
    assert c.post("/api/v1/runs/nope/queue/move", json={"direction": "up"}).status_code == 404
    assert c.post("/api/v1/runs/qb/queue/move", json={"direction": "left"}).status_code == 400


def test_delete_active_requires_stop_but_queued_can_be_removed(repo: SqliteRepo):
    c = TestClient(app)
    repo.create_run("active", ["s1"], _cfg())
    repo.update_status("active", 1, "RUNNING", "qc")
    # 运行中直接删：拒绝（界面必须先弹确认并停止）
    r = c.delete("/api/v1/runs/active")
    assert r.status_code == 409 and "STOP" not in r.text
    assert repo.get_run("active") is not None and repo.get_run("active").status == "RUNNING"
    # 停止后再删：允许；迟到的 worker 回报不能产生孤儿事件
    assert c.post("/api/v1/runs/active/stop").status_code == 200
    assert c.delete("/api/v1/runs/active").status_code == 200
    assert repo.get_run("active") is None
    repo.update_status("active", 1, "FAILED", "qc", error="late worker report")
    with repo._connect() as conn:
        assert conn.execute(
            "SELECT COUNT(*) AS n FROM events WHERE run_id='active'"
        ).fetchone()["n"] == 0

    # 排队中的任务尚未开跑：可以直接删，且不再出现在待领取队列
    repo.create_run("queued_del", ["s1"], _cfg())
    r = c.delete("/api/v1/runs/queued_del")
    assert r.status_code == 200
    assert repo.get_run("queued_del") is None
    assert [run.run_id for run in repo.pending()] == []


def test_deleted_or_stopped_queued_run_is_not_started_by_late_worker(repo: SqliteRepo):
    """worker 拿到 pending 快照后任务被删除/停止，线程不能再把它跑起来。"""
    c = TestClient(app)
    repo.create_run("late_del", ["s1"], _cfg())
    rec = repo.pending()[0]
    assert c.delete("/api/v1/runs/late_del").status_code == 200

    class SpyRunner:
        def __init__(self) -> None:
            self.calls: list[str] = []

        def execute(self, script, args, timeout=7200):
            self.calls.append(script)
            return RunResult(True, "", "", 0)

    runner = SpyRunner()
    wk._run_record(repo, runner, rec)
    assert runner.calls == []
    assert repo.get_run("late_del") is None

    repo.create_run("late_stop", ["s1"], _cfg())
    rec2 = repo.pending()[0]
    assert c.post("/api/v1/runs/late_stop/stop").status_code == 200
    wk._run_record(repo, runner, rec2)
    assert runner.calls == []
    assert repo.get_run("late_stop").status == "STOPPED"


def test_queue_reorder_updates_worker_pop_order(repo: SqliteRepo):
    """排队任务可上移/下移；worker 领取顺序与接口返回的位置一致，新任务排在队尾。"""
    for rid in ("qa", "qb", "qc"):
        repo.create_run(rid, ["s1"], _cfg())
    c = TestClient(app)
    rows = {r["run_id"]: r for r in c.get("/api/v1/runs").json()}
    assert [rows[k]["queue_pos"] for k in ("qa", "qb", "qc")] == [1, 2, 3]
    assert [run.run_id for run in repo.pending()] == ["qa", "qb", "qc"]

    r = c.post("/api/v1/runs/qc/queue/move", json={"direction": "up"})
    assert r.status_code == 200 and r.json()["moved"] is True and r.json()["position"] == 2
    assert [run.run_id for run in repo.pending()] == ["qa", "qc", "qb"]

    r = c.post("/api/v1/runs/qc/queue/move", json={"direction": "up"})
    assert r.status_code == 200 and r.json()["position"] == 1
    assert [run.run_id for run in repo.pending()] == ["qc", "qa", "qb"]

    # 队首再上移是 no-op，不是报错
    r = c.post("/api/v1/runs/qc/queue/move", json={"direction": "up"})
    assert r.status_code == 200 and r.json()["moved"] is False

    # 排过序之后新提交的任务必须排在队尾
    repo.create_run("qd", ["s1"], _cfg())
    assert [run.run_id for run in repo.pending()] == ["qc", "qa", "qb", "qd"]
    rows = {r["run_id"]: r for r in c.get("/api/v1/runs").json()}
    assert rows["qd"]["queue_pos"] == 4

    # 已开始/已结束的任务不能调队列顺序
    repo.update_status("qa", 1, "RUNNING", "qc")
    assert c.post("/api/v1/runs/qa/queue/move", json={"direction": "down"}).status_code == 409
    assert c.post("/api/v1/runs/nope/queue/move", json={"direction": "up"}).status_code == 404
    assert c.post("/api/v1/runs/qb/queue/move", json={"direction": "left"}).status_code == 400


def test_delete_active_requires_stop_but_queued_can_be_removed(repo: SqliteRepo):
    c = TestClient(app)
    repo.create_run("active", ["s1"], _cfg())
    repo.update_status("active", 1, "RUNNING", "qc")
    # 运行中直接删：拒绝（界面必须先弹确认并停止）
    r = c.delete("/api/v1/runs/active")
    assert r.status_code == 409 and "STOP" not in r.text
    assert repo.get_run("active") is not None and repo.get_run("active").status == "RUNNING"
    # 停止后再删：允许；迟到的 worker 回报不能产生孤儿事件
    assert c.post("/api/v1/runs/active/stop").status_code == 200
    assert c.delete("/api/v1/runs/active").status_code == 200
    assert repo.get_run("active") is None
    repo.update_status("active", 1, "FAILED", "qc", error="late worker report")
    with repo._connect() as conn:
        assert conn.execute(
            "SELECT COUNT(*) AS n FROM events WHERE run_id='active'"
        ).fetchone()["n"] == 0

    # 排队中的任务尚未开跑：可以直接删，且不再出现在待领取队列
    repo.create_run("queued_del", ["s1"], _cfg())
    r = c.delete("/api/v1/runs/queued_del")
    assert r.status_code == 200
    assert repo.get_run("queued_del") is None
    assert [run.run_id for run in repo.pending()] == []


def test_deleted_or_stopped_queued_run_is_not_started_by_late_worker(repo: SqliteRepo):
    """worker 拿到 pending 快照后任务被删除/停止，线程不能再把它跑起来。"""
    c = TestClient(app)
    repo.create_run("late_del", ["s1"], _cfg())
    rec = repo.pending()[0]
    assert c.delete("/api/v1/runs/late_del").status_code == 200

    class SpyRunner:
        def __init__(self) -> None:
            self.calls: list[str] = []

        def execute(self, script, args, timeout=7200):
            self.calls.append(script)
            return RunResult(True, "", "", 0)

    runner = SpyRunner()
    wk._run_record(repo, runner, rec)
    assert runner.calls == []
    assert repo.get_run("late_del") is None

    repo.create_run("late_stop", ["s1"], _cfg())
    rec2 = repo.pending()[0]
    assert c.post("/api/v1/runs/late_stop/stop").status_code == 200
    wk._run_record(repo, runner, rec2)
    assert runner.calls == []
    assert repo.get_run("late_stop").status == "STOPPED"


def test_runtime_settings_parallel_limit(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    cfg = tmp_path / "config"
    cfg.mkdir()
    stub = SimpleNamespace(home=tmp_path, config_dir=cfg, ssh_password="")
    monkeypatch.setattr(main_mod, "get_settings", lambda: stub)
    monkeypatch.setattr(main_mod, "load_raw_config", lambda: {"server": {"host": "127.0.0.1", "port": 8765}})
    monkeypatch.delenv("COSMX_MAX_PARALLEL", raising=False)
    c = TestClient(app)
    r = c.get("/api/v1/settings/runtime")
    assert r.status_code == 200
    assert r.json()["max_parallel_runs"] == 1 and r.json()["local_only"] is True
    r = c.put("/api/v1/settings/runtime", json={"max_parallel_runs": 3})
    assert r.status_code == 200 and r.json()["max_parallel_runs"] == 3
    assert json.loads((cfg / "ui.json").read_text(encoding="utf-8"))["max_parallel_runs"] == 3
    assert max_parallel_runs(stub) == 3
    assert c.put("/api/v1/settings/runtime", json={"max_parallel_runs": 9}).status_code == 400
    assert c.put("/api/v1/settings/runtime", json={"max_parallel_runs": "x"}).status_code == 400
    monkeypatch.setenv("COSMX_MAX_PARALLEL", "2")
    assert max_parallel_runs(stub) == 2


def test_module_job_stop_marks_stopped(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    from cosmx_platform.services import modules
    repo = SqliteRepo(tmp_path / "mod.db")
    monkeypatch.setattr(modules, "_repo", lambda: repo)
    repo.create_module_job("jobstop", "lowdepth", "r1", "s1", {}, str(tmp_path / "out"))
    repo.update_module_job("jobstop", status="RUNNING")
    out = modules.stop_job("jobstop")
    assert out["status"] == "STOPPED"
    assert cancel.is_cancelled("module:jobstop")
    # late update from the worker thread must not overwrite STOPPED
    repo.update_module_job("jobstop", status="DONE", summary={"ok": 1})
    assert repo.get_module_job("jobstop")["status"] == "STOPPED"
    cancel.clear("module:jobstop")
    with pytest.raises(ValueError):
        modules.stop_job("jobstop")  # already terminal
