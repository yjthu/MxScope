"""任务列表只返回每个任务的最新 revision。

这个查询以前写成 ``revision IN (SELECT MAX(revision) ... GROUP BY run_id)``——
拿到的是「所有任务的最高版本号**集合**」，于是某个任务的 rev1 只要恰好等于另一个
任务的最高版本，就会一起被选出来。表现是任务列表里出现同一任务的两条记录
（甚至两条一模一样的行），点进去看到的还是旧 revision 的产物。
"""
from __future__ import annotations

from pathlib import Path

from cosmx_platform.repositories.sqlite_repo import SqliteRepo


def test_all_runs_keeps_only_latest_revision(tmp_path: Path) -> None:
    repo = SqliteRepo(tmp_path / "t.db")
    # a 有 3 个版本；b 只有 1 个。旧写法会把 a 的 rev1 也选出来，
    # 因为 1 正好等于 b 的最高版本号。
    for _ in range(3):
        repo.create_run("a", ["s1"], {"note": "x"})
    repo.create_run("b", ["s2"], {"note": "y"})

    rows = repo.all_runs()
    by_id: dict[str, list[int]] = {}
    for r in rows:
        by_id.setdefault(r["run_id"], []).append(r["revision"])

    assert by_id == {"a": [3], "b": [1]}
    assert len(rows) == 2


def test_reclaim_orphan_running_only_stale(tmp_path: Path) -> None:
    """worker 只领 QUEUED：重启后遗留的 RUNNING 必须被回收，否则永远卡住。

    只回收「很久没更新」的行——同一任务库上另一个健康 worker 每跑完一个阶段
    就会刷新 updated_at，不能被误判成孤儿。
    """
    from datetime import datetime, timedelta, timezone

    repo = SqliteRepo(tmp_path / "t.db")
    repo.create_run("stale", ["s1"], {"note": "x"})
    repo.create_run("alive", ["s2"], {"note": "y"})
    for run_id in ("stale", "alive"):
        repo.update_status(run_id, 1, "RUNNING", "cluster")

    # 把 stale 的 updated_at 改到 10 分钟前（模拟上一进程留下的）
    old = (datetime.now(timezone.utc) - timedelta(minutes=10)).isoformat()
    with repo._connect() as c:  # noqa: SLF001 - 测试直接造状态
        c.execute("UPDATE runs SET updated_at=? WHERE run_id='stale'", (old,))

    n = repo.reclaim_running(stale_seconds=120)
    assert n == 1
    assert repo.get_run("stale", 1).status == "FAILED"  # type: ignore[union-attr]
    assert "中断" in repo.get_run("stale", 1).error  # type: ignore[union-attr]
    assert repo.get_run("alive", 1).status == "RUNNING"  # type: ignore[union-attr]


def test_reclaim_orphan_running_only_stale(tmp_path: Path) -> None:
    """worker 只领 QUEUED：重启后遗留的 RUNNING 必须被回收，否则永远卡住。

    只回收「很久没更新」的行——同一任务库上另一个健康 worker 每跑完一个阶段
    就会刷新 updated_at，不能被误判成孤儿。
    """
    from datetime import datetime, timedelta, timezone

    repo = SqliteRepo(tmp_path / "t.db")
    repo.create_run("stale", ["s1"], {"note": "x"})
    repo.create_run("alive", ["s2"], {"note": "y"})
    for run_id in ("stale", "alive"):
        repo.update_status(run_id, 1, "RUNNING", "cluster")

    # 把 stale 的 updated_at 改到 10 分钟前（模拟上一进程留下的）
    old = (datetime.now(timezone.utc) - timedelta(minutes=10)).isoformat()
    with repo._connect() as c:  # noqa: SLF001 - 测试直接造状态
        c.execute("UPDATE runs SET updated_at=? WHERE run_id='stale'", (old,))

    n = repo.reclaim_running(stale_seconds=120)
    assert n == 1
    assert repo.get_run("stale", 1).status == "FAILED"  # type: ignore[union-attr]
    assert "中断" in repo.get_run("stale", 1).error  # type: ignore[union-attr]
    assert repo.get_run("alive", 1).status == "RUNNING"  # type: ignore[union-attr]


def test_all_runs_can_include_history(tmp_path: Path) -> None:
    """列表默认只给最新版；勾「显示历史版本」时要能拿到每一版。

    历史版只靠报告区分（产物文件被覆盖），所以 revision 号必须原样带出来。
    """
    repo = SqliteRepo(tmp_path / "t.db")
    repo.create_run("a", ["s1"], {"note": "x"})
    repo.create_run("a", ["s1"], {"note": "y"})
    repo.create_run("a", ["s1"], {"note": "z"})

    latest = repo.all_runs()
    assert [r["revision"] for r in latest] == [3]

    everything = repo.all_runs(include_history=True)
    assert sorted(r["revision"] for r in everything) == [1, 2, 3]
    assert all(r["run_id"] == "a" for r in everything)
    assert everything[0]["parent_revision"] == 2      # 按 revision DESC
