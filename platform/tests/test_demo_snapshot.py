"""演示快照的两个关键行为：路径脱敏、清理调参残留。

快照是发给别人看的（云上只读演示），所以
* 任务库与 JSON 里不能留开发机的绝对路径；
* module_jobs 里的 FAILED / INTERRUPTED 记录要清掉，且每种模块只留最近一次成功。
"""
from __future__ import annotations

import importlib.util
import sqlite3
from pathlib import Path

import pytest


@pytest.fixture(scope="module")
def snap_mod():
    path = Path(__file__).resolve().parents[1] / "scripts" / "make_demo_snapshot.py"
    spec = importlib.util.spec_from_file_location("_snap_probe", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)          # 语法错误会在这里直接暴露
    return mod


def test_sanitize_replaces_windows_path(snap_mod) -> None:
    pairs = [(r"E:\proj", "/app"), ("E:/proj", "/app"),
             ("/app/data_local", "/app/data"), (r"/app\data_local", "/app/data")]
    # /app 路径里的残留反斜杠统一成正斜杠（显示规范化）
    assert snap_mod.sanitize(r"E:\proj\runs\x", pairs) == "/app/runs/x"
    assert snap_mod.sanitize(r"E:\proj\data\x", pairs) == "/app/data/x"
    assert snap_mod.sanitize("E:/proj/data_local/kidney", pairs) == "/app/data/kidney"
    # 任务库里存的是单反斜杠路径，替换后不能留 data_local
    assert snap_mod.sanitize(r"E:\proj\data_local", pairs) == "/app/data"
    # 不含路径的文本原样返回
    assert snap_mod.sanitize("plain text", pairs) == "plain text"


def test_clean_db_drops_failed_and_duplicates(snap_mod, tmp_path: Path) -> None:
    db = tmp_path / "t.db"
    conn = sqlite3.connect(db)
    conn.executescript(
        """
        CREATE TABLE module_jobs (job_id TEXT, run_id TEXT, module_id TEXT,
                                  status TEXT, error TEXT, created_at TEXT);
        CREATE TABLE samples (sample_id TEXT, data_root TEXT);
        """
    )
    rows = [
        ("j1", "r", "seg_view", "DONE", "", "2026-12-08T06:00:00"),
        ("j2", "r", "seg_view", "DONE", "", "2026-12-08T07:00:00"),
        ("j3", "r", "niche", "FAILED", r"E:\proj\tmp missing", "2026-12-08T08:00:00"),
        ("j4", "r", "niche", "DONE", "", "2026-12-08T09:00:00"),
    ]
    conn.executemany("INSERT INTO module_jobs VALUES (?,?,?,?,?,?)", rows)
    conn.execute("INSERT INTO samples VALUES ('s1', ?)", (r"E:\proj\data_local\s1",))
    conn.commit()
    conn.close()

    info = snap_mod.clean_db(db, [(r"E:\proj\data_local", "/app/data"),
                                  (r"E:\proj", "/app")])

    conn = sqlite3.connect(db)
    left = conn.execute(
        "SELECT job_id, module_id, status FROM module_jobs ORDER BY module_id").fetchall()
    sample = conn.execute("SELECT data_root FROM samples").fetchone()[0]
    conn.close()
    assert info["dropped_jobs"] == 2          # 一条 FAILED + 一条旧的重复
    assert left == [("j4", "niche", "DONE"), ("j2", "seg_view", "DONE")]
    assert "data_local" not in sample and sample.startswith("/app/data")
