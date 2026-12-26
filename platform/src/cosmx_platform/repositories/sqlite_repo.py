"""SQLite-backed repository for runs, revisions and events."""
from __future__ import annotations

import json
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from cosmx_platform.schemas.analysis import RunRecord


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


# Sample registry columns, declared once so CREATE TABLE and the incremental
# migration can never drift apart (a missing column used to make the whole
# post-run metadata backfill fail silently).
SAMPLE_COLUMNS: dict[str, str] = {
    "sample_id": "TEXT PRIMARY KEY",
    "data_root": "TEXT NOT NULL DEFAULT ''",
    "chip_id": "TEXT NOT NULL DEFAULT ''",
    "tissue": "TEXT NOT NULL DEFAULT ''",
    "organism": "TEXT NOT NULL DEFAULT ''",
    "genotype": "TEXT NOT NULL DEFAULT ''",
    # 实验分组（control / treated / 病变分级……）。和 genotype 分开：分型是生物学
    # 事实，分组是实验设计，样本间差异分析（pseudobulk）只认这一列。
    "condition": "TEXT NOT NULL DEFAULT ''",
    "panel": "TEXT NOT NULL DEFAULT ''",
    "segmentation_mode": "TEXT NOT NULL DEFAULT 'provided'",
    "segmentation_source": "TEXT NOT NULL DEFAULT ''",
    "source": "TEXT NOT NULL DEFAULT 'scan'",
    "has_expr": "INTEGER NOT NULL DEFAULT 0",
    "has_metadata": "INTEGER NOT NULL DEFAULT 0",
    "has_positions": "INTEGER NOT NULL DEFAULT 0",
    "n_cells": "INTEGER NOT NULL DEFAULT 0",
    # FOVindexing.csv 识别出的样本数（一份导出里可能有多个 FFPE/PBS 样本）
    "n_fov_samples": "INTEGER NOT NULL DEFAULT 0",
    # JSON 摘要：[{sample_id, ffpe_id, sample_position, genotype, n_fov}, ...]
    "fov_samples": "TEXT NOT NULL DEFAULT ''",
    # 由哪个含多份样本的目录按 FOV 拆分而来（空=原始/非拆分样本）
    "parent_sample_id": "TEXT NOT NULL DEFAULT ''",
    # 拆分样本的 FOV 子集摘要（JSON：sample_id/ffpe_id/sample_position/n_fov）
    "fov_subset": "TEXT NOT NULL DEFAULT ''",
    "last_run_id": "TEXT NOT NULL DEFAULT ''",
    "last_analyzed_at": "TEXT NOT NULL DEFAULT ''",
    "note": "TEXT NOT NULL DEFAULT ''",
    "updated_at": "TEXT NOT NULL",
}


def _samples_ddl() -> str:
    cols = ",\n                    ".join(f"{k} {v}" for k, v in SAMPLE_COLUMNS.items())
    return f"CREATE TABLE IF NOT EXISTS samples (\n                    {cols}\n                );"


def _ensure_columns(c: sqlite3.Connection, table: str,
                    columns: dict[str, str]) -> list[str]:
    """Add columns that exist in the schema but not in an older database."""
    have = {r["name"] for r in c.execute(f"PRAGMA table_info({table})")}
    added: list[str] = []
    for name, decl in columns.items():
        if name in have or "PRIMARY KEY" in decl:
            continue
        try:
            c.execute(f"ALTER TABLE {table} ADD COLUMN {name} {decl}")
            added.append(name)
        except sqlite3.OperationalError:
            pass  # 并发初始化时已被别的连接加上
    return added


def _queue_positions(c: sqlite3.Connection) -> dict[tuple[str, int], int]:
    """1-based positions of QUEUED runs in the exact order the worker pops them."""
    rows = c.execute(
        "SELECT run_id, revision FROM runs WHERE status='QUEUED' ORDER BY "
        "CASE WHEN queue_order IS NULL THEN 1 ELSE 0 END, "
        "queue_order, created_at, run_id, revision"
    ).fetchall()
    return {(str(r["run_id"]), int(r["revision"])): i for i, r in enumerate(rows, 1)}


class SqliteRepo:
    """Minimal task store using only the standard library."""

    def __init__(self, db_path: Path) -> None:
        self.db_path = db_path
        self.db_path.parent.mkdir(parents=True, exist_ok=True)
        self._init()

    def _connect(self) -> sqlite3.Connection:
        conn = sqlite3.connect(str(self.db_path), timeout=30)
        conn.row_factory = sqlite3.Row
        # 三个写入方（Web 进程、worker 进程、模块线程）共享一个库文件。
        # Windows 的默认 rollback journal 在这种并发下更容易「database is
        # locked」，WAL 让读写互不阻塞；内存库/NFS 上 PRAGMA 会失败，忽略即可。
        try:
            conn.execute("PRAGMA journal_mode=WAL")
            conn.execute("PRAGMA synchronous=NORMAL")
        except sqlite3.DatabaseError:
            pass
        return conn

    def _init(self) -> None:
        with self._connect() as c:
            c.executescript(
                """
                CREATE TABLE IF NOT EXISTS runs (
                    run_id TEXT NOT NULL,
                    revision INTEGER NOT NULL,
                    parent_revision INTEGER,
                    dataset_id TEXT NOT NULL,
                    config TEXT NOT NULL,
                    status TEXT NOT NULL,
                    current_stage TEXT NOT NULL DEFAULT '',
                    created_at TEXT NOT NULL,
                    updated_at TEXT NOT NULL,
                    error TEXT NOT NULL DEFAULT '',
                    queue_order INTEGER,
                    PRIMARY KEY (run_id, revision)
                );
                CREATE TABLE IF NOT EXISTS checkpoints (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    run_id TEXT NOT NULL,
                    revision INTEGER NOT NULL,
                    name TEXT NOT NULL,
                    status TEXT NOT NULL DEFAULT 'WAITING',
                    artifacts TEXT NOT NULL DEFAULT '[]',
                    created_at TEXT NOT NULL,
                    resolved_at TEXT,
                    UNIQUE (run_id, revision, name)
                );
                CREATE TABLE IF NOT EXISTS run_datasets (
                    run_id TEXT NOT NULL,
                    revision INTEGER NOT NULL,
                    dataset_id TEXT NOT NULL,
                    role TEXT NOT NULL DEFAULT 'sample',
                    PRIMARY KEY (run_id, revision, dataset_id)
                );
                CREATE TABLE IF NOT EXISTS events (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    run_id TEXT NOT NULL,
                    revision INTEGER NOT NULL,
                    stage TEXT NOT NULL,
                    status TEXT NOT NULL,
                    message TEXT NOT NULL DEFAULT '',
                    created_at TEXT NOT NULL
                );
                CREATE TABLE IF NOT EXISTS artifacts (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    run_id TEXT NOT NULL,
                    revision INTEGER NOT NULL,
                    name TEXT NOT NULL,
                    path TEXT NOT NULL,
                    kind TEXT NOT NULL,
                    size_bytes INTEGER NOT NULL DEFAULT 0
                );
                CREATE TABLE IF NOT EXISTS dialogs (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    run_id TEXT NOT NULL,
                    revision INTEGER NOT NULL,
                    user_text TEXT NOT NULL,
                    patches TEXT NOT NULL,
                    applied INTEGER NOT NULL,
                    message TEXT NOT NULL DEFAULT '',
                    created_at TEXT NOT NULL
                );
                -- 独立分析模块（FOV 校验、基因表达、分割核查等）的执行记录。
                -- 与 runs 解耦：模块读取已有任务的产物，不产生新的 revision。
                CREATE TABLE IF NOT EXISTS module_jobs (
                    job_id TEXT PRIMARY KEY,
                    module_id TEXT NOT NULL,
                    run_id TEXT NOT NULL DEFAULT '',
                    dataset_id TEXT NOT NULL DEFAULT '',
                    status TEXT NOT NULL,
                    params TEXT NOT NULL DEFAULT '{}',
                    output_dir TEXT NOT NULL DEFAULT '',
                    summary TEXT NOT NULL DEFAULT '',
                    error TEXT NOT NULL DEFAULT '',
                    created_at TEXT NOT NULL,
                    updated_at TEXT NOT NULL
                );
                CREATE INDEX IF NOT EXISTS idx_module_jobs ON module_jobs(module_id, created_at);
                CREATE INDEX IF NOT EXISTS idx_runs_status ON runs(status);
                """
            )
            c.execute(_samples_ddl())
            # 旧库升级：按声明补列，缺一列就整体失败的话回写会静默跳过
            _ensure_columns(c, "samples", SAMPLE_COLUMNS)
            # 队列显式顺序：NULL 表示从未手工调整过，按 created_at 先进先出；
            # 调整过一次后给当前所有 QUEUED 任务写入 1..N，之后新任务排在队尾。
            _ensure_columns(c, "runs", {"queue_order": "INTEGER"})

    def latest_revision(self, run_id: str) -> int:
        with self._connect() as c:
            row = c.execute(
                "SELECT MAX(revision) AS r FROM runs WHERE run_id=?", (run_id,)
            ).fetchone()
        return int(row["r"] or 0)

    def create_run(self, run_id: str, dataset_ids: list[str],
                   config: dict[str, Any]) -> RunRecord:
        """Create a new run revision bound to one or more samples."""
        rev = self.latest_revision(run_id) + 1
        now = _now()
        rec = RunRecord(
            run_id=run_id, revision=rev, parent_revision=None if rev == 1 else rev - 1,
            dataset_ids=list(dataset_ids), config=config, status="QUEUED",
            created_at=now, updated_at=now,
        )
        with self._connect() as c:
            # queue_order 留 NULL：默认按 created_at 先进先出，排在所有已显式
            # 定序的排队任务之后（见 pending()）。
            c.execute(
                "INSERT INTO runs (run_id, revision, parent_revision, dataset_id, "
                "config, status, current_stage, created_at, updated_at, error, "
                "queue_order) VALUES (?,?,?,?,?,?,?,?,?,?,NULL)",
                (run_id, rev, rec.parent_revision, json.dumps(dataset_ids),
                 json.dumps(config, ensure_ascii=False), "QUEUED", "", now, now, ""),
            )
            for ds in dataset_ids:
                c.execute(
                    "INSERT OR IGNORE INTO run_datasets (run_id,revision,dataset_id,role) "
                    "VALUES (?,?,?,?)", (run_id, rev, ds, "sample"),
                )
            c.execute(
                "INSERT INTO events (run_id,revision,stage,status,message,created_at) "
                "VALUES (?,?,?,?,?,?)", (run_id, rev, "INIT", "QUEUED", "", now),
            )
        return rec

    def update_status(self, run_id: str, revision: int, status: str,
                      stage: str = "", error: str = "", message: str = "") -> None:
        """Update the run row and append one event.

        ``message`` 只进事件表、不写 runs.error：像「从注释阶段重跑」这种
        正常动作需要留审计痕迹，但写在 error 上会被界面当成红色报错展示。
        """
        with self._connect() as c:
            # STOPPED 是用户显式终止的终态：中途被杀的任务线程可能还会跑完
            # 当前阶段并尝试写 RUNNING/FAILED，不能让它把「已停止」改回去。
            row = c.execute(
                "SELECT status FROM runs WHERE run_id=? AND revision=?",
                (run_id, revision),
            ).fetchone()
            # 记录已被删除（停止后删除 / 排队时删除）：迟到的 worker 回报
            # 不能再往事件表里写孤儿行，更不能把任务“复活”出来。
            if row is None:
                return
            if row["status"] == "STOPPED" and status != "STOPPED":
                return
            c.execute(
                "UPDATE runs SET status=?, current_stage=?, error=?, updated_at=? "
                "WHERE run_id=? AND revision=?",
                (status, stage, error, _now(), run_id, revision),
            )
            c.execute(
                "INSERT INTO events (run_id,revision,stage,status,message,created_at) "
                "VALUES (?,?,?,?,?,?)",
                (run_id, revision, stage or status, status, message or error, _now()),
            )

    def get_run(self, run_id: str, revision: int | None = None) -> RunRecord | None:
        with self._connect() as c:
            if revision is None:
                row = c.execute(
                    "SELECT * FROM runs WHERE run_id=? ORDER BY revision DESC LIMIT 1",
                    (run_id,),
                ).fetchone()
            else:
                row = c.execute(
                    "SELECT * FROM runs WHERE run_id=? AND revision=?", (run_id, revision)
                ).fetchone()
        if not row:
            return None
        return RunRecord(
            run_id=row["run_id"], revision=row["revision"],
            parent_revision=row["parent_revision"], dataset_ids=json.loads(row["dataset_id"]),
            config=json.loads(row["config"]), status=row["status"],
            current_stage=row["current_stage"], created_at=row["created_at"],
            updated_at=row["updated_at"], error=row["error"],
        )

    def reclaim_running(self, stale_seconds: int = 120) -> int:
        """把上一进程遗留的 RUNNING 任务标成 FAILED。

        worker 只领取 QUEUED，进程被打断（服务重启、机器重启、异常退出）时
        任务会永远停在 RUNNING：界面显示「运行中」，其实没有任何进程在跑，
        也没有人会再动它。启动时回收一次即可。

        只回收 ``updated_at`` 超过 ``stale_seconds`` 没有更新的行：同一任务库上
        若还有另一个健康 worker 在推进，它每跑完一个阶段就会刷新 updated_at，
        不会被误判。ISO 时间串同格式下可直接按字符串比较。
        """
        from datetime import datetime as _dt, timedelta, timezone as _tz
        cutoff = (_dt.now(_tz.utc) - timedelta(seconds=stale_seconds)).isoformat()
        with self._connect() as c:
            rows = c.execute(
                "SELECT run_id, revision, updated_at FROM runs WHERE status='RUNNING'"
            ).fetchall()
        n = 0
        for r in rows:
            if str(r["updated_at"]) < cutoff:
                self.update_status(
                    r["run_id"], r["revision"], "FAILED", "",
                    error="服务重启导致任务中断（启动时自动回收）；重新提交或从该阶段重跑即可",
                )
                n += 1
        return n

    def all_runs(self, include_history: bool = False) -> list[dict[str, Any]]:
        """Latest revision of every run, newest first.

        ``include_history=True`` 返回**所有** revision（历史版本也要能在任务
        列表里查到）；默认仍只给最新版，避免同一任务重复出现。
        """
        def _payload(r: sqlite3.Row, pos: dict[tuple[str, int], int]) -> dict[str, Any]:
            rev = int(r["revision"])
            return {
                "run_id": r["run_id"], "revision": rev,
                "parent_revision": r["parent_revision"],
                "dataset_ids": json.loads(r["dataset_id"]),
                "status": r["status"], "current_stage": r["current_stage"],
                "created_at": r["created_at"], "updated_at": r["updated_at"],
                "error": r["error"],
                "queue_order": r["queue_order"],
                "queue_pos": pos.get((r["run_id"], rev)),
            }

        if include_history:
            with self._connect() as c:
                rows = c.execute(
                    "SELECT * FROM runs ORDER BY run_id, revision DESC"
                ).fetchall()
                pos = _queue_positions(c)
            return [_payload(r, pos) for r in rows]
        with self._connect() as c:
            # 必须按 run_id 逐个取最大 revision。写成
            #   revision IN (SELECT MAX(revision) ... GROUP BY run_id)
            # 拿到的是「所有任务的最高版本号集合」，某个任务的 rev1 只要等于
            # 另一个任务的最高版本就会被一起选出来——列表里于是出现同一 run
            # 的旧版本（甚至两条一模一样的行），点进去却是旧 revision。
            rows = c.execute(
                "SELECT r.* FROM runs r JOIN ("
                "  SELECT run_id, MAX(revision) AS max_rev FROM runs GROUP BY run_id"
                ") m ON r.run_id = m.run_id AND r.revision = m.max_rev "
                "ORDER BY r.updated_at DESC"
            ).fetchall()
            pos = _queue_positions(c)
        return [_payload(r, pos) for r in rows]

    def pending(self) -> list[RunRecord]:
        with self._connect() as c:
            rows = c.execute(
                "SELECT * FROM runs WHERE status='QUEUED' ORDER BY "
                "CASE WHEN queue_order IS NULL THEN 1 ELSE 0 END, "
                "queue_order, created_at, run_id, revision"
            ).fetchall()
        return [
            RunRecord(
                run_id=r["run_id"], revision=r["revision"],
                parent_revision=r["parent_revision"], dataset_ids=json.loads(r["dataset_id"]),
                config=json.loads(r["config"]), status=r["status"],
                current_stage=r["current_stage"], created_at=r["created_at"],
                updated_at=r["updated_at"], error=r["error"],
            )
            for r in rows
        ]

    def claim_queued(self, run_id: str, revision: int) -> bool:
        """Atomically move a QUEUED run to RUNNING before executing it.

        Worker 从 ``pending()`` 拿到记录后、真正开跑前可能已经被用户删除
        （排队任务可直接删除）或停止（QUEUED→STOPPED）。只有仍然处于
        QUEUED 的任务才允许被领取，避免「删掉/停止的排队任务在后台又跑起来」。
        """
        with self._connect() as c:
            cur = c.execute(
                "UPDATE runs SET status='RUNNING', current_stage='INIT', updated_at=? "
                "WHERE run_id=? AND revision=? AND status='QUEUED'",
                (_now(), run_id, revision),
            )
            return cur.rowcount == 1

    def move_queued(self, run_id: str, direction: str) -> dict[str, Any]:
        """Adjust the order of QUEUED runs by swapping with its neighbour.

        第一次调整时把当前全部 QUEUED 任务按现有出队顺序固化为 1..N；之后只
        交换相邻两项。只影响调度领取顺序，不改任务内容与创建时间。
        """
        if direction not in ("up", "down"):
            raise ValueError("direction 只能是 up 或 down")
        with self._connect() as c:
            rows = c.execute(
                "SELECT run_id, revision FROM runs WHERE status='QUEUED' ORDER BY "
                "CASE WHEN queue_order IS NULL THEN 1 ELSE 0 END, "
                "queue_order, created_at, run_id, revision"
            ).fetchall()
            keys = [(str(r["run_id"]), int(r["revision"])) for r in rows]
            hits = [i for i, k in enumerate(keys) if k[0] == run_id]
            if not hits:
                return {"moved": False, "reason": "not_queued",
                        "queue": [k[0] for k in keys], "position": None}
            i = hits[0]
            j = i - 1 if direction == "up" else i + 1
            if j < 0 or j >= len(keys):
                return {"moved": False, "reason": "edge", "run_id": run_id,
                        "position": i + 1, "queue": [k[0] for k in keys]}
            keys[i], keys[j] = keys[j], keys[i]
            for pos, (rid, rev) in enumerate(keys, 1):
                c.execute(
                    "UPDATE runs SET queue_order=? WHERE run_id=? AND revision=?",
                    (pos, rid, rev),
                )
        return {"moved": True, "run_id": run_id, "direction": direction,
                "position": [k[0] for k in keys].index(run_id) + 1,
                "queue": [k[0] for k in keys]}

    def update_config(self, run_id: str, revision: int, config: dict[str, Any]) -> None:
        """Backfill a config snapshot, e.g. a field added after the run started."""
        with self._connect() as c:
            c.execute(
                "UPDATE runs SET config=?, updated_at=? WHERE run_id=? AND revision=?",
                (json.dumps(config, ensure_ascii=False), _now(), run_id, revision),
            )

    def add_checkpoint(self, run_id: str, revision: int, name: str,
                       artifacts: list[str] | None = None) -> None:
        with self._connect() as c:
            c.execute(
                "INSERT OR REPLACE INTO checkpoints "
                "(run_id,revision,name,status,artifacts,created_at) VALUES (?,?,?,?,?,?)",
                (run_id, revision, name, "WAITING",
                 json.dumps(artifacts or []), _now()),
            )

    def checkpoint(self, run_id: str, revision: int, name: str) -> dict[str, Any] | None:
        with self._connect() as c:
            row = c.execute(
                "SELECT * FROM checkpoints WHERE run_id=? AND revision=? AND name=?",
                (run_id, revision, name),
            ).fetchone()
        return dict(row) if row else None

    def resolve_checkpoint(self, run_id: str, revision: int, name: str) -> None:
        with self._connect() as c:
            c.execute(
                "UPDATE checkpoints SET status='APPROVED', resolved_at=? "
                "WHERE run_id=? AND revision=? AND name=?",
                (_now(), run_id, revision, name),
            )

    def add_artifact(self, run_id: str, revision: int, name: str, path: str,
                     kind: str, size_bytes: int = 0) -> None:
        with self._connect() as c:
            c.execute(
                "INSERT INTO artifacts (run_id,revision,name,path,kind,size_bytes) "
                "VALUES (?,?,?,?,?,?)", (run_id, revision, name, path, kind, size_bytes),
            )

    def artifacts(self, run_id: str, revision: int | None = None) -> list[dict[str, Any]]:
        with self._connect() as c:
            if revision is None:
                rows = c.execute(
                    "SELECT * FROM artifacts WHERE run_id=? ORDER BY id", (run_id,)
                ).fetchall()
            else:
                rows = c.execute(
                    "SELECT * FROM artifacts WHERE run_id=? AND revision=? ORDER BY id",
                    (run_id, revision),
                ).fetchall()
        return [dict(r) for r in rows]

    def record_dialog(self, run_id: str, revision: int, user_text: str,
                      patches: list[dict[str, Any]], applied: bool, message: str) -> None:
        with self._connect() as c:
            c.execute(
                "INSERT INTO dialogs (run_id,revision,user_text,patches,applied,message,created_at) "
                "VALUES (?,?,?,?,?,?,?)",
                (run_id, revision, user_text, json.dumps(patches, ensure_ascii=False),
                 int(applied), message, _now()),
            )

    # ---- 独立模块任务 ----

    def create_module_job(self, job_id: str, module_id: str, run_id: str,
                          dataset_id: str, params: dict[str, Any],
                          output_dir: str) -> dict[str, Any]:
        now = _now()
        with self._connect() as c:
            c.execute(
                "INSERT INTO module_jobs (job_id,module_id,run_id,dataset_id,status,params,"
                "output_dir,summary,error,created_at,updated_at) "
                "VALUES (?,?,?,?,'QUEUED',?,?,'','',?,?)",
                (job_id, module_id, run_id, dataset_id,
                 json.dumps(params, ensure_ascii=False), output_dir, now, now),
            )
        return self.get_module_job(job_id) or {}

    def update_module_job(self, job_id: str, **fields: Any) -> None:
        allowed = {"status", "summary", "error", "output_dir"}
        sets, vals = [], []
        for k, v in fields.items():
            if k not in allowed:
                continue
            sets.append(f"{k}=?")
            vals.append(json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else str(v))
        if not sets:
            return
        sets.append("updated_at=?")
        vals.extend([_now(), job_id])
        with self._connect() as c:
            if str(fields.get("status") or "") not in ("", "STOPPED"):
                row = c.execute("SELECT status FROM module_jobs WHERE job_id=?",
                                (job_id,)).fetchone()
                if row is not None and row["status"] == "STOPPED":
                    return
            c.execute(f"UPDATE module_jobs SET {', '.join(sets)} WHERE job_id=?", vals)

    def get_module_job(self, job_id: str) -> dict[str, Any] | None:
        with self._connect() as c:
            row = c.execute("SELECT * FROM module_jobs WHERE job_id=?", (job_id,)).fetchone()
        if not row:
            return None
        out = dict(row)
        try:
            out["params"] = json.loads(out.get("params") or "{}")
        except ValueError:
            out["params"] = {}
        return out

    def module_jobs(self, module_id: str | None = None, run_id: str | None = None,
                    limit: int = 50) -> list[dict[str, Any]]:
        sql = "SELECT * FROM module_jobs"
        where, args = [], []
        if module_id:
            where.append("module_id=?")
            args.append(module_id)
        if run_id:
            where.append("run_id=?")
            args.append(run_id)
        if where:
            sql += " WHERE " + " AND ".join(where)
        sql += " ORDER BY created_at DESC LIMIT ?"
        args.append(limit)
        with self._connect() as c:
            rows = c.execute(sql, args).fetchall()
        out = []
        for r in rows:
            d = dict(r)
            try:
                d["params"] = json.loads(d.get("params") or "{}")
            except ValueError:
                d["params"] = {}
            out.append(d)
        return out

    def all_samples(self) -> list[dict[str, Any]]:
        with self._connect() as c:
            rows = c.execute("SELECT * FROM samples ORDER BY sample_id").fetchall()
        return [dict(r) for r in rows]

    def upsert_sample(self, data: dict[str, Any]) -> None:
        # 列清单直接取自 schema 声明，新增字段不会再漏写到 SQL 里
        fields = [k for k in SAMPLE_COLUMNS if k != "updated_at"]
        # Only update fields explicitly present: a sheet import must not wipe
        # metadata previously supplied by a scan or a manual edit.
        keys = [k for k in fields if k in data]
        values = [data[k] for k in keys] + [_now()]
        cols = ",".join(keys + ["updated_at"])
        marks = ",".join("?" * (len(keys) + 1))
        sets = ",".join(f"{k}=excluded.{k}" for k in keys + ["updated_at"])
        with self._connect() as c:
            c.execute(f"INSERT INTO samples ({cols}) VALUES ({marks}) "
                      f"ON CONFLICT(sample_id) DO UPDATE SET {sets}", values)

    def delete_sample(self, sample_id: str) -> None:
        with self._connect() as c:
            c.execute("DELETE FROM samples WHERE sample_id=?", (sample_id,))

    def delete_samples(self, sample_ids: list[str]) -> int:
        """批量注销样本，返回真正删掉的行数。

        只动 ``samples`` 表：``run_datasets`` 里指向它的历史引用保留，
        删样本不该让跑过的任务从列表里消失（报告仍可打开，只是不再有
        metadata 可回溯）。
        """
        ids = [str(x).strip() for x in sample_ids if str(x).strip()]
        if not ids:
            return 0
        marks = ",".join("?" * len(ids))
        with self._connect() as c:
            cur = c.execute(f"DELETE FROM samples WHERE sample_id IN ({marks})", ids)
        return int(cur.rowcount or 0)

    def sample_run_ids(self, sample_id: str) -> list[str]:
        """用到这个样本的任务（任何 revision 都算），删除前用来提示影响面。"""
        with self._connect() as c:
            rows = c.execute(
                "SELECT DISTINCT run_id FROM run_datasets WHERE dataset_id=? "
                "ORDER BY run_id", (sample_id,)
            ).fetchall()
        return [r["run_id"] for r in rows]

    def events(self, run_id: str, revision: int) -> list[dict[str, Any]]:
        with self._connect() as c:
            rows = c.execute(
                "SELECT stage,status,message,created_at FROM events "
                "WHERE run_id=? AND revision=? ORDER BY id", (run_id, revision)
            ).fetchall()
        return [dict(r) for r in rows]
