"""任务库目录（state_dir）的解析规则。

装在 NFS 上的机器必须能把 SQLite 挪到本地盘：``state_dir`` 默认是 ``<home>/runs``，
但 NFSv3 没有 lockd，SQLite 会卡在那里不返回（现场表现是 ``/api/v1/runs`` 超时、
``platform.db`` 停在 0 字节）。这里只锁住解析逻辑，避免以后有人把 override 删掉。
"""
from __future__ import annotations

from pathlib import Path

from cosmx_platform.config import Settings, db_path, seed_state_db, state_dir


def test_state_dir_defaults_to_home_runs(tmp_path: Path) -> None:
    s = Settings(home=tmp_path)
    assert s.state_dir is None
    assert state_dir(s) == tmp_path / "runs"


def test_state_dir_override_from_field(tmp_path: Path) -> None:
    target = tmp_path / "local-state" / "mxscope"
    s = Settings(home=tmp_path, state_dir=target)
    assert state_dir(s) == target


def test_state_dir_override_from_env(tmp_path: Path, monkeypatch) -> None:
    target = tmp_path / "env-state"
    monkeypatch.setenv("COSMX_STATE_DIR", str(target))
    s = Settings(home=tmp_path)
    assert state_dir(s) == target


def test_seed_state_db_copies_bundled_snapshot_only_when_missing(tmp_path: Path) -> None:
    """状态目录挪到本地盘后，首次启动要把随包演示库复制过去（只一次）。"""
    bundle = tmp_path / "runs" / "platform.db"
    bundle.parent.mkdir(parents=True)
    bundle.write_bytes(b"BUNDLED-SNAPSHOT-DB")
    state = tmp_path / "local-state"
    s = Settings(home=tmp_path, state_dir=state)
    assert seed_state_db(s)
    assert db_path(s).read_bytes() == b"BUNDLED-SNAPSHOT-DB"
    # 已有用户库不覆盖
    db_path(s).write_bytes(b"USER-DB")
    assert not seed_state_db(s)
    assert db_path(s).read_bytes() == b"USER-DB"
    # 默认状态目录（就在 <home>/runs）不需要复制
    s2 = Settings(home=tmp_path)
    assert not seed_state_db(s2)


def test_state_dir_expands_user_home(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    s = Settings(home=tmp_path, state_dir="~/state-x")
    assert state_dir(s) == Path("~/state-x").expanduser()
