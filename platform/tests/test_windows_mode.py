"""Windows 本地模式（remote_mode=false）的回归测试。

覆盖三件在 POSIX-only 部署里看不出来的事：

* 配置文件按 profile 分层后，分析路径/执行方式真的跟着 profile 走
* 一个 ``code_subdir`` 列能同时解析主线脚本（code/）与独立模块脚本
  （platform/remote_scripts/）
* 本地模式下不再有任何隐式 SSH：同步、图像来源、数据集可用性都走本机
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from cosmx_platform.config import (Settings, analysis_config, data_root_str,
                                   db_path, is_remote, load_raw_config,
                                   runs_root_str)
from cosmx_platform.services.runner import AnalysisRunner
from cosmx_platform.workers.worker import build_context


def _write_configs(home: Path) -> Path:
    cfg = home / "config"
    cfg.mkdir(parents=True, exist_ok=True)
    (cfg / "base.yaml").write_text(
        "analysis:\n"
        "  python: \"linux_py\"\n"
        "  wrapper: \"/srv/run.sh\"\n"
        "  code_root: \"/srv/cosmx\"\n"
        "  remote_data_root: \"/srv/data\"\n"
        "  remote_runs_root: \"/srv/runs\"\n"
        "  ssh_host: \"10.0.0.1\"\n"
        "  ssh_user: \"u\"\n"
        "  remote_mode: true\n"
        "server: {port: 8765}\n",
        encoding="utf-8")
    (cfg / "windows.yaml").write_text(
        "analysis:\n"
        f"  python: \"{(home / 'venv' / 'python.exe').as_posix()}\"\n"
        "  wrapper: \"\"\n"
        f"  code_root: \"{home.as_posix()}\"\n"
        "  code_subdir: [\"code\", \"platform/remote_scripts\"]\n"
        "  remote_mode: false\n"
        f"  local_data_root: \"{(home / 'data' / 'raw').as_posix()}\"\n"
        f"  local_runs_root: \"{(home / 'runs').as_posix()}\"\n",
        encoding="utf-8")
    return cfg


@pytest.fixture
def win_home(tmp_path: Path) -> Path:
    _write_configs(tmp_path)
    return tmp_path


def test_profile_switches_compute_mode(win_home: Path) -> None:
    """同一个 home 下两份 profile，默认（空 profile）仍走远程，windows 走本地。"""
    remote = Settings(home=win_home, config_profile="")
    local = Settings(home=win_home, config_profile="windows")

    assert is_remote(remote) is True
    assert is_remote(local) is False
    # 深合并：windows.yaml 没写的键仍然继承 base.yaml
    assert analysis_config(local)["ssh_host"] == "10.0.0.1"
    assert analysis_config(local)["wrapper"] == ""
    assert data_root_str(remote) == "/srv/data"
    assert data_root_str(local) == (win_home / "data" / "raw").as_posix()
    assert runs_root_str(local) == (win_home / "runs").as_posix()
    assert db_path(local) == win_home / "runs" / "platform.db"
    assert load_raw_config("windows", local)["server"]["port"] == 8765


def test_script_resolution_prefers_existing_subdir(win_home: Path) -> None:
    """主线脚本在 code/、模块脚本在 platform/remote_scripts/，都要能找到。"""
    (win_home / "code").mkdir()
    (win_home / "code" / "cosmx_reader.py").write_text("#", encoding="utf-8")
    (win_home / "platform" / "remote_scripts").mkdir(parents=True)
    (win_home / "platform" / "remote_scripts" / "fov_check.py").write_text(
        "#", encoding="utf-8")
    runner = AnalysisRunner(Settings(home=win_home, config_profile="windows"))

    reader = runner.build_command("cosmx_reader.py", ["--dir", "x"])
    module = runner.build_command("fov_check.py", [])
    assert Path(reader[1]) == win_home / "code" / "cosmx_reader.py"
    assert Path(module[1]) == win_home / "platform" / "remote_scripts" / "fov_check.py"
    # 本地模式没有 .sh 包装脚本，命令第一段就是 python
    assert reader[0] == (win_home / "venv" / "python.exe").as_posix()
    assert reader[2:] == ["--dir", "x"]


def test_remote_command_still_uses_posix_paths(win_home: Path) -> None:
    """远程模式在 Windows 主机上拼命令时不能出现反斜杠。"""
    runner = AnalysisRunner(Settings(home=win_home, config_profile=""))
    cmd = runner.build_command("cosmx_reader.py", ["--dir", "/srv/data/d1"])
    assert cmd == ["/srv/run.sh", "/srv/cosmx/code/cosmx_reader.py",
                   "--dir", "/srv/data/d1"]


def test_missing_script_reports_actionable_error(win_home: Path) -> None:
    runner = AnalysisRunner(Settings(home=win_home, config_profile="windows"))
    res = runner.execute("nope.py", [])
    assert res.ok is False
    assert "找不到分析脚本" in res.stderr
    assert res.returncode == -2


def test_build_context_maps_local_roots(win_home: Path, monkeypatch) -> None:
    """本地模式交给脚本的 run_dir/dataset_path 必须是本机绝对路径。"""
    from cosmx_platform.workers import worker

    rec = SimpleNamespace(run_id="r1", dataset_ids=["s1"],
                          config=SimpleNamespace(annotate={}))
    monkeypatch.setattr(worker, "get_settings",
                        lambda: Settings(home=win_home, config_profile="windows"))
    monkeypatch.setattr("cosmx_platform.services.samples.load_samples", lambda: {})

    ctx = build_context(rec)
    assert ctx["remote"] is False
    assert Path(ctx["run_dir"]) == win_home / "runs" / "r1"
    assert Path(ctx["dataset_path"]) == win_home / "data" / "raw" / "s1"


def test_sync_is_noop_in_local_mode(win_home: Path) -> None:
    from cosmx_platform.services.sync import sync_run

    assert sync_run("r1", Settings(home=win_home, config_profile="windows")) == {
        "copied": 0, "skipped": 0}


def test_image_set_works_without_ssh(win_home: Path, monkeypatch) -> None:
    """本地模式下图像集不「上传」，目录本身就是分析输入，并且能列进来源。"""
    from cosmx_platform.services import images

    s = Settings(home=win_home, config_profile="windows")
    monkeypatch.setattr(images, "_SRC_CACHE", {"ts": 0.0, "data": None})
    raw = win_home / "data" / "raw" / "sample_a" / "CellLabels"
    raw.mkdir(parents=True)
    (raw.parent / "F001_CellLabels.tif").write_bytes(b"x")
    (raw.parent / "F001_Morphology2D.tif").write_bytes(b"x")

    st = images.create("上传测试", s)
    images.add_file(st["set_id"], "F001_cell_labels.png", b"png", s)
    out = images.sync_remote(st["set_id"], s)
    assert out["mode"] == "local"
    assert Path(out["remote_dir"]) == win_home / "data" / "image_sets" / st["set_id"]

    sources = images.list_sources(force=True, s=s)
    kinds = {x["kind"]: x for x in sources}
    assert kinds["upload"]["n_masks"] == 1
    assert kinds["dataset"]["n_images"] == 2
    assert kinds["dataset"]["n_masks"] == 1
