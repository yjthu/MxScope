"""打包白名单：_remote_cosmx_*.py 是生产脚本，不能被当成草稿剔掉。

历史问题：make_release 把「以下划线开头」一律当开发草稿，于是
``_remote_cosmx_ingest.py`` / ``_segmentation.py`` / ``_integration.py`` /
``_spatial_neighborhood.py`` 四个 STAGES 登记的生产脚本全被扔掉，装好的机器上
对应阶段「找不到脚本」，只表现为可选支线被静默跳过，不报错。
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))


def test_remote_stage_scripts_are_kept() -> None:
    import make_release

    for name in ("_remote_cosmx_ingest.py", "_remote_cosmx_segmentation.py",
                 "_remote_cosmx_integration.py", "_remote_cosmx_spatial_neighborhood.py"):
        assert make_release._keep_underscore(name), f"{name} 会被打包漏掉"
    assert make_release._keep_underscore("__init__.py")
    for name in ("_diag_human.py", "_patch_gt.py", "_check_models.py", "_debug_amb.py"):
        assert not make_release._keep_underscore(name), f"{name} 不该进安装包"


def test_demo_sources_matches_tests() -> None:
    """出厂 sources.yaml 的模板必须能撑起整合校验的测试数据。"""
    import yaml

    p = Path(__file__).resolve().parents[1] / "config" / "sources.demo.yaml"
    reg = (yaml.safe_load(p.read_text(encoding="utf-8")) or {}).get("samples") or {}
    assert reg["kidney_tumor6"]["chip_id"] == reg["kidney_tumor14"]["chip_id"]
    assert reg["mouse_colon_cosmx"]["organism"] != reg["gastric_full"]["organism"]
    # 不能把开发机的真实上机批次号写进模板（拆开写，免得这条断言自己触发扫描）
    blob = p.read_text(encoding="utf-8")
    for token in ("ECEC" + "7413", "Run" + "5458"):
        assert token not in blob


def test_release_normalizes_linux_shell_scripts_to_lf(tmp_path) -> None:
    """CRLF 来源：Windows 工作区里的 release/*.sh 被原样 copy2 进 tar。

    真实 Linux 上执行 `./install.sh` 会因 shebang 末尾带 \\r 直接失败
    （/usr/bin/env: 'bash\\r': No such file or directory）。打包时必须归一到 LF，
    但 .bat 保持 CRLF 不动。
    """
    import make_release

    src = tmp_path / "src"
    (src / "sub").mkdir(parents=True)
    (src / "install.sh").write_bytes(b"#!/usr/bin/env bash\r\nset -euo pipefail\r\n")
    (src / "sub" / "start.sh").write_bytes(b"#!/bin/bash\r\n")
    (src / "run.bat").write_bytes(b"@echo off\r\n")
    dst = tmp_path / "dst"
    make_release.copy_tree(src, dst)
    assert (dst / "install.sh").read_bytes() == b"#!/usr/bin/env bash\nset -euo pipefail\n"
    assert (dst / "sub" / "start.sh").read_bytes() == b"#!/bin/bash\n"
    assert (dst / "run.bat").read_bytes() == b"@echo off\r\n"
    # 包根 install.sh / start.sh 走 copy_first（来源 platform/release/），同样要归一
    rel = tmp_path / "release"
    rel.mkdir()
    (rel / "install.sh").write_bytes(b"#!/usr/bin/env bash\r\n")
    assert make_release.copy_first(dst / "root_install.sh", rel / "install.sh")
    assert (dst / "root_install.sh").read_bytes() == b"#!/usr/bin/env bash\n"


def test_internal_bench_profiles_are_not_packaged() -> None:
    """基准/远程 profile 含分析服务器地址与内网路径，不能进安装包。"""
    import make_release

    for name in ("bench.yaml", "benchlocal.yaml", "local.yaml", "linux.yaml",
                 "windows.yaml", "llm.json"):
        assert name in make_release.SKIP_NAMES, f"{name} 会被打包带出去"

def test_release_bundles_demo_snapshot_into_platform(tmp_path) -> None:
    """Linux 安装包也要带与 Windows 同一份预计算演示快照（platform/runs*）。"""
    import make_release

    snap = tmp_path / "snap"
    files = (
        "runs/a/state.json",
        "runs/platform.db",
        "runs_protein/p/job.json",
        "runs_joint/j/joint_summary.json",
    )
    for rel in files:
        f = snap / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text("{}", encoding="utf-8")
    stage = tmp_path / "stage"
    (stage / "platform").mkdir(parents=True)
    counts = make_release.install_demo_snapshot(stage, snap)
    assert counts == {"runs": 2, "runs_protein": 1, "runs_joint": 1}
    for rel in files:
        assert (stage / "platform" / rel).is_file()
    src = (Path(__file__).resolve().parents[1] / "scripts" / "make_release.py").read_text(
        encoding="utf-8")
    assert "--no-demo-snapshot" in src and "install_demo_snapshot(stage, snap)" in src
