# -*- coding: utf-8 -*-
"""组装 Windows 离线安装包 payload（演示版 / 完整分析版）。

依赖由 ``_internal/_winbuild/{common,full}/runtime`` 预先备好（Python 3.12 嵌入式
+ pip --target）。本脚本只做：复制应用、覆盖最新启动器、种入演示快照、写出启动
bat，然后算出「完整版相对基础版」的增量文件，供 Inno 按 Components 只装一份。

注意：环境里注入了 safe-delete 钩子（一次删 >50 条目会抛 SystemExit），所以这里
**不用 rmtree**，旧的 stage 一律 move 进 ``_internal/.trash/winbuild-old/``。
"""
from __future__ import annotations

import hashlib
import shutil
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]  # platform/scripts/../.. = 仓库根
BUILD = REPO / "_internal" / "_winbuild"
DIST = REPO / "dist"
VER = (REPO / "VERSION").read_text(encoding="utf-8").strip()
APP_FROM = DIST / f"mxscope-{VER}"
STAGE = BUILD / "stage"
BASE = STAGE / "base" / "app"
EXTRA = STAGE / "extra"
SNAP = DIST / "demo-snapshot"
RUNTIME_WEB = BUILD / "common" / "runtime"
RUNTIME_FULL = BUILD / "full" / "runtime"
OLD = REPO / "_internal" / ".trash" / "winbuild-old"

DROP_ROOT = ["install-windows.bat", "start-windows.bat", "stop-windows.bat",
             "install.sh", "start.sh", "requirements-linux.txt"]
DROP_IN_PLATFORM = ["启动_Windows.bat", "停止_Windows.bat", "环境体检.bat"]


def stale(p: Path) -> None:
    if not p.exists():
        return
    OLD.mkdir(parents=True, exist_ok=True)
    dst = OLD / f"{p.name}-{time.strftime('%H%M%S')}"
    shutil.move(str(p), str(dst))


def rm_if(p: Path) -> None:
    if p.exists():
        p.unlink()


def copy_app() -> None:
    if BASE.exists():
        stale(BASE)
    BASE.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(APP_FROM, BASE)
    for n in DROP_ROOT:
        rm_if(BASE / n)
    for n in DROP_IN_PLATFORM:
        rm_if(BASE / "platform" / n)
    shutil.copy2(REPO / "platform" / "win" / "launcher.py",
                 BASE / "platform" / "win" / "launcher.py")
    # 快捷方式与安装器共用的品牌图标（.lnk 指向 .bat 时若不指定图标会显示成黑框）
    shutil.copy2(REPO / "deploy" / "windows" / "mxscope.ico", BASE / "mxscope.ico")


def seed_snapshot() -> None:
    runs = BASE / "platform" / "runs"
    if runs.exists():
        stale(runs)
    shutil.copytree(SNAP / "runs", runs)
    for name in ("runs_protein", "runs_joint"):
        dst = BASE / "platform" / name
        if dst.exists():
            stale(dst)
        if (SNAP / name).exists():
            shutil.copytree(SNAP / name, dst)


def write_bats() -> None:
    start = ("@echo off\r\nsetlocal\r\ncd /d \"%~dp0\"\r\n"
             "if not exist \"%~dp0runtime\\python.exe\" (\r\n"
             "  echo [ERROR] runtime not found. Please reinstall.\r\n"
             "  pause\r\n  exit /b 1\r\n)\r\n"
             "\"%~dp0runtime\\python.exe\" \"%~dp0platform\\win\\launcher.py\" start %*\r\n"
             "if errorlevel 1 pause\r\n")
    stop = ("@echo off\r\nsetlocal\r\ncd /d \"%~dp0\"\r\n"
            "\"%~dp0runtime\\python.exe\" \"%~dp0platform\\win\\launcher.py\" stop\r\n"
            "pause\r\n")
    # 中文文件名给中文用户，同时放一份中性英文文件名（安装器快捷方式/英文用户用）
    for n in ("启动_MxScope.bat", "Start_MxScope.bat"):
        (BASE / n).write_text(start, encoding="ascii")
    for n in ("停止_MxScope.bat", "Stop_MxScope.bat"):
        (BASE / n).write_text(stop, encoding="ascii")


def ensure_runtime_pth(runtime_dir: Path) -> None:
    """让嵌入式 Python 的 ._pth 能找到 code/ 与 remote_scripts/ 里的同目录模块。

    Windows 内置运行时带 python312._pth 时 Python 进入隔离路径模式：不自动把
    脚本所在目录加入 sys.path，PYTHONPATH 也不生效。原先只登记了 ..\\platform\\src，
    于是 `code/cosmx_evaluator.py` 等 `from cosmx_reader import ...` 的脚本在本地
    分析时直接 ModuleNotFoundError（evaluate 阶段必挂）。这里补齐两个代码目录。
    """
    for pth in sorted(runtime_dir.glob("python*._pth")):
        lines = pth.read_text(encoding="utf-8").splitlines()
        changed = False
        for entry in (r"..\code", r"..\platform\remote_scripts"):
            if entry not in lines:
                idx = lines.index("import site") if "import site" in lines else len(lines)
                lines.insert(idx, entry)
                changed = True
        if changed:
            pth.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))


def copy_runtime() -> None:
    dst = BASE / "runtime"
    if dst.exists():
        stale(dst)
    shutil.copytree(RUNTIME_WEB, dst)
    ensure_runtime_pth(dst)


def sha1(p: Path) -> str:
    h = hashlib.sha1()
    with open(p, "rb") as fh:
        while True:
            b = fh.read(1 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def build_extra() -> None:
    if EXTRA.exists():
        stale(EXTRA)
    EXTRA.mkdir(parents=True, exist_ok=True)
    n = 0
    for p in RUNTIME_FULL.rglob("*"):
        if not p.is_file():
            continue
        rel = p.relative_to(RUNTIME_FULL)
        q = RUNTIME_WEB / rel
        if q.exists() and q.stat().st_size == p.stat().st_size and sha1(q) == sha1(p):
            continue
        out = EXTRA / "runtime" / rel   # 相对 {app} 根：与 base 的 runtime/ 对齐
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, out)
        n += 1
    ensure_runtime_pth(EXTRA / "runtime")
    print("extra files:", n)


def main() -> None:
    copy_app()
    seed_snapshot()
    write_bats()
    copy_runtime()
    build_extra()
    (STAGE / "demo.flag").write_text("demo\r\n", encoding="ascii")
    sz = lambda d: round(sum(p.stat().st_size for p in d.rglob("*") if p.is_file()) / 1e6, 1)
    print("base MB:", sz(BASE), "| extra MB:", sz(EXTRA))
    print("base:", BASE)


if __name__ == "__main__":
    main()
