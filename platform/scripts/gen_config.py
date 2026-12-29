#!/usr/bin/env python3
"""生成当前机器的本地模式配置档（``config/<profile>.yaml``）。

Windows 由 ``win/launcher.py`` 自己写 ``windows.yaml``；Linux（以及任何
非 Windows 环境）用这个脚本，省得手改绝对路径。

用法::

    python scripts/gen_config.py                # 按当前系统选 profile
    python scripts/gen_config.py --profile linux --port 8765 --data-root data
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

PLATFORM = Path(__file__).resolve().parents[1]
ROOT = PLATFORM.parent

TEMPLATE = """\
# 本地模式配置（由 scripts/gen_config.py 生成，可手改但重新生成会覆盖）
#
# 与 base.yaml 是「深合并」关系：只写和远程模式不一样的部分。
#   remote_mode: false  → 分析在本机子进程里跑
#   code_root           → 包含 code/ 与 platform/ 的仓库根
analysis:
  python: "{python}"
  wrapper: ""
  code_root: "{code_root}"
  code_subdir:
    - "code"
    - "platform/remote_scripts"
  remote_mode: false
  local_data_root: "{data_root}"

server:
  host: "127.0.0.1"
  port: {port}
"""


def fstype(path: Path) -> str:
    """路径所在文件系统的类型；拿不到就返回空串。

    只看 /proc/mounts 里最长的前缀匹配——不必依赖 statvfs（它给不出类型名）。
    """
    best, kind = "", ""
    try:
        with open("/proc/mounts", encoding="utf-8") as fh:
            for line in fh:
                parts = line.split()
                if len(parts) < 3:
                    continue
                mp = parts[1].replace("\\040", " ")
                if str(path) == mp or str(path).startswith(mp.rstrip("/") + "/"):
                    if len(mp) >= len(best):
                        best, kind = mp, parts[2]
    except OSError:
        return ""
    return kind


def local_state_dir() -> Path:
    """给 NFS 安装选一个本地盘上的状态目录（XDG 优先）。"""
    base = os.environ.get("XDG_STATE_HOME") or (Path.home() / ".local" / "state")
    return Path(base) / "mxscope"


def write_env(state_dir: Path) -> Path:
    """把 COSMX_STATE_DIR 写进 platform/.env（Settings 的 env_file 就是这个）。"""
    env = PLATFORM / ".env"
    line = f"COSMX_STATE_DIR={state_dir}"
    keep: list[str] = []
    if env.exists():
        for raw in env.read_text(encoding="utf-8").splitlines():
            if raw.strip().startswith("COSMX_STATE_DIR="):
                continue
            keep.append(raw)
    keep.append(line)
    env.write_text("\n".join(keep).rstrip() + "\n", encoding="utf-8")
    return env


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--profile", default="linux" if sys.platform != "win32" else "windows")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--data-root", default="", help="默认 <仓库根>/data")
    ap.add_argument("--state-dir", default="",
                    help="任务库目录；装在 NFS 上时会自动改到本地盘")
    args = ap.parse_args()

    venv_py = (PLATFORM / ".venv" / ("Scripts/python.exe" if sys.platform == "win32"
                                     else "bin/python"))
    python = venv_py if venv_py.exists() else Path(sys.executable)
    data_root = Path(args.data_root) if args.data_root else ROOT / "data"
    data_root = data_root if data_root.is_absolute() else (ROOT / data_root)
    data_root.mkdir(parents=True, exist_ok=True)

    # 任务库不能放在 NFS 上：SQLite 的锁在 NFSv3 上会卡死（表现是 /api/v1/runs 一直
    # 不返回、platform.db 停在 0 字节）。装在共享盘上的用户必须把状态目录挪到本地。
    state = Path(args.state_dir).expanduser() if args.state_dir else None
    fs = fstype(ROOT)
    if state is None and fs.startswith(("nfs", "cifs", "smb", "9p", "fuse")):
        state = local_state_dir()
    if state is not None:
        state.mkdir(parents=True, exist_ok=True)
        write_env(state)
    else:
        (PLATFORM / "runs").mkdir(parents=True, exist_ok=True)

    out = PLATFORM / "config" / f"{args.profile}.yaml"
    out.write_text(TEMPLATE.format(
        python=str(python).replace("\\", "/"),
        code_root=str(ROOT).replace("\\", "/"),
        data_root=str(data_root).replace("\\", "/"),
        port=args.port,
    ), encoding="utf-8")
    print(f"已写入 {out}")
    print(f"  python       {python}")
    print(f"  code_root    {ROOT}")
    print(f"  data_root    {data_root}")
    if state is not None:
        print(f"  state_dir    {state}   ← 任务库改到本地盘（{fs} 上 SQLite 会卡死）")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
