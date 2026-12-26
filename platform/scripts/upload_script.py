#!/usr/bin/env python3
"""把脚本传到服务器 code/ 目录（分析模块实际执行的位置）。

用法：
    .venv/Scripts/python.exe scripts/upload_script.py fov_detail.py   # 单/多个
    .venv/Scripts/python.exe scripts/upload_script.py --all           # 全量

名字先在 platform/remote_scripts/ 找（独立模块），找不到再去仓库根的 code/
（主线 10 个阶段脚本）。两处改了都要传，否则远程跑的是旧版本——典型症状是
argparse 报 unrecognized arguments 或结果与本地不一致。

远程路径取 analysis.code_root / code_subdir（profile 感知），改了部署目录不用改这里。
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import paramiko

ROOT = Path(__file__).resolve().parents[1]


def main(argv: list[str]) -> int:
    if not argv:
        print("用法: upload_script.py <script.py> [...]  或  --all")
        return 2
    if argv == ["--all"]:
        # 全部脚本都要传：不只 cosmx_*.py。辅助模块（plotstyle / tissue_markers /
        # panel_coverage ...）缺一个，服务器上的脚本会走「内置兜底」而不是报错——
        # 实测只传 cosmx_* 时 tissue_markers.py 从未上传，6K 皮层在服务器上注释
        # 退化回通用 marker（Plasma/Epithelial 混判，脑谱系全丢）。
        names = set()
        for folder in (ROOT / "remote_scripts", ROOT.parent / "code"):
            names.update(p.name for p in folder.glob("*.py"))
        argv = sorted(names)
    sys.path.insert(0, str(ROOT / "src"))
    from cosmx_platform.config import analysis_config, get_settings

    s = get_settings()
    a = analysis_config(s)
    host, user = a.get("ssh_host"), a.get("ssh_user")
    code_root = a.get("code_root")
    sub = a.get("code_subdir") or "code"
    # code_subdir 可能是列表（本地模式的多级搜索），远程只认第一个
    sub = (sub[0] if isinstance(sub, (list, tuple)) else sub) or "code"
    password = os.environ.get("COSMX_SSH_PASSWORD") or s.ssh_password
    if not (host and user and password and code_root):
        print("[error] 缺少 ssh_host / ssh_user / 密码 / code_root")
        return 3

    c = paramiko.SSHClient()
    c.set_missing_host_key_policy(paramiko.AutoAddPolicy())
    c.connect(host, username=user, password=password, timeout=30,
              look_for_keys=False, allow_agent=False)
    try:
        sftp = c.open_sftp()
        remote_dir = f"{code_root}/{sub}"
        try:
            sftp.stat(remote_dir)
        except IOError:
            sftp.mkdir(remote_dir)
        for name in argv:
            local = ROOT / "remote_scripts" / name
            if not local.exists():
                local = ROOT.parent / "code" / name
            if not local.exists():
                print(f"[skip] 本地没有 {local}")
                continue
            remote = f"{remote_dir}/{name}"
            sftp.put(str(local), remote)
            sftp.chmod(remote, 0o755)
            print(f"[ok] {name} → {remote} ({local.stat().st_size} B)")
        sftp.close()
    finally:
        c.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
