#!/usr/bin/env python3
"""在远程分析服务器上执行一条命令（或上传文件），用于安装包实测。

背景：本地是 Windows，Linux 侧只能靠远程机器验证。这里复用平台自己的
ssh_host / ssh_user / 密码（config 的 remote profile），不额外维护一套凭证。

用法：
    python scripts/rcli.py run  "uname -a && python3 -V"     # 执行并回显输出
    python scripts/rcli.py put  <本地文件> <远程路径>          # 上传（SFTP，服务器禁用时改用 push）
    python scripts/rcli.py push <本地文件> <远程路径>          # 走 shell 的 cat >，绕开只读 SFTP
    python scripts/rcli.py get  <远程文件> <本地路径>          # 下载

约定：
* 每个 `run` 都是独立的非交互 shell，`cd` 不会保留，路径请写全；
* 命令里的引号由调用方负责，Windows 下建议用单引号包整条命令。
"""
from __future__ import annotations

import os
import posixpath
import sys
from pathlib import Path

import paramiko

ROOT = Path(__file__).resolve().parents[1]


def connect() -> paramiko.SSHClient:
    sys.path.insert(0, str(ROOT / "src"))
    from cosmx_platform.config import analysis_config, get_settings

    s = get_settings()
    a = analysis_config(s)
    host, user = a.get("ssh_host"), a.get("ssh_user")
    password = os.environ.get("COSMX_SSH_PASSWORD") or s.ssh_password
    if not (host and user and password):
        raise SystemExit("[error] 配置里没有 ssh_host / ssh_user / 密码")
    c = paramiko.SSHClient()
    c.set_missing_host_key_policy(paramiko.AutoAddPolicy())
    c.connect(host, username=user, password=password, timeout=30,
              look_for_keys=False, allow_agent=False)
    return c


def main(argv: list[str]) -> int:
    if len(argv) < 2 or argv[0] not in {"run", "put", "push", "get"}:
        print(__doc__)
        return 2
    c = connect()
    try:
        if argv[0] == "run":
            cmd = argv[1]
            _i, out, err = c.exec_command(cmd, timeout=3600, get_pty=False)
            sys.stdout.write(out.read().decode("utf-8", "replace"))
            err_text = err.read().decode("utf-8", "replace")
            if err_text.strip():
                sys.stderr.write(err_text)
            return out.channel.recv_exit_status()

        if argv[0] == "push":
            # 有些服务器把 SFTP 子系统关掉/设成只读（本机就是：put 一律 EACCES），
            # 但 shell 还能用。这种时候直接把字节灌进 `cat >` 的 stdin。
            local, remote = Path(argv[1]), argv[2]
            total = local.stat().st_size
            chan = c.get_transport().open_session()
            chan.exec_command(f"mkdir -p $(dirname {remote}) && cat > {remote}")
            sent = 0
            with local.open("rb") as fh:
                while True:
                    chunk = fh.read(1 << 20)
                    if not chunk:
                        break
                    chan.sendall(chunk)
                    sent += len(chunk)
                    print(f"\r  {sent/1e6:.1f}/{total/1e6:.1f} MB", end="", flush=True)
            chan.shutdown_write()
            rc = chan.recv_exit_status()
            print(f"\nuploaded -> {remote} (rc={rc})")
            return rc

        sftp = c.open_sftp()
        if argv[0] == "put":
            local, remote = Path(argv[1]), argv[2]
            d = posixpath.dirname(remote)
            if d:
                try:
                    sftp.stat(d)
                except IOError:
                    # 逐级建，避免父目录有一层不存在时 mkdir 直接失败
                    parts = d.strip("/").split("/")
                    cur = ""
                    for part in parts:
                        cur = f"{cur}/{part}"
                        try:
                            sftp.stat(cur)
                        except IOError:
                            sftp.mkdir(cur)
            sftp.put(str(local), remote,
                     callback=lambda done, total: print(
                         f"\r  {done/1e6:.1f}/{total/1e6:.1f} MB", end="", flush=True))
            print(f"\nuploaded -> {remote}")
            return 0
        sftp.get(argv[1], argv[2])
        print(f"downloaded -> {argv[2]}")
        return 0
    finally:
        c.close()


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
