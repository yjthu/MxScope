"""Fetch / upload one file over SFTP (development helper).

Usage:
  python scripts/_remote_file.py get <remote> <local>
  python scripts/_remote_file.py put <local> <remote>
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import paramiko

ROOT = Path(__file__).resolve().parents[1]
ENV = ROOT / "platform" / ".env"


def load_env() -> dict[str, str]:
    env: dict[str, str] = {}
    if ENV.exists():
        for line in ENV.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if line and not line.startswith("#") and "=" in line:
                k, v = line.split("=", 1)
                env[k.strip()] = v.strip()
    env.update({k: v for k, v in os.environ.items() if k.startswith("COSMX_")})
    return env


def main() -> int:
    if len(sys.argv) < 4:
        print(__doc__)
        return 2
    mode, a, b = sys.argv[1], sys.argv[2], sys.argv[3]
    env = load_env()
    if not env.get("COSMX_SSH_HOST") or not env.get("COSMX_SSH_USER"):
        print("COSMX_SSH_HOST / COSMX_SSH_USER 未设置（写进 platform/.env）")
        return 2
    c = paramiko.SSHClient()
    c.set_missing_host_key_policy(paramiko.AutoAddPolicy())
    c.connect(env["COSMX_SSH_HOST"],
              username=env["COSMX_SSH_USER"],
              password=env["COSMX_SSH_PASSWORD"], timeout=30, look_for_keys=False)
    try:
        # SFTP 的根目录在这台机器上与 shell 不同（chroot），统一走 exec + base64
        if mode == "get":
            _, out, err = c.exec_command(f"base64 -w0 {shlex_quote(a)}")
            raw = out.read().decode("ascii", "replace")
            rc = out.channel.recv_exit_status()
            if rc != 0:
                print("read failed:", err.read().decode("utf-8", "replace")[:300])
                return 1
            import base64
            Path(b).write_bytes(base64.b64decode(raw))
            print("downloaded", a, "->", b, os.path.getsize(b), "bytes")
        elif mode == "put":
            import base64
            payload = base64.b64encode(Path(a).read_bytes()).decode("ascii")
            cmd = (f"echo {payload} | base64 -d > {shlex_quote(b)}")
            _, out, err = c.exec_command(cmd)
            rc = out.channel.recv_exit_status()
            if rc != 0:
                print("write failed:", err.read().decode("utf-8", "replace")[:300])
                return 1
            print("uploaded", a, "->", b, os.path.getsize(a), "bytes")
        else:
            print("unknown mode", mode)
            return 2
    finally:
        c.close()
    return 0


def shlex_quote(s: str) -> str:
    import shlex
    return shlex.quote(s)


if __name__ == "__main__":
    raise SystemExit(main())
