#!/usr/bin/env python3
"""Ad-hoc remote probe: run one shell command on the analysis server.

Usage: python scripts/_remote_probe.py "shell command"

Credentials come from platform/.env (COSMX_SSH_PASSWORD) or the environment.
Only used during development to inspect legacy scripts' real CLI.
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
            if not line or line.startswith("#") or "=" not in line:
                continue
            k, v = line.split("=", 1)
            env[k.strip()] = v.strip()
    env.update({k: v for k, v in os.environ.items() if k.startswith("COSMX_")})
    return env


def main() -> int:
    if len(sys.argv) < 2:
        print("usage: _remote_probe.py <command>")
        return 2
    env = load_env()
    pwd = env.get("COSMX_SSH_PASSWORD")
    if not pwd:
        print("COSMX_SSH_PASSWORD missing")
        return 2
    host = env.get("COSMX_SSH_HOST", "")
    user = env.get("COSMX_SSH_USER", "")
    if not host or not user:
        print("COSMX_SSH_HOST / COSMX_SSH_USER 未设置（写进 platform/.env）")
        return 2
    c = paramiko.SSHClient()
    c.set_missing_host_key_policy(paramiko.AutoAddPolicy())
    c.connect(host, username=user, password=pwd, timeout=30, look_for_keys=False)
    try:
        _, out, err = c.exec_command(sys.argv[1], timeout=int(env.get("COSMX_PROBE_TIMEOUT", "300")))
        so = out.read().decode("utf-8", "replace")
        se = err.read().decode("utf-8", "replace")
        rc = out.channel.recv_exit_status()
    finally:
        c.close()
    print(so)
    if se.strip():
        print("--- STDERR ---")
        print(se)
    print("--- RC", rc, "---")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
