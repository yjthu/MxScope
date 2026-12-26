# -*- coding: utf-8 -*-
"""取厂商导出的细胞类型 profile（CosMx 原生），给 scripts/ref_check.py 用。

为什么不在安装包里带：这是第三方数据（NanoString/Bruker 的 CosMx-Cell-Profiles
仓库），随安装包分发不合适；需要时按需下载到 ``config/ref_profiles/``。

网络说明：``raw.githubusercontent.com`` 在部分内网/代理下不可达，而
``api.github.com`` 通常可达，所以这里走 GitHub Contents API 取原文
（Accept: application/vnd.github.raw）。

    python platform/scripts/fetch_ref_profiles.py --list
    python platform/scripts/fetch_ref_profiles.py --human Kidney_1k
"""
from __future__ import annotations

import argparse
import json
import sys
import urllib.request
from pathlib import Path

API = "https://api.github.com/repos/Nanostring-Biostats/CosMx-Cell-Profiles/contents"
REPO = "Nanostring-Biostats/CosMx-Cell-Profiles"


def _get(url: str) -> bytes:
    req = urllib.request.Request(url, headers={
        "Accept": "application/vnd.github.raw",
        "User-Agent": "mxscope-ref-profiles",
    })
    with urllib.request.urlopen(req, timeout=60) as r:   # noqa: S310 - 固定域名
        return r.read()


def _list(species: str) -> list[str]:
    data = json.loads(_get(f"{API}/{species}").decode("utf-8"))
    return [x["name"] for x in data if x.get("type") == "dir"]


def out_dir() -> Path:
    return Path(__file__).resolve().parents[1] / "config" / "ref_profiles"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true", help="列出仓库里可用的目录")
    ap.add_argument("--species", default="Human", choices=("Human", "Mouse"))
    ap.add_argument("--profile", default="", help="目录名，如 Kidney_1k")
    args = ap.parse_args()

    if args.list:
        print("\n".join(_list(args.species)))
        return 0
    if not args.profile:
        ap.error("需要 --profile（或用 --list 看有哪些）")

    base = f"{API}/{args.species}/{args.profile}"
    files = json.loads(_get(base).decode("utf-8"))
    targets = [f for f in files if f["name"].endswith((".profiles.csv", ".metadata.json"))]
    if not targets:
        raise SystemExit(f"{args.profile} 里没有 profiles.csv")

    dst = out_dir()
    dst.mkdir(parents=True, exist_ok=True)
    for f in targets:
        raw = _get(f"{base}/{f['name']}")
        (dst / f["name"]).write_bytes(raw)
        print(f"  {f['name']}  {len(raw)/1e6:.2f} MB")
    (dst / "SOURCE.txt").write_text(
        f"来源：https://github.com/{REPO} ({args.species}/{args.profile})\n"
        "用途：scripts/ref_check.py 做同平台粗谱系核对；不随安装包分发。\n"
        "引用：见该仓库说明；商业使用前请自行确认许可。\n", encoding="utf-8")
    print(f"[done] {dst}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
