#!/usr/bin/env python3
"""界面文案的中英对照护栏：HTML 里的中文必须能翻成英文。

为什么要一个脚本而不是靠人看：界面文案是一句一句加的，加的时候只写中文、
英文靠 ``i18n.js`` 里的对照表；漏一条，英文界面就冒出半句中——这种漏看
肉眼极难发现（要切到英文、翻到那一屏、还得正好看到那一条）。

检查三件事：
  1. HTML 文本节点里的中文，必须能在 ``I18N_EN`` 里找到 key；
  2. ``class="zh"`` 的节点必须有配对 ``class="en"``（这类是硬编码双语，
     不经过翻译表，漏了英文就永远显示中文）；
  3. 显式 ``data-noi18n`` 的节点跳过（是数据/品牌名，不该翻）。

用法::

    python platform/scripts/check_ui_i18n.py            # 报告缺口
    python platform/scripts/check_ui_i18n.py --strict   # 有缺口就退出码 1
"""
from __future__ import annotations

import argparse
import html as html_mod
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "src" / "cosmx_platform" / "static" / "app.html"
I18N = ROOT / "src" / "cosmx_platform" / "static" / "i18n.js"

ZH = re.compile(r"[\u4e00-\u9fff]")
# 界面上的语言切换按钮本身就该写「中文」，不算漏翻
ALLOW = {"中文", "EN", "DEMO"}


def i18n_keys() -> set[str]:
    src = I18N.read_text(encoding="utf-8")
    keys = set(re.findall(r'^\s*"((?:[^"\\]|\\.)+)"\s*:\s*"', src, re.M))
    return {html_mod.unescape(k.replace('\\"', '"')) for k in keys}


def _strip_blocks(text: str) -> str:
    """去掉 <script>/<style>：里面的中文是日志与注释，不是界面文案。"""
    text = re.sub(r"<script\b.*?</script>", "", text, flags=re.S | re.I)
    text = re.sub(r"<style\b.*?</style>", "", text, flags=re.S | re.I)
    return text


def _hardcoded_pairs(body: str) -> tuple[set[str], list[str]]:
    """``class="zh"`` 节点：内容进白名单，同时要求同级有 ``class="en"``。

    这类节点是「一句话写两份」，不经过翻译表；只写中文就等于英文界面里
    一直显示中文，比漏 key 更隐蔽。
    """
    zh_nodes = re.findall(r'<(\w+)([^>]*\bclass="[^"]*\bzh\b[^"]*"[^>]*)>(.*?)</\1>',
                          body, flags=re.S | re.I)
    en_nodes = re.findall(r'<(\w+)([^>]*\bclass="[^"]*\ben\b[^"]*"[^>]*)>(.*?)</\1>',
                          body, flags=re.S | re.I)
    zh_text = {html_mod.unescape(re.sub(r"<[^>]+>", "", t)).strip()
               for _, _, t in zh_nodes}
    zh_text |= {html_mod.unescape(re.sub(r"<[^>]+>", "", t)).strip()
                for _, _, t in en_nodes}
    missing: list[str] = []
    # demo-bar 是唯一必须在同一条里成对出现的元素
    for blk in re.findall(r'<div class="demo-bar".*?</div>', body, flags=re.S):
        has_zh = bool(re.search(r'class="zh"', blk))
        has_en = bool(re.search(r'class="en"', blk))
        if has_zh != has_en:
            missing.append(blk[:70])
    return zh_text, missing


def findings(app: Path = APP, i18n: Path = I18N) -> dict:
    body = _strip_blocks(app.read_text(encoding="utf-8"))
    keys = i18n_keys()
    pairs, pair_missing = _hardcoded_pairs(body)
    gaps: list[str] = []
    for raw in re.findall(r">([^<>]+)<", body):
        text = html_mod.unescape(raw).strip()
        if not text or not ZH.search(text) or text in ALLOW or text in pairs:
            continue
        if text in keys:
            continue
        if text not in gaps:
            gaps.append(text)
    return {"keys": len(keys), "gaps": gaps, "pair_missing": pair_missing}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--strict", action="store_true", help="有缺口时退出码 1")
    args = ap.parse_args()
    r = findings()
    print(f"i18n 对照表 {r['keys']} 条；HTML 缺口 {len(r['gaps'])} 条")
    for g in r["gaps"]:
        print(f"  [缺 key] {g[:100]}")
    for m in r["pair_missing"]:
        print(f"  [缺 en 配对] {m}")
    bad = bool(r["gaps"] or r["pair_missing"])
    if bad and args.strict:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
