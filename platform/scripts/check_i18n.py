#!/usr/bin/env python3
"""Check that every run's Chinese and English reports line up.

    python platform/scripts/check_i18n.py            # 所有任务
    python platform/scripts/check_i18n.py joint_v3   # 指定任务

Two things get checked per revision:

  * structure  — 章节/小节/图/表数量必须相同（不同 = 某一版是旧模板渲染的）
  * residual   — 英文版里不应再出现中文文本节点（模型不可用时最容易漏）

Exit code is 1 when anything is off, so it can gate a release.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cosmx_platform.services.report_i18n import compare, stats  # noqa: E402


def main() -> int:
    args = [a for a in sys.argv[1:]]
    if "-h" in args or "--help" in args:
        print(__doc__)
        return 0
    runs_root = ROOT / "runs"
    want = set(args)
    bad = 0
    rows = []
    # 只检查任务库里登记过的任务：测试用例会直接往 runs/ 写临时目录（o1、o2…），
    # 它们没有配置也没有完整产物，混进来只会让「对齐检查」永远不通过。
    known: set[str] = set()
    try:
        import sqlite3

        with sqlite3.connect(runs_root / "platform.db") as con:
            known = {str(r[0]) for r in con.execute("SELECT DISTINCT run_id FROM runs")}
    except sqlite3.Error:
        known = set()
    orphans = []
    for run_dir in sorted(p for p in runs_root.iterdir() if p.is_dir() and not p.name.startswith(".")):
        if known and run_dir.name not in known:
            orphans.append(run_dir.name)
            continue
        if want and run_dir.name not in want:
            continue
        for zh in sorted(run_dir.glob("report_r*.html")):
            if zh.stem.endswith("_en"):
                continue
            rev = zh.stem.replace("report_", "")
            en = zh.with_name(f"report_{rev}_en.html")
            if not en.is_file():
                rows.append((run_dir.name, rev, "缺英文版", "-", "-"))
                bad += 1
                continue
            res = compare(zh.read_text(encoding="utf-8"), en.read_text(encoding="utf-8"))
            status = "OK" if res["ok"] else "不一致"
            detail = ("—" if res["ok"] else
                      "结构差异 " + json.dumps(res["diffs"], ensure_ascii=False)
                      if res["diffs"] else
                      (f"残留中文 {res['chinese_left']}" if res["chinese_left"]
                       else f"中文标点 {res.get('punct_left', 0)}"))
            rows.append((run_dir.name, rev, status, f"{res['zh']['h2']} 章", detail))
            if not res["ok"]:
                bad += 1
                ex = stats(en.read_text(encoding="utf-8"))["examples"][:2]
                if ex:
                    rows.append((run_dir.name, rev, "", "", f"  例：{ex}"))
    if rows:
        width = max(len(r[0]) for r in rows)
        for name, rev, status, chaps, detail in rows:
            print(f"{name:<{width}}  {rev:<4} {status:<6} {chaps:<6} {detail}")
    else:
        print("没有找到任何报告（runs/ 下为空？）")
    if orphans:
        print(f"（跳过 {len(orphans)} 个不在任务库里的目录：{', '.join(orphans[:6])}"
              + ("…" if len(orphans) > 6 else "") + "）")
    print()
    print("结论：" + ("全部对齐" if bad == 0 else f"{bad} 处需要处理"))
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
