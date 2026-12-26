# -*- coding: utf-8 -*-
"""只重渲报告，不重跑分析。

模板改过之后（改措辞、加章节说明），已有任务的 HTML 还是旧文案；重跑整个分析
显然不划算。这个脚本读 run 目录里已有的产物、按当前模板重新生成
``report_r<N>.html``，数字一个都不动。

    python platform/scripts/rerender_reports.py                # 全部任务（含历史版本）
    python platform/scripts/rerender_reports.py audit_rna      # 只渲指定任务
    python platform/scripts/rerender_reports.py --lang en      # 另出英文版
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cosmx_platform.config import db_path, get_settings  # noqa: E402
from cosmx_platform.repositories.sqlite_repo import SqliteRepo  # noqa: E402
from cosmx_platform.services.report import render_report  # noqa: E402


def main() -> int:
    argv = sys.argv[1:]
    lang = ""
    args = []
    i = 0
    while i < len(argv):
        a = argv[i]
        if a.startswith("--lang="):
            lang = a.split("=", 1)[1]
        elif a == "--lang":
            # 文档里写的是 `--lang en`，这里也要认；只认 --lang=en 会静默
            # 渲染成中文并覆盖中文报告（看起来「英文版没生成」）。
            if i + 1 < len(argv) and not argv[i + 1].startswith("--"):
                lang = argv[i + 1]
                i += 1
        elif not a.startswith("--"):
            args.append(a)
        i += 1
    s = get_settings()
    repo = SqliteRepo(db_path(s))
    rows = repo.all_runs(include_history=True)
    if args:
        rows = [r for r in rows if r["run_id"] in set(args)]
    recs = [rec for rec in (repo.get_run(r["run_id"], r["revision"]) for r in rows) if rec]
    if not recs:
        print("没有匹配的任务")
        return 2
    ok = fail = 0
    for rec in sorted(recs, key=lambda r: (r.run_id, r.revision)):
        try:
            out = render_report(rec, language=lang or None)
            print(f"  {rec.run_id} r{rec.revision} -> {out.name}  {out.stat().st_size/1e6:.1f} MB")
            ok += 1
        except Exception as e:  # noqa: BLE001
            print(f"  {rec.run_id} r{rec.revision}  失败：{type(e).__name__}: {e}")
            fail += 1
    print(f"完成：{ok} 份成功，{fail} 份失败")
    return 0 if fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
