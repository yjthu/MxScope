#!/usr/bin/env python3
"""重跑稳定性网格与判定，然后同步产物并重渲染报告。

用于「主线已跑完、但稳定性网格被缩减」的场景：补跑完整 3x3 网格后，
判定与报告里的稳健性结论才具备可比性。

用法: python scripts/rerun_stability.py --run-id demo_modules
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cosmx_platform.config import get_settings  # noqa: E402
from cosmx_platform.repositories.sqlite_repo import SqliteRepo  # noqa: E402
from cosmx_platform.services.runner import AnalysisRunner  # noqa: E402
from cosmx_platform.services.stages import STAGES  # noqa: E402
from cosmx_platform.services.sync import sync_run  # noqa: E402
from cosmx_platform.workers.worker import build_context  # noqa: E402


def run_stage(name: str, rec, runner, ctx) -> bool:
    stage = STAGES[name]
    args = stage.args(rec.config, ctx)
    print(f"[rerun] {name}: {stage.script} {' '.join(args)}", flush=True)
    t0 = time.time()
    res = stage.execute(rec.config, runner, ctx)
    dur = time.time() - t0
    if not res.ok:
        print(f"[rerun] {name} FAILED after {dur:.0f}s\n{(res.stderr or res.stdout)[-1500:]}",
              flush=True)
        return False
    print(f"[rerun] {name} ok in {dur/60:.1f} min", flush=True)
    return True


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", default="demo_modules")
    ap.add_argument("--grid", choices=["config", "full"], default="config",
                    help="full = 覆盖为默认 3x3 网格，并把新参数写回 run 配置")
    ap.add_argument("--skip-evaluate", action="store_true")
    args = ap.parse_args()

    s = get_settings()
    repo = SqliteRepo(s.home / "runs" / "platform.db")
    rec = repo.get_run(args.run_id)
    if rec is None:
        print(f"[rerun] run {args.run_id} not found")
        return 2
    if args.grid == "full":
        # 报告里的参数表读的是 run 配置快照，实际网格改了就必须同步写回，
        # 否则读者看到的是「配置的网格」而不是「真正跑过的网格」
        rec.config.stability.update({
            "enabled": True,
            # 留空 = 按工作点派生（v2 口径：网格必须以报告实际参数为中心）
            "min_counts_grid": [],
            "resolution_grid": [],
            "n_pcs_grid": [30],
        })
        with repo._connect() as c:  # noqa: SLF001 - dev-only tool
            c.execute("UPDATE runs SET config=? WHERE run_id=? AND revision=?",
                      (rec.config.model_dump_json(), rec.run_id, rec.revision))
        print("[rerun] config grids reset to auto (derived from working point)", flush=True)
    runner = AnalysisRunner(s)
    ctx = build_context(rec)
    ctx["h5ad"] = f"{ctx['run_dir']}/p1/adata_p1.h5ad"
    ctx["stability_csv"] = f"{ctx['run_dir']}/stability/stability_long.csv"

    stages = ["stability"] if args.skip_evaluate else ["stability", "evaluate"]
    for name in stages:
        if not run_stage(name, rec, runner, ctx):
            return 1
    counts = sync_run(args.run_id)
    print(f"[rerun] synced {counts}", flush=True)
    from cosmx_platform.services.report import render_report
    p = render_report(rec)
    print(f"[rerun] report {p} {p.stat().st_size/1e6:.2f} MB", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
