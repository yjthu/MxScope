#!/usr/bin/env python3
"""用随包自带的演示数据跑一遍最小验收链。

装完就能验证「装好了、能算、能出结果」，不需要外部数据：

1. 扫描 ``<仓库根>/data`` 并登记样本（肾脏 1K panel 小样本）；
2. 提交一次 RNA 主流程（单样本、关整合、单点稳定性，约 2 分钟）；
3. 蛋白：对 ``data/protein_demo`` 跑 qc + cluster；
4. 联合分析：RNA 任务 × 蛋白任务（近似模式）；
5. 打印后续命令（``scripts/verify_all.py`` 做完整 37 项体检）。

用法::

    python scripts/bootstrap_demo.py                       # 全部
    python scripts/bootstrap_demo.py --skip protein,joint
"""
from __future__ import annotations

import argparse
import os
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT.parent / "data"
BASE = os.environ.get("COSMX_API_BASE", "http://127.0.0.1:8765/api/v1").rstrip("/")


def call(path: str, method: str = "GET", body: dict | None = None, timeout: int = 300):
    data = None if body is None else json.dumps(body).encode("utf-8")
    req = urllib.request.Request(BASE + path, data=data, method=method,
                                 headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            raw = r.read()
            try:
                return r.status, json.loads(raw.decode("utf-8") or "null")
            except Exception:  # noqa: BLE001
                return r.status, {"_text": raw[:200].decode("utf-8", "replace")}
    except urllib.error.HTTPError as e:
        try:
            return e.code, json.loads(e.read().decode("utf-8"))
        except Exception:  # noqa: BLE001
            return e.code, {}
    except Exception as e:  # noqa: BLE001
        return 0, {"_error": str(e)}


def wait(path: str, done=("COMPLETED", "FAILED"), timeout: int = 1800) -> tuple[dict, float]:
    t0 = time.time()
    job: dict = {}
    while time.time() - t0 < timeout:
        st, job = call(path)
        if st == 200 and str(job.get("status") or "") in done:
            return job, time.time() - t0
        time.sleep(4)
    return job, time.time() - t0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip", default="", help="逗号分隔：rna,protein,joint")
    ap.add_argument("--run-id", default="demo_rna")
    ap.add_argument("--base", default="", help="API 根地址，如 http://127.0.0.1:8777/api/v1")
    args = ap.parse_args()
    if args.base:
        global BASE
        BASE = args.base.rstrip("/")
    skip = {x.strip() for x in args.skip.split(",") if x.strip()}

    st, h = call("/health")
    if st != 200:
        print("服务没起来：先运行 start.sh（或 «启动_Windows.bat»）再执行本脚本")
        return 1
    if not DEMO.is_dir():
        print(f"找不到演示数据：{DEMO}")
        return 1

    print(f"[1/4] 扫描演示数据 {DEMO}")
    st, scan = call("/datasets/scan", "POST", {"path": str(DEMO)})
    rows = [s for s in (scan.get("samples") or []) if s.get("has_expr") and s.get("has_metadata")]
    print(f"      发现 {scan.get('n_found')} 个目录，可用 RNA 样本 {len(rows)} 个")
    if rows:
        call("/datasets/register", "POST", {"samples": rows})

    rna_id = ""
    if "rna" not in skip and rows:
        rna_id = rows[0]["sample_id"]
        print(f"[2/4] 提交 RNA 主流程：{rna_id}")
        st, run = call("/runs", "POST", {
            "run_id": args.run_id,
            "dataset_ids": [rna_id],
            "config": {"confirm_mode": "auto", "language": "zh",
                       "integration": {"enabled": False},
                       "stability": {"enabled": True,
                                     "min_counts_grid": [100],
                                     "resolution_grid": [0.8],
                                     "n_pcs_grid": [30]},
                       "spatial_neighborhood": {"enabled": True,
                                                "radius_um": [30, 50, 100]}},
        })
        if st in (200, 201):
            rec, dur = wait(f"/runs/{args.run_id}", timeout=3600)
            print(f"      状态 {rec.get('status')} · {dur/60:.1f} min")
        else:
            print(f"      提交失败 HTTP {st}: {run}")

    prot_job = ""
    sample_dir = DEMO / "protein_demo"
    if "protein" not in skip and sample_dir.is_dir():
        print(f"[3/4] 蛋白 qc + cluster：{sample_dir.name}")
        st, job = call("/protein/jobs", "POST",
                       {"sample": str(sample_dir), "tasks": ["qc", "cluster"],
                        "params": {"label": "demo"}})
        if st == 200 and job.get("job_id"):
            prot_job = job["job_id"]
            # 蛋白任务的状态是 DONE/FAILED（RNA 才是 COMPLETED），别等错状态
            done, dur = wait(f"/protein/jobs/{prot_job}", done=("DONE", "FAILED"),
                             timeout=3600)
            print(f"      状态 {done.get('status')} · {dur/60:.1f} min · job {prot_job}")
        else:
            print(f"      提交失败 HTTP {st}: {job}")

    if "joint" not in skip and rna_id and prot_job:
        print("[4/4] 联合分析（近似模式）")
        st, pv = call("/joint/preview", "POST",
                      {"run_id": args.run_id, "protein_job_id": prot_job})
        print(f"      对齐诊断 mode={pv.get('mode')} matched={pv.get('n_matched')}")
        st, job = call("/joint", "POST", {"run_id": args.run_id,
                                          "protein_job_id": prot_job, "label": "demo"})
        if st == 200 and job.get("joint_id"):
            done, dur = wait(f"/joint/{job['joint_id']}", done=("DONE", "FAILED"), timeout=900)
            print(f"      状态 {done.get('status')} · {dur:.0f}s")
        else:
            print(f"      提交失败 HTTP {st}: {job}")

    print("\n下一步：完整 37 项体检")
    print(f"  python scripts/verify_all.py --run-id {args.run_id}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
