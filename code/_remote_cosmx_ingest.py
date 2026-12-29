#!/usr/bin/env python3
"""Data ingestion: register an already-present local dataset, or download from Zenodo.

Minimal implementation. Stage contract:
  --dataset-id ID  --source-type local|zenodo  --dir PATH (local) or --record-id ID (zenodo)
"""
from __future__ import annotations
import argparse, json, os, shutil
from pathlib import Path

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset-id", required=True)
    ap.add_argument("--source-type", choices=["local", "zenodo"], default="local")
    ap.add_argument("--dir", default="")
    ap.add_argument("--record-id", default="")
    ap.add_argument("--file-patterns", default="exprMat*,metadata*,fov_positions*")
    ap.add_argument("--expected-total-bytes", type=int, default=0)
    ap.add_argument("--manifest-out", default="",
                    help="把接入契约另存一份到 run 目录（平台拉回后可展示）")
    ap.add_argument("--h5ad", default="",
                    help="输入已是 canonical h5ad：只写接入契约，不拷目录")
    args = ap.parse_args()
    if args.h5ad:
        # h5ad 入口没有「厂商目录」可拷，但报告第 2 章两段都读 manifest，
        # 少了它读者就判断不了这份 gene panel 的来路与分辨率上限。
        from cosmx_intake import describe_h5ad

        info = describe_h5ad(args.h5ad)
        payload = json.dumps(info, ensure_ascii=False, indent=2)
        if args.manifest_out:
            mo = Path(args.manifest_out)
            mo.parent.mkdir(parents=True, exist_ok=True)
            mo.write_text(payload, encoding="utf-8")
        print(json.dumps({"dataset_id": args.dataset_id, "mode": "h5ad",
                          "path": args.h5ad, "vendor": info.get("vendor", ""),
                          "panel": info.get("panel", {}),
                          "spatial": info.get("spatial", {}),
                          "runnable": info.get("runnable"),
                          "blocking": info.get("blocking", [])},
                         ensure_ascii=False))
        return 0
    root = Path(os.environ.get("COSMX_DATA_ROOT", "data/raw"))
    target = root / args.dataset_id
    if args.source_type == "local":
        src = Path(args.dir)
        if not src.exists():
            raise SystemExit(f"source dir not found: {src}")
        target.parent.mkdir(parents=True, exist_ok=True)
        if src.resolve() != target.resolve():
            if target.exists():
                # 不用 rmtree：本机注入了批量删除守卫（>50 条目直接 SystemExit），
                # 移进同分区的 .trash 只是改名，既安全又留了现场。
                trash = root / ".trash"
                trash.mkdir(parents=True, exist_ok=True)
                import time
                shutil.move(str(target), str(trash / f"{target.name}-{int(time.time())}"))
            shutil.copytree(src, target)
        files = sorted(p.name for p in target.iterdir())
        # 接入契约：把「这是什么平台的目录、缺什么、怎么映射到 canonical」写进
        # manifest.json，后续阶段与报告不必各自猜文件名。只做探测，不改数据。
        intake: dict = {}
        try:
            from cosmx_intake import detect

            intake = detect(target, with_panel_genes=True)
            genes = (intake.get("panel") or {}).pop("genes", None) or []
            if genes:
                # panel × 组织的覆盖矩阵：这份 panel 能判到什么分辨率，是数据的
                # 上限、与算法无关。提前算好写进契约，报告与预检都不用重算。
                import panel_coverage as pc

                intake["coverage"] = {sp: pc.matrix(genes, sp)
                                      for sp in ("human", "mouse")}
            payload = json.dumps(intake, ensure_ascii=False, indent=2)
            (target / "manifest.json").write_text(payload, encoding="utf-8")
            if args.manifest_out:
                mo = Path(args.manifest_out)
                mo.parent.mkdir(parents=True, exist_ok=True)
                mo.write_text(payload, encoding="utf-8")
        except Exception as exc:  # noqa: BLE001 - 探测失败不该阻断接入
            print(f"[warn] intake manifest skipped: {exc}", flush=True)
        print(json.dumps({"dataset_id": args.dataset_id, "mode": "local",
                          "path": str(target), "files": files,
                          "vendor": intake.get("vendor", ""),
                          "panel": intake.get("panel", {}),
                          "spatial": intake.get("spatial", {}),
                          "runnable": intake.get("runnable"),
                          "blocking": intake.get("blocking", [])},
                         ensure_ascii=False))
        return 0
    raise SystemExit("zenodo ingestion requires network layer; use local for now")

if __name__ == "__main__":
    raise SystemExit(main())
