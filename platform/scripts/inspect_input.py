#!/usr/bin/env python3
"""Pre-flight check for a dataset directory (no analysis, no writes).

    python platform/scripts/inspect_input.py --dir /path/to/dataset
    python platform/scripts/inspect_input.py --h5ad /path/to/adata.h5ad
    python platform/scripts/inspect_input.py --dir ... --tissue kidney
    python platform/scripts/inspect_input.py --dir ... --json out.json

It runs the same contract code the ingest stage uses, so what you see here is
exactly what the pipeline will conclude before any expensive stage starts.

``--tissue`` 额外打印「这份 panel 在该组织上能判到什么分辨率」：预检阶段能
提前知道哪些亚型根本测不到，就不会跑完才问「为什么没有亚型」。
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))

from cosmx_intake import detect, summarize, validate_canonical  # noqa: E402


def _coverage_lines(genes: list[str], tissue: str, species: str) -> list[str]:
    if not genes:
        return []
    import panel_coverage as pc

    lines = []
    for sp in (species,) if species else ("human", "mouse"):
        cov = pc.matrix(genes, sp)
        lines.append(f"  {sp:<6} {pc.one_line(cov, tissue)}")
    return lines


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="")
    ap.add_argument("--h5ad", default="")
    ap.add_argument("--tissue", default="", help="按这个组织打印亚型可判性")
    ap.add_argument("--species", default="", choices=["", "human", "mouse"],
                    help="只算指定物种（默认人鼠各一份）")
    ap.add_argument("--json", default="", help="另存一份完整结果（便于留档/对比）")
    args = ap.parse_args()

    genes: list[str] = []
    if args.h5ad:
        info = validate_canonical(args.h5ad)
        text = "\n".join(f"[{'ok' if c['ok'] else '!!'}] {c['item']}：{c['detail']}"
                         for c in info["checks"])
        text += f"\n可运行：{'是' if info['runnable'] else '否'}"
        if info.get("blocking"):
            text += "（" + "；".join(info["blocking"]) + "）"
        if info.get("coverage"):
            import panel_coverage as pc
            cov = info["coverage"].get(args.species or "human") or {}
            genes = []          # 已算过，不重复读
            text += "\n本 panel 的分辨率：" + pc.one_line(cov, args.tissue)
    elif args.dir:
        root = Path(args.dir)
        if not root.exists():
            raise SystemExit(f"目录不存在：{root}")
        info = detect(root, with_panel_genes=True)
        genes = (info.get("panel") or {}).pop("genes", None) or []
        text = summarize(info)
        if args.tissue and genes:
            text += "\n本 panel 的分辨率（" + (args.tissue or "全组织") + "）："
            text += "\n" + "\n".join(_coverage_lines(genes, args.tissue, args.species))
        elif args.tissue:
            text += "\n[注] 没有读到 panel 基因清单（目录里没有表达矩阵表头），跳过覆盖率"
    else:
        raise SystemExit("需要 --dir 或 --h5ad")

    print(text)
    if args.json:
        Path(args.json).write_text(
            json.dumps(info, ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"\n[已写出] {args.json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
