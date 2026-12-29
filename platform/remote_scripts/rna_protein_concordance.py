#!/usr/bin/env python3
"""RNA × 蛋白一致性：逐抗体检查蛋白信号与对应基因表达是否同向。

独立于 RNA 主线：只读两份导出（蛋白 + RNA 平铺文件），不产生任务、
不写数据库。要求两份数据来自**同一次运行**（同一套细胞分割），否则细胞号
对不上，联合分析不成立。

用法::

    python rna_protein_concordance.py \
        --protein-dir <蛋白导出目录> --rna-dir <RNA 平铺目录> \
        --out <输出目录> [--truth pair_truth.json] [--min-cells 30]

输出::

    rna_protein_pairs.csv    逐对：n / r_cell / p / r_pseudobulk / verdict
    rna_protein_summary.json 汇总（含对齐率、分档计数、真值核对）
    rna_protein_scatter.png/.pdf  代表性强/弱/反向三类的散点
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cosmx_platform.services import protein, protein_rna  # noqa: E402


def _truth_pairs(path: Path) -> tuple[list[tuple[str, str]], dict]:
    """真值里的配对表；反相关对可能同时出现在 pairs 与 anti_pair 里，须去重。"""
    t = json.loads(path.read_text(encoding="utf-8"))
    pairs = [(p["antibody"], p["gene"]) for p in t.get("pairs", [])]
    anti = t.get("anti_pair") or {}
    if anti.get("antibody") and anti.get("gene"):
        pairs.append((anti["antibody"], anti["gene"]))
    return list(dict.fromkeys(pairs)), t


def _check_truth(summary: dict, truth: dict, tol: float = 0.01) -> dict:
    """把算子算出来的 r 与合成真值逐个比对。

    这是这套合成数据的全部价值所在：真值已知，才能说「算子算对了」，
    而不只是「跑出了个数」。
    """
    want = {(p["antibody"], p["gene"]): p["achieved_r"]
            for p in truth.get("pairs", [])}
    anti = truth.get("anti_pair") or {}
    if anti.get("antibody"):
        want[(anti["antibody"], anti["gene"])] = anti.get("achieved_r")
    got = {(r["antibody"], r["gene"]): r.get("r_cell")
           for r in summary.get("pairs", []) if r.get("r_cell") is not None}
    diffs = []
    missing = []
    for k, v in want.items():
        if k not in got or got[k] is None or v is None:
            missing.append(k)
            continue
        diffs.append(abs(got[k] - v))
    return {
        "n_truth": len(want),
        "n_compared": len(diffs),
        "n_missing": len(missing),
        "max_abs_diff": round(max(diffs), 6) if diffs else None,
        "passed": bool(diffs) and max(diffs) <= tol and not missing,
        "tolerance": tol,
        "missing_pairs": [f"{a}|{g}" for a, g in missing],
    }


def _plot(paired, rows: list[dict], out: Path) -> list[Path]:
    pick = []
    for verdict in ("strong", "moderate", "weak", "none", "opposite"):
        for r in rows:
            if r.get("verdict") == verdict:
                pick.append(r)
                break
    pick = pick[:5] or rows[:4]
    if not pick:
        return []
    fig, axes = plt.subplots(1, len(pick), figsize=(3.1 * len(pick), 3.1),
                             dpi=150, squeeze=False)
    for ax, r in zip(axes[0], pick):
        p = paired.protein[r["antibody"]].to_numpy(float)
        g = paired.rna[r["gene"]].to_numpy(float)
        ok = np.isfinite(p) & np.isfinite(g)
        ax.scatter(np.log1p(p[ok]), np.log1p(g[ok]), s=1.6, alpha=0.25,
                   color="#5B4B8A", linewidths=0)
        ax.set_title(f"{r['antibody']} vs {r['gene']}\nr={r['r_cell']:+.2f}"
                     f" ({r['verdict']})", fontsize=8)
        ax.set_xlabel("log1p protein intensity", fontsize=7)
        ax.set_ylabel("log1p RNA count", fontsize=7)
        ax.tick_params(labelsize=6)
    fig.tight_layout()
    png, pdf = out / "rna_protein_scatter.png", out / "rna_protein_scatter.pdf"
    fig.savefig(png, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--protein-dir", required=True)
    ap.add_argument("--rna-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--truth", default="", help="合成样本的真值 json（验证用）")
    ap.add_argument("--min-cells", type=int, default=30)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        bundle = protein.load_bundle(args.protein_dir)
        rna_mat, rna_cells = protein_rna.load_rna_flat(args.rna_dir)
        paired = protein_rna.align(bundle, rna_mat, rna_cells)
    except (FileNotFoundError, ValueError) as exc:
        payload = {"error": str(exc), "status": "ALIGN_FAILED"}
        (out / "rna_protein_summary.json").write_text(
            json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"[error] {exc}", flush=True)
        return 2

    pairs = None
    truth = {}
    if args.truth:
        pairs, truth = _truth_pairs(Path(args.truth))
    summary = protein_rna.concordance(paired, pairs, min_cells=args.min_cells)
    if truth:
        summary["synthetic"] = True
        summary["truth"] = truth.get("note", "")
        summary["truth_check"] = _check_truth(summary, truth)

    df = pd.DataFrame(summary["pairs"])
    df.to_csv(out / "rna_protein_pairs.csv", index=False)
    figs = _plot(paired, summary["pairs"], out)
    summary["files"] = ["rna_protein_pairs.csv"] + [p.name for p in figs]
    summary["status"] = "OK"
    (out / "rna_protein_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    chk = summary.get("truth_check") or {}
    print(f"[done] pairs={summary['n_pairs']} evaluated={summary['n_evaluated']} "
          f"median_r={summary['median_r']} coverage={paired.stats['coverage']}"
          + (f" truth_pass={chk.get('passed')} max_diff={chk.get('max_abs_diff')}"
             if chk else ""), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
