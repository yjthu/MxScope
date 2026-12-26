#!/usr/bin/env python3
"""蛋白 panel 质控：检出率、同型对照背景、逐 FOV 信号衰减。

独立于 RNA 主线：不读 h5ad、不进任务队列、不产生 revision。只看一份蛋白导出。

用法::

    python protein_qc.py --dir <样本目录> --out <输出目录> [--min-intensity 1.0]

输出（前端与报告按文件名取）::

    protein_summary.json   汇总（KPI、背景阈值、逐抗体表、逐 FOV 表）
    protein_markers.csv    逐抗体：中位强度 / p90 / 检出率 / 是否低于背景
    protein_fov.csv        逐视野：细胞数 / 单细胞抗体信号中位数
    protein_qc.png / .pdf  左：检出率排序；右：逐 FOV 信号总量
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

# 允许在平台根目录直接跑（脚本常被 remote mode 以绝对路径调用）
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from cosmx_platform.services import protein, protein_style as PS  # noqa: E402


def _plot(summary: dict, out: Path) -> list[Path]:
    """两张图：抗体可用性 + 视野均一性。"""
    mk = summary.get("markers") or []
    fov = (summary.get("fov") or {}).get("rows") or []
    PS.apply()
    # 抗体多的时候固定 4 英寸会把 y 轴标签叠成一团：高度按条数放大
    h = max(4.4, min(12.0, 0.14 * max(len(mk), 1) + 1.6))
    fig, axes = plt.subplots(1, 2, figsize=(11.6, h), dpi=170)

    ax = axes[0]
    if mk:
        names = [m["marker"] for m in mk][::-1]
        vals = [m["frac_detected"] * 100 for m in mk][::-1]
        undet = [m.get("tier") == "undetected" for m in mk][::-1]
        colors = [PS.RED if b else PS.TEAL for b in undet]
        ax.barh(range(len(names)), vals, color=colors, height=0.72)
        ax.set_yticks(range(len(names)))
        ax.set_yticklabels(names, fontsize=max(4.6, min(6.4, 260 / max(len(names), 1))))
        ax.set_xlabel("cells above isotype reference (%)", fontsize=8)
        ax.set_title(
            f"Antibody detection  n={summary['n_analytes']}  "
            f"strong={summary['n_usable']} "
            f"marginal={summary['n_marginal']} "
            f"undetected={summary['n_below_background']}", fontsize=9)
        ax.tick_params(labelsize=7)
        ax.set_xlim(0, 100)
        ax.grid(axis="x", lw=0.3, alpha=0.4)
        ax.text(0.99, 0.01, "red = bright tail not above isotype background",
                transform=ax.transAxes, ha="right", fontsize=6.5, color=PS.RED)
    else:
        ax.text(0.5, 0.5, "no markers", ha="center", va="center")
        ax.axis("off")

    ax = axes[1]
    if fov:
        tot = np.array([r["median_total"] for r in fov], dtype=float)
        cells = np.array([r["n_cells"] for r in fov], dtype=float)
        order = np.argsort(-tot)
        ax.plot(tot[order], "o-", ms=2.6, lw=0.9, color=PS.TEAL)
        med = float(np.median(tot))
        ax.axhline(med, ls="--", lw=0.9, color=PS.GOLD)
        ax.axhline(med * 0.5, ls=":", lw=0.9, color=PS.RED)
        ax.set_xlabel("FOV (sorted by signal)", fontsize=8)
        ax.set_ylabel("median antibody signal per cell", fontsize=8)
        ax.set_title(
            f"Per-FOV uniformity  n={len(fov)} FOVs  "
            f"low={summary['fov']['decay'].get('n_low_fov', '—')}", fontsize=9)
        ax.tick_params(labelsize=7)
        ax.grid(lw=0.3, alpha=0.4)
        corr = float(np.corrcoef(tot, cells)[0, 1]) if len(tot) > 2 else float("nan")
        if np.isfinite(corr):
            ax.text(0.02, 0.04, f"r(signal, n_cells) = {corr:.2f}",
                    transform=ax.transAxes, fontsize=6.5, color=PS.MUTED)
        two = (summary.get("fov") or {}).get("decay", {}).get("two_population")
        if two:
            ax.text(0.98, 0.92,
                    f"two groups: {two['n_low']}×~{two['low_median']:.0f} / "
                    f"{two['n_high']}×~{two['high_median']:.0f} (×{two['ratio']:.1f})",
                    transform=ax.transAxes, ha="right", fontsize=6.5, color=PS.RED)
    else:
        ax.text(0.5, 0.5, "no FOV info", ha="center", va="center")
        ax.axis("off")

    fig.tight_layout()
    png = out / "protein_qc.png"
    pdf = out / "protein_qc.pdf"
    fig.savefig(png, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True, help="蛋白导出所在样本目录")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threshold-percentile", type=float, default=90.0,
                    help="背景阈值取同型对照（同一归一化尺度）的该分位点")
    ap.add_argument("--min-intensity", type=float, default=1.0,
                    help="无同型对照时的兜底下限")
    ap.add_argument("--max-cells", type=int, default=0,
                    help=">0 时按 FOV 均匀抽稀，用于快速预览")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        bundle = protein.load_bundle(args.dir, max_cells=args.max_cells)
    except (FileNotFoundError, ValueError) as exc:
        print(f"[error] {exc}", flush=True)
        payload = {"error": str(exc), "status": "NO_PROTEIN_DATA"}
        (out / "protein_summary.json").write_text(
            json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
        return 2

    summary = protein.qc(bundle, min_intensity=args.min_intensity,
                         threshold_percentile=args.threshold_percentile)
    summary["status"] = "OK"
    summary["source"] = bundle.source
    files = protein.write_outputs(bundle, summary, out)
    figs = _plot(summary, out)
    summary["files"] = [p.name for p in
                        list(files.values()) + figs]
    (out / "protein_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"[done] cells={summary['n_cells']} fov={summary['n_fov']} "
          f"analytes={summary['n_analytes']} usable={summary['n_usable']} "
          f"strong={summary['n_usable']} marginal={summary['n_marginal']} "
          f"undetected={summary['n_below_background']} "
          f"isotype_ref={summary['background']['isotype_reference']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
