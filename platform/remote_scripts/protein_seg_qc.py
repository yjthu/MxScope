#!/usr/bin/env python3
"""分割质量核查：膜信号够不够强、细胞大小是否离谱、哪些视野该剔除。

为什么值得单独一个模块

蛋白分型的前提是「细胞边界切得对」。CosMx 的分割用形态学通道（Membrane /
PanCK / DNA）做，一旦膜染色弱、组织折叠或核密集，边界会糊在一起；这类问题
在抗体强度分布上看不出来（强度正常但归属错了）。所以用**膜/DNA 信号比**与
**面积分布**这两个与抗体无关的量来查分割，独立于 QC。

口径

* ``mem_dna`` = Channel-Membrane / Channel-DNA（逐细胞）。膜通道只染边界，
  切得好的细胞边界亮、内部暗，比值稳定；比值异常低说明膜信号被摊薄或串到
  邻细胞上。
* 面积用 metadata 的 ``Area``（像素），按 FOV 取中位数：整片视野面积整体
  偏移通常意味着染色/曝光或组织厚度不同。
* 判据是**相对**的：与全体中位数比，低于 0.5 倍或高于 2 倍记为异常视野。
  绝对值随组织类型变化太大，给死阈值只会到处误报。

用法::

    python protein_seg_qc.py --dir <样本目录> --out <输出目录>

输出::

    seg_summary.json   汇总（全局中位数、异常视野清单、指标）
    seg_cells.csv      逐细胞：面积、膜/DNA 比值、所属 FOV
    seg_fov.csv        逐视野：细胞数、面积中位、膜/DNA 中位
    seg_qc.png / .pdf  左：面积分布；右：逐视野膜/DNA（标出异常）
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

from cosmx_platform.services import protein, protein_style as PS  # noqa: E402

MEM = "Channel-Membrane"
DNA = "Channel-DNA"


def _pick(bundle: protein.ProteinBundle, *names: str) -> str:
    lower = {c.lower(): c for c in bundle.matrix.columns}
    for n in names:
        if n.lower() in lower:
            return lower[n.lower()]
    return ""


def analyse(bundle: protein.ProteinBundle,
            low_ratio: float = 0.5, high_ratio: float = 2.0) -> tuple[dict, pd.DataFrame]:
    mem = _pick(bundle, MEM, "Channel-Membrane")
    dna = _pick(bundle, DNA, "Channel-DNA")
    if not mem or not dna:
        raise ValueError(
            "缺少形态学通道（Channel-Membrane / Channel-DNA），无法核查分割；"
            "请确认导出里包含 imaging channels。")

    cells = bundle.cells.copy()
    m = bundle.matrix[mem].to_numpy(float)
    d = bundle.matrix[dna].to_numpy(float)
    eps = np.nanpercentile(d[d > 0], 5) if np.any(d > 0) else 1.0
    ratio = m / np.maximum(d, eps)
    area = pd.to_numeric(cells.get("Area", pd.Series(np.nan, index=cells.index)),
                         errors="coerce").to_numpy(float)

    fov = cells["fov"].to_numpy()
    rows = []
    for f in pd.unique(fov):
        sel = fov == f
        rows.append({
            "fov": str(f),
            "n_cells": int(sel.sum()),
            "area_median": float(np.nanmedian(area[sel])) if np.any(~np.isnan(area[sel])) else None,
            "mem_dna_median": round(float(np.nanmedian(ratio[sel])), 4),
            "mem_dna_p10": round(float(np.nanpercentile(ratio[sel], 10)), 4),
        })
    fov_df = pd.DataFrame(rows).sort_values("mem_dna_median")

    g_area = float(np.nanmedian(area)) if np.any(~np.isnan(area)) else None
    g_ratio = float(np.nanmedian(ratio))
    flags = []
    for r in rows:
        why, why_en = [], []
        if r["mem_dna_median"] < g_ratio * low_ratio:
            why.append(f"膜/DNA 仅为全局的 {r['mem_dna_median']/g_ratio:.2f} 倍")
            why_en.append(f"membrane/DNA at only "
                          f"{r['mem_dna_median']/g_ratio:.2f}× global")
        if g_area and r["area_median"] and r["area_median"] > g_area * high_ratio:
            why.append(f"面积中位为全局的 {r['area_median']/g_area:.2f} 倍")
            why_en.append(f"median area {r['area_median']/g_area:.2f}× global")
        if r["area_median"] and g_area and r["area_median"] < g_area / high_ratio:
            why.append(f"面积中位仅为全局的 {r['area_median']/g_area:.2f} 倍")
            why_en.append(f"median area only {r['area_median']/g_area:.2f}× global")
        if why:
            flags.append({"fov": r["fov"], "why": "；".join(why),
                          "why_en": "; ".join(why_en)})

    summary = {
        "synthetic": False,
        "status": "OK",
        "channels": {"membrane": mem, "dna": dna},
        "n_cells": int(len(cells)),
        "n_fov": int(len(rows)),
        "global": {"area_median": None if g_area is None else round(g_area, 2),
                   "mem_dna_median": round(g_ratio, 4)},
        "thresholds": {"low_ratio": low_ratio, "high_ratio": high_ratio},
        "n_flagged_fov": len(flags),
        "flagged": flags,
        "method": "membrane/DNA ratio + area distribution, FOV-relative thresholds",
        "caveat": "这是相对判据：面积与膜信号的绝对值随组织类型变化很大，"
                  "只用来挑出「与全片明显不同」的视野，不判断细胞类型对错。",
        "caveat_en": "Relative criterion only: absolute area and membrane signal "
                     "vary widely across tissues, so this flags FOVs that clearly "
                     "differ from the rest of the section — it does not judge "
                     "whether a cell type was called correctly.",
    }
    per_cell = pd.DataFrame({
        "cell_key": cells["cell_key"], "fov": cells["fov"],
        "area": area, "mem_dna": np.round(ratio, 4),
    })
    return summary, per_cell, fov_df


def _plot(fov_df: pd.DataFrame, per_cell: pd.DataFrame, summary: dict,
          out: Path) -> list[Path]:
    PS.apply()
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.0), dpi=170)
    ax = axes[0]
    a = per_cell["area"].dropna().to_numpy()
    if a.size:
        ax.hist(a, bins=60, color=PS.TEAL, alpha=0.85, edgecolor="white", linewidth=0.3)
        ax.axvline(summary["global"]["area_median"], color=PS.GOLD, ls="--", lw=1.0)
        ax.set_title(f"Cell area  n={a.size}", fontsize=9.5, loc="left")
        ax.set_xlabel("Area (px)")
    else:
        ax.text(0.5, 0.5, "no area column", ha="center", va="center")
        ax.axis("off")

    ax = axes[1]
    if len(fov_df):
        vals = fov_df["mem_dna_median"].to_numpy()
        flagged = {f["fov"] for f in summary.get("flagged") or []}
        colors = [PS.RED if str(f) in flagged else PS.TEAL
                  for f in fov_df["fov"]]
        ax.scatter(range(len(vals)), vals, s=9, color=colors, linewidths=0)
        ax.axhline(summary["global"]["mem_dna_median"], color=PS.GOLD, ls="--", lw=0.9)
        ax.axhline(summary["global"]["mem_dna_median"] * summary["thresholds"]["low_ratio"],
                   color=PS.RED, ls=":", lw=0.9)
        ax.set_title(f"Per-FOV membrane/DNA  flagged={len(flagged)}", fontsize=9.5, loc="left")
        ax.set_xlabel("FOV (sorted)")
        ax.set_ylabel("median membrane / DNA")
    fig.tight_layout()
    png, pdf = out / "seg_qc.png", out / "seg_qc.pdf"
    fig.savefig(png, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--low-ratio", type=float, default=0.5)
    ap.add_argument("--high-ratio", type=float, default=2.0)
    ap.add_argument("--max-cells", type=int, default=0)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        bundle = protein.load_bundle(args.dir, max_cells=args.max_cells)
        summary, per_cell, fov_df = analyse(bundle, args.low_ratio, args.high_ratio)
    except (FileNotFoundError, ValueError) as exc:
        (out / "seg_summary.json").write_text(
            json.dumps({"error": str(exc), "status": "NO_SEG_CHANNELS"},
                       ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"[error] {exc}", flush=True)
        return 2

    per_cell.to_csv(out / "seg_cells.csv", index=False)
    fov_df.to_csv(out / "seg_fov.csv", index=False)
    figs = _plot(fov_df, per_cell, summary, out)
    summary["files"] = ["seg_cells.csv", "seg_fov.csv"] + [p.name for p in figs]
    (out / "seg_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] cells={summary['n_cells']} fov={summary['n_fov']} "
          f"flagged={summary['n_flagged_fov']} "
          f"mem/dna={summary['global']['mem_dna_median']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
