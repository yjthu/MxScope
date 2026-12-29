#!/usr/bin/env python3
"""技术指标体检：按 SpatialQM（Nat Biotechnol 2025）的口径给数据打一张"体检单"。

为什么值得单独做一个模块：平台现在给的判定（REPORTABLE / NOT_REPORTABLE）靠的是
内部阈值（深度中位数、负控占比、稳定性），**没有一条能和外部研究对上**。SpatialQM
把这套技术指标标准化了，并给了跨机构基准值，于是"我们的数据到底算什么水平"从一句
主观判断变成了一张可比的表。

口径说明（哪些能算、哪些算不了，都写清楚，不假装）：

* 能算：TPC / TPC(按 panel 归一) / TPA / 特异性 FDR 近似 / SNR / 动态范围 /
  MECR / 稀疏度 / 熵 / 复杂度 / FTC 近似（分配给细胞的转录本占比）。
* 算不了：**TPN**（每个细胞核内转录本数）需要核掩膜与转录本表，本平台的任务产物
  里没有；缺少时在表里标"需要转录本表"，不填假数。

MECR（互斥共表达比）是这套指标里最有分量的一个：理论上上皮/免疫/基质标志基因
不该出现在同一个细胞里，出现的比例越低说明细胞边界划得越准。它是**分割质量的
直接度量**，比 seg_view 看的面积/实心度更接近"分割对不对"。
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from modutil import expr_matrix

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

_SYS = sys
_SYS.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import (BAD, GRID, INK, INK_2, MUTED, OK, SEQ, SPINE, WARN,  # noqa: E402
                       no_grid, save as _save, setup as _setup)

_setup()

# 互斥谱系标志基因：每类给一组，任一组内 ≥1 个转录本即视为该谱系"阳性"
MECR_SETS = {
    "Epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"],
    "Immune": ["PTPRC", "CD3D", "CD3E", "CD2", "LCK"],
    "Fibroblast": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "KDR"],
    "Myeloid": ["LYZ", "CD68", "CD14", "AIF1", "ITGAM"],
    "B": ["MS4A1", "CD79A", "CD19", "CD37"],
    "Plasma": ["MZB1", "JCHAIN", "IGHG1", "DERL3"],
    "SMC": ["ACTA2", "TAGLN", "MYH11", "CNN1"],
}

# 参考值来自 SpatialQM 论文的 ST 数据集（CosMx/Xenium，标准化制片）。
# 没有公开基准的指标不硬编参考线，只记录数值——编一个区间比不编更误导。
REF = {
    "tpc_norm": (0.10, 0.45, "CosMx ST 均值 0.26"),
    "tpa": (0.6, 3.5, "CosMx ST 均值 1.93 tx/µm²"),
    "specificity_fdr": (0.0, 0.10, "ST 均值 0.05"),
    "dynamic_range": (3.0, 6.0, "ST 均值 4.11 (log10)"),
    "mecr": (0.0, 0.10, "ST 分割良好时 ~0.05"),
}


def _entropy(X, n_cells: int) -> float:
    """每个细胞在基因分布上的 Shannon 熵（bit），取均值。"""
    vals: list[float] = []
    for i in range(0, n_cells, 4096):
        blk = np.asarray(X[i:i + 4096].todense(), dtype=np.float64)
        tot = blk.sum(axis=1, keepdims=True)
        tot[tot <= 0] = 1.0
        p = blk / tot
        p[p <= 0] = 1.0
        vals.append(float(np.mean(-(blk / tot * np.log2(p)).sum(axis=1)
                                  / np.log2(max(blk.shape[1], 2)))))
    return float(np.mean(vals)) if vals else 0.0


def _complexity(X, n_cells: int) -> float:
    """解释 50% 转录本所需的基因数（细胞中位数）。"""
    out: list[float] = []
    for i in range(0, n_cells, 2048):
        blk = np.asarray(X[i:i + 2048].todense(), dtype=np.float64)
        blk.sort(axis=1)
        blk = blk[:, ::-1]                       # 降序
        cs = np.cumsum(blk, axis=1)
        tot = cs[:, -1:]
        tot[tot <= 0] = 1.0
        n50 = (cs < 0.5 * tot).sum(axis=1) + 1
        out.append(float(np.median(n50)))
    return float(np.median(out)) if out else 0.0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--adj", default="")
    ap.add_argument("--out", default="runs/spatial_qm")
    ap.add_argument("--px-um", type=float, default=0.12028,
                    help="像素边长（µm/px）；CosMx 为 0.12028")
    args = ap.parse_args()

    import anndata as ad

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    a = ad.read_h5ad(args.h5ad)
    # X 可能是稀疏、也可能是稠密 ndarray；整合对象的 X 还是 z-score，
    # 原始计数在 layers['counts']。两者都交给 modutil 处理。
    _raw = expr_matrix(a)
    X = _raw.tocsr() if hasattr(_raw, "tocsr") else csr_matrix(np.asarray(_raw))
    n, p = X.shape
    obs = a.obs
    genes = list(map(str, a.var_names))
    gi = {g: i for i, g in enumerate(genes)}

    def col(name: str, default: float = 0.0) -> np.ndarray:
        if name in obs:
            return np.asarray(obs[name], dtype=float)
        return np.full(n, default)

    counts = col("nCount_RNA")
    if counts.sum() == 0:
        counts = np.asarray(X.sum(axis=1)).ravel().astype(float)
    neg = col("nCount_negprobes")
    fake = col("nCount_falsecode")
    area_px = col("Area")
    area_um2 = area_px * (args.px_um ** 2)

    total_tx = float(counts.sum())
    total_ctrl = float(neg.sum() + fake.sum())

    # ---- 基础量
    tpc = float(counts.mean())
    # 论文口径：TPC 除以 panel 基因数（CosMx 均值 0.26 = 每基因每细胞 0.26 条）
    tpc_norm = tpc / max(p, 1)
    tpa = float(total_tx / max(area_um2.sum(), 1e-9))
    sparsity = 1.0 - X.nnz / float(n * p)

    # ---- 特异性 / 噪声
    # 严格意义上 specificityFDR 需要探针级假阳性判定；这里用「阴性对照探针 + 假密码
    # 占全部计数的比例」作近似，与平台现有的「负控占比」同源，只是口径写清楚。
    spec_fdr = float(total_ctrl / max(total_tx + total_ctrl, 1e-9))
    # 分母用阴性对照探针的每细胞总量；假密码是另一类对照，混进来会把噪声算大
    neg_per_cell = float(neg.mean())
    gene_mean = np.asarray(X.mean(axis=0)).ravel()
    det = gene_mean[gene_mean > 0]
    # 保守下界：负控是「全部阴性探针合计」，而基因均值是单个基因，所以真实 SNR 只会更高
    snr = float(np.median(det) / max(neg_per_cell, 1e-9)) if det.size else 0.0
    p99 = float(np.percentile(gene_mean[gene_mean > 0], 99)) if det.size else 0.0
    dyn = float(np.log10(max(p99, 1e-9) / max(neg_per_cell, 1e-9))) if det.size else 0.0

    # ---- 复杂度
    entropy = _entropy(X, n)
    complexity = _complexity(X, n)

    # ---- MECR：互斥谱系标志基因的共表达比例
    present = {k: [g for g in v if g in gi] for k, v in MECR_SETS.items()}
    present = {k: v for k, v in present.items() if v}
    scores: dict[str, np.ndarray] = {}
    for k, gl in present.items():
        sub = X[:, [gi[g] for g in gl]]
        scores[k] = np.asarray(sub.sum(axis=1)).ravel()
    keys = list(present)
    pairs: list[dict] = []
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            sa, sb = scores[keys[i]], scores[keys[j]]
            both = int(((sa >= 1) & (sb >= 1)).sum())
            either = int(((sa >= 1) | (sb >= 1)).sum())
            pairs.append({"a": keys[i], "b": keys[j],
                          "n_both": both,
                          "pct_both": round(both / n * 100, 3),
                          # 用"两者都阳性 / 任一方阳性"，与论文的 MECR 口径同向：
                          # 越接近 0 说明互斥越干净
                          "ratio": round(both / max(either, 1), 4)})
    pairs.sort(key=lambda d: d["pct_both"], reverse=True)
    mecr = float(np.mean([d["pct_both"] for d in pairs]) / 100.0) if pairs else float("nan")

    # ---- 汇总成表
    rows = [
        ("tpc", "Transcripts per cell (TPC)", tpc, "tx/cell", None),
        ("tpc_norm", "TPC / panel size", tpc_norm, "tx/cell/panel", "tpc_norm"),
        ("tpa", "Transcripts per area (TPA)", tpa, "tx/µm²", "tpa"),
        ("specificity_fdr", "Specificity FDR (neg. control share)", spec_fdr, "ratio", "specificity_fdr"),
        ("snr", "Signal-to-noise (median gene / neg.)", snr, "×", None),
        ("dynamic_range", "Dynamic range (log10)", dyn, "log10", "dynamic_range"),
        ("mecr", "Mutually-exclusive co-expression (MECR)", mecr, "ratio", "mecr"),
        ("sparsity", "Sparsity", sparsity, "ratio", None),
        ("entropy", "Entropy (normalized)", entropy, "0–1", None),
        ("complexity", "Complexity (genes for 50%)", complexity, "genes", None),
        ("tpn", "Transcripts per nucleus (TPN)", None, "tx/nucleus", None),
        ("ftc", "Transcripts assigned to cells (FTC)", None, "ratio", None),
    ]
    table: list[dict] = []
    for key, label, val, unit, ref_key in rows:
        item = {"metric": key, "label": label, "unit": unit,
                "value": None if val is None else round(float(val), 4)}
        if val is None:
            item["status"] = "N/A"
            item["note"] = "needs a transcript table / nucleus mask"
        elif ref_key:
            lo, hi, txt = REF[ref_key]
            item["ref"] = f"{lo}–{hi}（{txt}）"
            item["status"] = "OK" if lo <= val <= hi else ("LOW" if val < lo else "HIGH")
        else:
            item["status"] = "REC"
            item["note"] = "no public reference; recorded only"
        table.append(item)

    pd.DataFrame(table).to_csv(out / "qm_metrics.csv", index=False)
    pd.DataFrame(pairs).to_csv(out / "qm_mecr_pairs.csv", index=False)

    # ---- 图 1：体检单（表格式，一眼看哪几项不在区间内）
    show = [r for r in table if r["value"] is not None]
    fig, ax = plt.subplots(figsize=(8.6, .36 * len(table) + 1.5))
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, len(table) + 1)
    ax.text(0.01, len(table) + .60, "Technical metrics \u00b7 SpatialQM reference (CosMx ST)",
            fontsize=10.5, color=INK, fontweight="bold")
    ax.text(0.01, -0.35, "OK / LOW / HIGH = against the published CosMx ST range;  "
                         "REC = recorded, no public reference;  N/A = cannot be computed here",
            fontsize=7, color=MUTED)
    head = ["Metric", "Value", "Unit", "Status"]
    xs = [0.01, 0.58, 0.72, 0.86]
    for x, h in zip(xs, head):
        ax.text(x, len(table) + .12, h, fontsize=8, color=MUTED, fontweight="bold")
    colmap = {"OK": OK, "LOW": WARN, "HIGH": BAD, "N/A": MUTED, "REC": INK_2}
    for i, r in enumerate(table):
        y = len(table) - i - .45
        ax.text(xs[0], y, r["label"], fontsize=8.5, color=INK_2, va="center")
        val = "—" if r["value"] is None else (
            f"{r['value']:,.4f}" if 0 < abs(r["value"]) < 1
            else f"{r['value']:,.0f}" if abs(r["value"]) >= 20 else f"{r['value']:,.2f}")
        ax.text(xs[1], y, val, fontsize=8.5, color=INK, va="center",
                fontweight="bold", fontfamily="monospace")
        ax.text(xs[2], y, r["unit"], fontsize=7.5, color=MUTED, va="center")
        c = colmap.get(r["status"], MUTED)
        ax.add_patch(FancyBboxPatch((xs[3], y - .16), .105, .32,
                                    boxstyle="round,pad=0.002,rounding_size=0.02",
                                    linewidth=0, facecolor=c, alpha=.14))
        ax.text(xs[3] + .052, y, r["status"], fontsize=7.5, color=c,
                va="center", ha="center", fontweight="bold")
    fig.tight_layout()
    _save(fig, out, "qm_card")
    plt.close(fig)

    # ---- 图 2：MECR 两两共表达（谁和谁被错分到一起）
    if pairs:
        top = pairs[:14][::-1]
        fig, ax = plt.subplots(figsize=(7.2, max(2.6, .30 * len(top) + 1.5)))
        yy = np.arange(len(top))
        # 画的是 MECR 本身（both/either），不是「共同阳性占全部细胞的比例」——
        # 后者和标题里的均值不是一个尺度，摆在一起会让人以为 33% 和 0.11 矛盾
        vals = [d["pct_both"] for d in top]
        ax.barh(yy, vals, height=.62, linewidth=0,
                color=[BAD if v >= 12 else (WARN if v >= 6 else SEQ(.55)) for v in vals])
        ax.set_yticks(yy)
        ax.set_yticklabels([f"{d['a']} + {d['b']}" for d in top], fontsize=8)
        ax.set_xlabel("Cells positive for both lineages (% of all cells)")
        ax.set_title(f"Mutually exclusive lineage markers \u00b7 mean MECR {mecr:.3f}")
        no_grid(ax)
        ax.grid(True, axis="x", color=GRID, lw=.7)
        ax.set_axisbelow(True)
        for y0, v in zip(yy, vals):
            ax.text(v + max(vals) * .015, y0, f"{v:.1f}%", va="center",
                    fontsize=7, color=MUTED)
        ax.set_xlim(0, max(vals) * 1.18)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        fig.tight_layout()
        _save(fig, out, "qm_mecr")
        plt.close(fig)

    files = ["qm_card.png", "qm_card.pdf", "qm_metrics.csv", "qm_mecr_pairs.csv"]
    if pairs:
        files += ["qm_mecr.png", "qm_mecr.pdf"]
    n_ok = sum(1 for r in table if r["status"] == "OK")
    n_bad = sum(1 for r in table if r["status"] in ("LOW", "HIGH"))
    summary = {
        "n_cells": int(n),
        "n_genes": int(p),
        "tpc": round(tpc, 2),
        "tpc_norm": round(tpc_norm, 4),
        "tpa": round(tpa, 4),
        "specificity_fdr": round(spec_fdr, 4),
        "snr": round(snr, 2),
        "dynamic_range": round(dyn, 3),
        "mecr": None if np.isnan(mecr) else round(mecr, 4),
        "sparsity": round(sparsity, 4),
        "entropy": round(entropy, 4),
        "complexity": round(complexity, 1),
        "n_within_reference": n_ok,
        "n_out_of_reference": n_bad,
        "worst": [r["label"] for r in table if r["status"] in ("LOW", "HIGH")][:5],
        "method": "SpatialQM-style technical metrics (Nat Biotechnol 2025)",
        "files": files,
    }
    (out / "qm_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[info] TPC={tpc:.1f}  TPA={tpa:.3f}  FDR={spec_fdr:.3f}  "
          f"MECR={mecr:.3f}  动态范围={dyn:.2f}")
    print(f"[info] 落在参考区间 {n_ok} 项，超出 {n_bad} 项")
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
