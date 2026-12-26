#!/usr/bin/env python3
"""谱系 × 抗体交叉表：每个谱系里哪些抗体明显更常见。

和共现的分工

共现（protein_cooccur.py）看「两个抗体是否同时为阳」，不关心这些细胞是谁；
这里看「某个谱系里哪些抗体阳性率显著高于全片」。两者合起来才能回答
「M2 是不是主要在 Stromal 里」这类问题。

口径

* 谱系来自已有聚类结果（``--cluster-dir``），不重算聚类。
* 阳性沿用绝对阈值：原始强度 > 同型对照 p99（与共现、状态分一致）。
* 富集 = log2(谱系内阳性率 / 全片阳性率)，并给 Fisher 精确检验 + BH 校正；
  只统计全片阳性细胞 ≥ ``--min-pos`` 的抗体，常见抗体（Vimentin 之类）
  阳性率都接近 1，富集恒等于 0，留在表里只会稀释显著性。

用法::

    python protein_lineage_ab.py --dir <样本目录> --cluster-dir <聚类任务目录>/cluster \
        --out <输出目录>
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


def _bh(p: np.ndarray) -> np.ndarray:
    n = len(p)
    if not n:
        return p
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, i in enumerate(order[::-1]):
        prev = min(prev, p[i] * n / (n - rank))
        q[i] = prev
    return np.clip(q, 0, 1)


def analyse(bundle: protein.ProteinBundle, cluster_dir: Path,
            min_cells: int = 30, min_pos: int = 10
            ) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    cells_p = cluster_dir / "protein_cells.csv"
    if not cells_p.is_file():
        raise ValueError(f"聚类产物里没有 protein_cells.csv：{cluster_dir}")
    cl = pd.read_csv(cells_p, usecols=lambda c: c in ("cell_key", "label"))
    cl["cell_key"] = cl["cell_key"].astype(str)
    cl = cl.set_index("cell_key")

    key = bundle.matrix.index.astype(str)
    shared = cl.index.intersection(key)
    if len(shared) < 200:
        raise ValueError(f"导出与聚类结果的交集只有 {len(shared)} 个细胞，无法统计。")

    if not bundle.isotypes:
        raise ValueError("没有同型对照列，无法定阳性阈值。")
    iso = bundle.matrix.loc[shared, bundle.isotypes].to_numpy(float)
    thr = float(np.nanpercentile(iso, 99))

    # 导出里偶尔带一列没有名字的（解析成 "nan"）：它不是抗体，混进矩阵会留白
    ab = [a for a in bundle.analytes if str(a).strip() and str(a).lower() != "nan"]
    raw = bundle.matrix.loc[shared, ab].to_numpy(float)
    pos = raw > thr
    n_global = pos.sum(axis=0)
    keep = [i for i, n in enumerate(n_global) if n >= min_pos]
    if not keep:
        raise ValueError(f"全片阳性细胞 ≥{min_pos} 的抗体一个都没有；阈值可能偏高。")
    names = [str(ab[i]).strip() for i in keep]
    pos = pos[:, keep]
    p_global = pos.mean(axis=0)

    labels = cl.loc[shared, "label"].astype(str)
    keep_labels = [l for l in labels.value_counts().index
                   if l not in ("Unresolved", "nan", "") and labels.value_counts()[l] >= min_cells]
    if not keep_labels:
        raise ValueError(f"没有 ≥{min_cells} 个细胞的已命名谱系。")

    from scipy.stats import fisher_exact

    rows = []
    for lab in keep_labels:
        sel = (labels == lab).to_numpy()
        n_l = int(sel.sum())
        hit = pos[sel]
        p_l = hit.mean(axis=0)
        for j, name in enumerate(names):
            k_l = int(hit[:, j].sum())
            k_g = int(n_global[keep[j]])
            # 2×2：谱系内阳性/阴性 vs 全片其余阳性/阴性
            other_pos, other_n = k_g - k_l, (len(shared) - n_l) - (k_g - k_l)
            if other_n < 0 or other_pos < 0:
                continue
            odds, p = fisher_exact([[k_l, n_l - k_l], [other_pos, other_n]])
            eps = 1e-6
            l2 = float(np.log2((p_l[j] + eps) / (p_global[j] + eps)))
            rows.append({"lineage": lab, "antibody": name, "n_lineage": n_l,
                         "n_pos_lineage": k_l, "pct_lineage": round(float(p_l[j] * 100), 2),
                         "pct_global": round(float(p_global[j] * 100), 2),
                         "log2_enrichment": round(l2, 3), "p": p})
    table = pd.DataFrame(rows)
    if table.empty:
        raise ValueError("没有任何可统计的谱系-抗体组合。")
    table["q"] = _bh(table["p"].to_numpy(float))
    # 大样本下 Fisher 对「差一点点」也会显著；加一个效应量门槛，
    # 不然热图上满屏小点，反而看不出哪几条是真的有差别
    table["significant"] = (table["q"] < 0.05) & (table["log2_enrichment"].abs() >= 0.5)
    table = table.sort_values("log2_enrichment", key=lambda s: -s.abs())

    # 矩阵：行=谱系，列=抗体；只保留显著富集或最强的若干抗体，避免一屏几百列
    top_ab = (table[table["significant"]]
              .reindex(table["log2_enrichment"].abs().sort_values(ascending=False).index)
              .drop_duplicates("antibody")["antibody"].tolist()[:18])
    if not top_ab:
        top_ab = table.drop_duplicates("antibody")["antibody"].tolist()[:14]
    mat = (table[table["antibody"].isin(top_ab)]
           .pivot(index="lineage", columns="antibody", values="log2_enrichment")
           .reindex(index=keep_labels, columns=top_ab))
    # 名字对不上时 reindex 会补出一列全 NaN（CSV 里就是一个空列名），
    # 直接丢掉，别让它占一格热图
    mat = mat.loc[:, mat.notna().any(axis=0)]
    top_ab = list(mat.columns)
    qmat = (table[table["antibody"].isin(top_ab)]
            .pivot(index="lineage", columns="antibody", values="q")
            .reindex(index=keep_labels, columns=top_ab))

    sig = table[table["significant"]]
    top = table.iloc[0]
    summary = {
        "synthetic": False,
        "status": "OK",
        "n_cells": int(len(shared)),
        "n_lineages": len(keep_labels),
        "n_antibodies": len(names),
        "positivity_threshold": round(thr, 3),
        "n_tests": int(len(table)),
        "n_significant": int(len(sig)),
        "top_enrichment": (f"{top['antibody']} 在 {top['lineage']} "
                           f"{'富集' if top['log2_enrichment'] > 0 else '缺失'} "
                           f"{top['log2_enrichment']:+.2f}（log2，"
                           f"{top['pct_lineage']}% vs 全片 {top['pct_global']}%）"),
        "top_enrichment_en": (f"{top['antibody']} "
                              f"{'enriched in' if top['log2_enrichment'] > 0 else 'depleted in'} "
                              f"{top['lineage']} "
                              f"{top['log2_enrichment']:+.2f} (log2, "
                              f"{top['pct_lineage']}% vs {top['pct_global']}% global)"),
        "method": "raw > isotype p99 per antibody; Fisher exact per lineage×antibody + BH",
        "caveat": "「谱系内阳性率高」可能只是该谱系整体更亮（组织自身荧光、"
                  "抗体非特异结合）；判读要结合 pct_global 与绝对值。",
        "caveat_en": "A high positivity rate inside a lineage can simply reflect "
                     "brighter cells overall (autofluorescence, non-specific binding); "
                     "read pct_global and the absolute counts together.",
    }
    return summary, table, mat


def _plot(mat: pd.DataFrame, qmat: pd.DataFrame, summary: dict, out: Path) -> list[Path]:
    if mat.empty:
        return []
    PS.apply()
    n_r, n_c = mat.shape
    fig, ax = plt.subplots(figsize=(max(5.2, 0.40 * n_c + 2.2),
                                    max(2.8, 0.46 * n_r + 1.6)), dpi=170)
    ax.grid(False)
    arr = mat.to_numpy(float)
    lim = float(np.nanpercentile(np.abs(arr), 97)) or 1.0
    im = ax.imshow(arr, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    ax.set_xticks(range(n_c)); ax.set_xticklabels(mat.columns, rotation=90, fontsize=6.4)
    ax.set_yticks(range(n_r)); ax.set_yticklabels(mat.index, fontsize=7)
    # 显著项打点：只画颜色不够，读者分不清「偏红」和「显著偏红」
    for i in range(n_r):
        for j in range(n_c):
            q = qmat.iloc[i, j]
            if pd.notna(q) and q < 0.05 and abs(arr[i, j]) >= 0.5:
                ax.text(j, i, "·", ha="center", va="center", fontsize=11, color="#17302C")
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    ax.set_title(f"Antibody enrichment per lineage · log2(rate ratio) · "
                 f"· = q<0.05 and |log2|≥0.5 · {summary['n_significant']}/{summary['n_tests']}",
                 fontsize=8.6, loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
    cb.ax.tick_params(labelsize=6, length=2); cb.outline.set_visible(False)
    cb.set_label("log2 enrichment", fontsize=6.5)
    fig.tight_layout()
    png, pdf = out / "lineage_ab.png", out / "lineage_ab.pdf"
    fig.savefig(png, bbox_inches="tight"); fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--cluster-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-cells", type=int, default=30, help="谱系至少这么多细胞")
    ap.add_argument("--min-pos", type=int, default=10, help="抗体全片至少这么多阳性细胞")
    ap.add_argument("--max-cells", type=int, default=0)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        bundle = protein.load_bundle(args.dir, max_cells=args.max_cells)
        summary, table, mat = analyse(bundle, Path(args.cluster_dir),
                                      args.min_cells, args.min_pos)
    except (FileNotFoundError, ValueError) as exc:
        (out / "lineage_ab_summary.json").write_text(
            json.dumps({"error": str(exc), "status": "UNAVAILABLE"},
                       ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"[error] {exc}", flush=True)
        return 2

    PS.apply()
    table.to_csv(out / "lineage_ab_table.csv", index=False)
    mat.round(3).to_csv(out / "lineage_ab_matrix.csv")
    qmat_p = (table[table["antibody"].isin(mat.columns)]
              .pivot(index="lineage", columns="antibody", values="q")
              .reindex(index=mat.index, columns=mat.columns))
    figs = _plot(mat, qmat_p, summary, out)
    summary["files"] = ["lineage_ab_table.csv", "lineage_ab_matrix.csv"] + [p.name for p in figs]
    (out / "lineage_ab_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] lineages={summary['n_lineages']} ab={summary['n_antibodies']} "
          f"sig={summary['n_significant']}/{summary['n_tests']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
