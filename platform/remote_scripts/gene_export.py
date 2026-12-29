#!/usr/bin/env python3
"""按基因导出表达量与坐标，供平台前端画 UMAP / 空间分布。

平台本身不重算表达，只把「某个基因在哪些细胞高表达」渲染出来。为避免把
整张矩阵搬到浏览器，这里只导出指定基因、抽样后的坐标与数值，并把每个基因
在各谱系的平均表达与阳性率一并给出，便于画热图与解读。

用法：
    python gene_export.py --h5ad p1/adata_p1.h5ad --out runs/x/modules/gene \
        --genes ACE,ACKR1 --adj adjudicate/adjudication.csv --max-cells 8000
"""
from __future__ import annotations

import argparse
import json
import os
import sys

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")  # NFS 上没有文件锁

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from modutil import expr_matrix  # noqa: E402


def _dense(x) -> np.ndarray:
    return np.asarray(x.toarray() if hasattr(x, "toarray") else x).ravel()


def _en(label: str) -> str:
    """图内文字统一英文：未定类在两套坐标里都出现过。"""
    return {"未定类": "Unassigned", "Unassigned": "Unassigned"}.get(
        str(label), str(label))


def _draw(out_dir: str, payload: dict,
          gene_vals: list[tuple[str, np.ndarray, float]]) -> list[str]:
    """离线图：每基因 UMAP+空间一行，外加「基因 × 谱系」平均表达热图。

    前端只有 Plotly 交互图时，导出报告或没网的环境就看不到任何图，
    所以这里额外落 PNG——内容与在线图一致，只是不可交互。
    """
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from plotstyle import save as _save, setup as _setup
        _setup()
    except Exception as exc:  # noqa: BLE001 - 没装 matplotlib 不该让模块失败
        print(f"[warn] 跳过离线图（matplotlib 不可用：{exc}）", file=sys.stderr, flush=True)
        return []

    plt.rcParams["font.family"] = "DejaVu Sans"
    plt.rcParams["axes.unicode_minus"] = False
    files: list[str] = []

    umap = payload["cells"]["umap"]
    spatial = payload["cells"]["spatial"]
    modes = [(k, v) for k, v in (("UMAP", umap), ("Spatial", spatial)) if v]
    if modes and gene_vals:
        ncol = len(modes)
        nrow = len(gene_vals)
        fig, axes = plt.subplots(nrow, ncol, figsize=(3.6 * ncol, 2.9 * nrow),
                                 squeeze=False, dpi=130)
        for r, (gene, vals, vmax) in enumerate(gene_vals):
            order = np.argsort(vals)  # 高表达画在上层，避免被覆盖
            for c, (name, xy) in enumerate(modes):
                ax = axes[r][c]
                xs = np.asarray([p[0] for p in xy])[order]
                ys = np.asarray([p[1] for p in xy])[order]
                sc = ax.scatter(xs, ys, c=np.asarray(vals)[order], s=1.6,
                                cmap="viridis", vmin=0, vmax=vmax, linewidths=0,
                                rasterized=True)
                pct = next((g["pct"] for g in payload["genes"] if g["gene"] == gene), 0)
                ax.set_title(f"{gene} · {name} · {pct:g}% positive", fontsize=9)
                ax.set_xticks([])
                ax.set_yticks([])
                for s in ax.spines.values():
                    s.set_color("#d8d8d8")
                if name == "Spatial":
                    ax.invert_yaxis()
                if c == ncol - 1:
                    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.02)
                    cb.ax.tick_params(labelsize=6)
                    cb.set_label("expression", fontsize=7)
        fig.tight_layout()
        _save(fig, out_dir, "gene_umap")
        plt.close(fig)
        files.append("gene_umap.png")

    # 热图：行=基因、列=谱系；格内标 mean / pct
    rows = payload.get("lineage_stats") or []
    if rows:
        genes = [g for g, _v, _m in gene_vals]
        # 没有细胞的谱系（例如未定类）在矩阵里会变成一整列 0，读者会误读成"不表达"，
        # 直接不画；同时保持 payload 里的谱系顺序
        have = {r["lineage"] for r in rows if int(r.get("n_cells") or 0) > 0}
        lineages = [l for l in payload["lineages"] if l in have] or list(payload["lineages"])
        mat = np.zeros((len(genes), len(lineages)))
        pct = np.zeros_like(mat)
        for r in rows:
            if r["gene"] in genes and r["lineage"] in lineages:
                i = genes.index(r["gene"])
                j = lineages.index(r["lineage"])
                mat[i, j] = r["mean_expr"]
                pct[i, j] = r["pct_expressed"]
        w = max(5.2, 1.0 * len(lineages) + 2.4)
        h = max(2.2, 0.62 * len(genes) + 1.6)
        fig, ax = plt.subplots(figsize=(w, h), dpi=130)
        im = ax.imshow(mat, cmap="magma", aspect="auto")
        ax.set_xticks(range(len(lineages)))
        ax.set_xticklabels([_en(x) for x in lineages], rotation=35,
                           ha="right", fontsize=8)
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels(genes, fontsize=8)
        ax.set_title("Mean expression by lineage (text = % detected)", fontsize=9)
        for i in range(len(genes)):
            for j in range(len(lineages)):
                ax.text(j, i, f"{mat[i, j]:.2f}\n{pct[i, j]:.0f}%", ha="center",
                        va="center", fontsize=6.5,
                        color="#fff" if mat[i, j] < mat.max() * 0.6 else "#222")
        cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
        cb.set_label("mean expression", fontsize=7)
        cb.ax.tick_params(labelsize=6)
        fig.tight_layout()
        _save(fig, out_dir, "gene_by_lineage")
        plt.close(fig)
        files.append("gene_by_lineage.png")
    return files


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True, help="主样本 h5ad")
    ap.add_argument("--out", required=True, help="输出目录")
    ap.add_argument("--genes", default="", help="逗号分隔的基因名；留空则取方差最大的 6 个")
    ap.add_argument("--adj", default="", help="adjudication.csv，用于按 leiden 映射谱系")
    ap.add_argument("--max-cells", type=int, default=8000, help="散点最多渲染的细胞数")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    import anndata as ad

    out = os.path.abspath(args.out)
    os.makedirs(out, exist_ok=True)
    a = ad.read_h5ad(args.h5ad)
    n = a.n_obs

    # ---- 基因解析：大小写不敏感，缺失的单独回报 ----
    lookup = {str(g).upper(): str(g) for g in a.var_names}
    asked = [g.strip() for g in args.genes.split(",") if g.strip()]
    resolved: list[str] = []
    missing: list[str] = []
    for g in asked:
        real = lookup.get(g.upper())
        if real and real not in resolved:
            resolved.append(real)
        elif not real:
            missing.append(g)

    auto = False
    if not resolved:
        # 未指定基因时给一个「表达最可变」的候选集，避免前端空白
        X = expr_matrix(a)
        mean = np.asarray(X.mean(axis=0)).ravel()
        mean_sq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
        var = mean_sq - mean ** 2
        top = np.argsort(var)[-6:][::-1]
        resolved = [str(a.var_names[i]) for i in top]
        auto = True

    # ---- 抽样（坐标与表达用同一套下标）----
    idx = np.arange(n)
    if n > args.max_cells > 0:
        rng = np.random.default_rng(args.seed)
        idx = np.sort(rng.choice(n, args.max_cells, replace=False))

    def _coords(key: str):
        if key not in a.obsm:
            return None
        m = np.asarray(a.obsm[key])[idx]
        return [[round(float(x), 2), round(float(y), 2)] for x, y in m[:, :2]]

    # ---- 细胞标签：优先裁决表（leiden → final），否则用 obs.celltype ----
    labels = np.array([""] * n, dtype=object)
    if "celltype" in a.obs:
        # 优先 celltype_cluster（簇级多数表决）：h5ad 里那个 celltype 是逐细胞
        # argmax，低深度下同簇内只有 20–50% 一致，拿它算谱系均值等于在算噪声
        _col = "celltype_cluster" if "celltype_cluster" in a.obs else "celltype"
        labels = a.obs[_col].astype(str).values
    if args.adj and os.path.exists(args.adj) and "leiden" in a.obs:
        try:
            adj = pd.read_csv(args.adj)
            if {"leiden", "final"}.issubset(adj.columns):
                m = {str(k): str(v) for k, v in zip(adj["leiden"], adj["final"])}
                labels = np.array([m.get(str(x), "未定类") for x in a.obs["leiden"].values])
        except Exception as exc:  # noqa: BLE001 - 标签缺失不影响表达导出
            print(f"[warn] 读取裁决表失败：{exc}", file=sys.stderr, flush=True)

    plt_labels = [str(x) if str(x) not in ("nan", "Unassigned", "Unresolved") else "未定类"
                  for x in labels[idx]]
    fov = [str(x) for x in a.obs["fov"].values[idx]] if "fov" in a.obs else []

    payload: dict = {
        "n_cells_total": int(n),
        "n_cells_plotted": int(len(idx)),
        "subsampled": bool(len(idx) < n),
        "auto_genes": auto,
        "missing_genes": missing,
        "genes": [],
        "cells": {
            "umap": _coords("X_umap"),
            "spatial": _coords("spatial"),
            "label": plt_labels,
            "fov": fov,
        },
        "lineages": sorted({x for x in plt_labels if x}),
    }

    # ---- 每个基因：全细胞统计 + 各谱系均值/阳性率 + 抽样后的表达值 ----
    cluster_rows = []
    gene_vals: list[tuple[str, np.ndarray, float]] = []
    for g in resolved:
        v_all = np.asarray(_dense(expr_matrix(a[:, g]))).astype(float)
        v_sub = v_all[idx]
        top = float(np.percentile(v_all, 99)) or 1.0
        gene_vals.append((g, v_sub, top))
        payload["genes"].append({
            "gene": g,
            "values": [round(float(x), 3) for x in v_sub],
            "vmax": round(top, 3),
            "mean": round(float(v_all.mean()), 3),
            "pct": round(float((v_all > 0).mean() * 100), 2),
            "detected": int((v_all > 0).sum()),
        })
        for lab in payload["lineages"]:
            mask = labels == lab
            if not mask.any():
                continue
            vv = v_all[mask]
            cluster_rows.append({
                "gene": g, "lineage": lab, "n_cells": int(mask.sum()),
                "mean_expr": round(float(vv.mean()), 3),
                "pct_expressed": round(float((vv > 0).mean() * 100), 2),
            })

    # 前端热图直接读这份统计，不必再解析 CSV（CSV 仍保留给离线用）
    payload["lineage_stats"] = cluster_rows
    with open(os.path.join(out, "gene_expression.json"), "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False)
    if cluster_rows:
        pd.DataFrame(cluster_rows).to_csv(
            os.path.join(out, "gene_by_lineage.csv"), index=False)
    try:
        _draw(out, payload, gene_vals)
    except Exception as exc:  # noqa: BLE001 - 出图失败不该让表达数据白算
        print(f"[warn] 离线图生成失败：{exc}", file=sys.stderr, flush=True)
    summary = {
        "genes": resolved,
        "missing_genes": missing,
        "auto_genes": auto,
        "n_cells_total": int(n),
        "n_cells_plotted": int(len(idx)),
        "subsampled": bool(len(idx) < n),
        "lineages": [l for l in payload["lineages"]
                     if any(r["lineage"] == l and int(r.get("n_cells") or 0) > 0
                            for r in cluster_rows)] or payload["lineages"],
        "files": sorted(p.name for p in __import__("pathlib").Path(out).glob("*")),
    }
    with open(os.path.join(out, "gene_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=1)
    print(f"[ok] 基因 {','.join(resolved)} · 细胞 {len(idx)}/{n} · 输出 {out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
