#!/usr/bin/env python3
"""FOV 级质控（先于细胞级过滤）。

输出每个 FOV 的细胞数、计数深度、面积、染色强度、低深度细胞占比，
并检查样本标注覆盖率；对有索引/无索引的 FOV 分组比较。

用法: python cosmx_fov_qc.py --dir <cosmx_dir> --out <dir>
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
from plotstyle import BAD, INK_2, PALETTE  # noqa: E402
_setup()


from cosmx_reader import (find_one, find_expr_file, find_fov_index, check_sample_coverage, is_control,
                          merge_fov_samples, read_fov_sample_index, strip_control_genes)


def counts_from_expr(root: Path, meta: pd.DataFrame) -> pd.DataFrame:
    """metadata 无 nCount_RNA 时，从 exprMat 逐块求和（排除对照列）。"""
    expr_p = find_expr_file(root)
    if expr_p is None:
        raise SystemExit(f"{root} 里找不到 exprMat_file.csv")
    cols = pd.read_csv(expr_p, nrows=0).columns
    ids = [c for c in ("fov", "cell_ID") if c in cols]
    genes = [c for c in cols if c not in ids and not is_control(c)]
    # 拆分样本只保留本样本的 FOV：直接读原 exprMat 时按 metadata 的 FOV 过滤
    keep_fovs = {str(v).strip().removesuffix(".0") for v in meta["fov"].unique()}
    parts = []
    for ch in pd.read_csv(expr_p, chunksize=200_000, usecols=ids + genes, low_memory=False):
        fc = ch["fov"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True)
        m = fc.isin(keep_fovs)
        if not m.any():
            continue
        if not m.all():
            ch = ch.loc[m]
        parts.append(pd.DataFrame({"fov": ch["fov"], "cell_ID": ch["cell_ID"],
                                   "nCount_RNA": ch[genes].sum(axis=1).astype(np.int64)}))
    cnt = pd.concat(parts, ignore_index=True)
    print(f"[info] 从 exprMat 计算 counts: {len(cnt):,} 细胞, {len(genes)} 基因")
    key = meta["fov"].astype(str) + "_" + meta["cell_ID"].astype(str)
    ckey = cnt["fov"].astype(str) + "_" + cnt["cell_ID"].astype(str)
    return pd.Series(cnt["nCount_RNA"].to_numpy(), index=ckey.to_numpy()).reindex(key.to_numpy()).to_numpy()


def _load_h5ad_meta(h5: Path):
    """从 canonical h5ad 造出与 metadata 等价的最小表。

    能算的：每细胞 counts / 基因数 / 负对照数、FOV 分组。
    算不了的：Area、Mean.DAPI 这类成像指标，以及 FOV 索引表（覆盖度核对）。
    这些缺失会体现在 cov.available=False 与 csv 少几列，不会伪造数值。
    """
    try:
        import anndata as ad
    except ImportError:
        raise SystemExit("读 h5ad 需要 anndata")
    a = ad.read_h5ad(str(h5))
    if "fov" not in a.obs:
        raise SystemExit(f"{h5.name}: obs 缺 fov，无法做 FOV 级质控")
    # 外部 h5ad 若把 Negative*/NegPrb* 探针留在 var_names/X 里：先自动剥离，
    # 计数并入 obs.n_ctrl，缓存统计由 helper 同步修正，再算 FOV 质控。
    strip_control_genes(a)
    obs = a.obs
    if "total_counts" in obs:
        total = np.asarray(obs["total_counts"], dtype=float)
    else:
        total = np.asarray(a.X.sum(axis=1)).ravel().astype(float)
    if "n_genes_by_counts" in obs:
        n_gene = np.asarray(obs["n_genes_by_counts"], dtype=float)
    else:
        n_gene = np.asarray((a.X > 0).sum(axis=1)).ravel().astype(float)
    n_ctrl = (np.asarray(obs["n_ctrl"], dtype=float) if "n_ctrl" in obs
              else np.zeros(a.n_obs, dtype=float))
    fov = obs["fov"].astype(str).to_numpy()
    try:                                   # FOV 号尽量保持数值型，与 CSV 入口一致
        fov = fov.astype(int)
    except (TypeError, ValueError):
        pass
    meta = pd.DataFrame({"fov": fov, "nCount_RNA": total,
                         "nFeature_RNA": n_gene, "nCount_negprobes": n_ctrl})
    cov = {"available": False,
           "note": "h5ad 入口没有 FOV 索引表，无法核对样本标注覆盖率"}
    print(f"[info] 来自 h5ad {h5.name}: {a.n_obs:,} 细胞 / {meta['fov'].nunique()} 个 FOV")
    return meta, cov, set()


def _load_dir_meta(root: Path):
    """读 CosMx metadata，返回 (meta, coverage, indexed_fovs)。

    这段原样来自 main()，只是为了让两种输入并列。
    """
    meta_p = find_one(root, "metadata_file.csv")
    if not meta_p:
        raise SystemExit(f"{root} 里找不到 metadata_file.csv")
    meta = pd.read_csv(meta_p, low_memory=False)
    meta.columns = [c.strip().lstrip("\ufeff") for c in meta.columns]

    if "nCount_RNA" not in meta.columns:
        meta["nCount_RNA"] = counts_from_expr(root, meta)

    cov = check_sample_coverage(root, meta)
    idx_p = find_fov_index(root)
    indexed = set()
    if idx_p and cov.get("available"):
        idx = pd.read_csv(idx_p, encoding="utf-8-sig")
        idx.columns = [c.strip().lstrip("\ufeff") for c in idx.columns]
        c = "FOV" if "FOV" in idx.columns else "fov"
        indexed = set(pd.to_numeric(idx[c], errors="coerce").dropna().astype(int))
    return meta, cov, indexed


def main() -> int:
    ap = argparse.ArgumentParser()
    # 与聚类脚本一致：原始三件套（CosMx）或 canonical h5ad 二选一。
    # h5ad 入口能算深度/低深度/负对照；DAPI、Area 这类只在厂商 metadata 里的
    # 指标自然缺失，图上对应项不画，csv 里也不出现空列。
    ap.add_argument("--dir", default="")
    ap.add_argument("--h5ad", default="")
    ap.add_argument("--out", default="runs/fovqc")
    ap.add_argument("--low-threshold", type=int, default=110)
    args = ap.parse_args()

    if not args.dir and not args.h5ad:
        raise SystemExit("需要 --dir 或 --h5ad")
    root = Path(args.dir).resolve() if args.dir else None
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    if args.h5ad:
        meta, cov, indexed = _load_h5ad_meta(Path(args.h5ad))
        label = Path(args.h5ad).stem
        input_ref = str(Path(args.h5ad))
    else:
        meta, cov, indexed = _load_dir_meta(root)
        label = root.name
        input_ref = str(root)


    total = np.asarray(pd.to_numeric(meta["nCount_RNA"], errors="coerce"), float)
    meta["_low"] = total < args.low_threshold
    meta["_indexed"] = meta["fov"].isin(indexed)

    agg_spec = {"n_cells": ("fov", "size"), "n_low": ("_low", "sum"),
                "med_counts": ("nCount_RNA", "median")}
    for c in ["nFeature_RNA", "Area", "Mean.DAPI", "Mean.PanCK", "Mean.CD45",
              "nCount_negprobes", "nCount_falsecode"]:
        if c in meta.columns:
            agg_spec[c] = (c, "median")
    fov = meta.groupby("fov").agg(**agg_spec)
    fov["low_frac"] = fov["n_low"] / fov["n_cells"]
    fov["indexed"] = fov.index.isin(indexed)
    # 每个 FOV 来自哪个样本（FFPE ID / Sample position / Genotype）：一套导出
    # 里可能含多个样本，fov_qc.csv 必须带上来源，否则下游分组会混成一个样本。
    fov_idx = read_fov_sample_index(root) if root is not None else pd.DataFrame()
    if fov_idx.empty and args.h5ad:
        try:
            import anndata as _ad
            _a = _ad.read_h5ad(args.h5ad, backed="r")
            if "fov_sample_id" in _a.obs.columns:
                cols = [c for c in ("fov_sample_position", "fov_ffpe_id",
                                    "fov_genotype", "fov_sample_id") if c in _a.obs.columns]
                tmp = _a.obs[["fov", *cols]].copy()
                tmp["fov"] = tmp["fov"].astype(str)
                fov_idx = tmp.drop_duplicates("fov")
        except Exception:
            fov_idx = pd.DataFrame()
    if not fov_idx.empty:
        # merge_fov_samples 内部按字符串对齐 FOV，兼容 int/str 混用
        merged_fov = merge_fov_samples(fov.reset_index(), fov_idx)
        fov = merged_fov.set_index("fov")
    fov.to_csv(out / "fov_qc.csv")

    print(f"[info] {len(fov)} FOV, {len(meta):,} cells")
    if cov.get("available"):
        g = fov.groupby("indexed").agg(n_fov=("n_cells", "size"), n_cells=("n_cells", "sum"),
                                       low_frac=("low_frac", "mean"),
                                       med_counts=("med_counts", "median"))
        g.to_csv(out / "indexed_vs_not.csv")
        print("[info] 有标注 vs 无标注 FOV:")
        print(g.round(3).to_string())
        if cov["warning"]:
            print(f"WARNING: {cov['note']}")

    fov_samples = 0
    if "fov_sample_id" in fov.columns:
        fov_samples = int(fov["fov_sample_id"].replace("", pd.NA).dropna().nunique())
    summary = {"input": input_ref, "coverage": cov, "n_fov": len(fov),
               "n_samples": fov_samples,
               "low_threshold": args.low_threshold,
               "median_low_frac": float(fov["low_frac"].median()),
               "n_fov_low_gt_20pct": int((fov["low_frac"] > 0.2).sum())}
    with open(out / "fov_qc_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2, default=str)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axes[0]
    lf = fov["low_frac"] * 100
    ax.hist(lf, bins=30, color=PALETTE[0], linewidth=0)
    med = float(lf.median())
    ax.axvline(med, color=INK_2, ls=(0, (2, 3)), lw=1.0,
               label=f"median = {med:.1f}%")
    # 右侧浅红区只作为「需要人工看一眼」的区域标出来，用图例说明，
    # 不在图里写「N/80 个 FOV 超标」这类按本切片算出来的结论——换样本就不成立，
    # 而且红字会压在柱子上。具体个数在 summary 的 n_fov_low_gt_20pct 里。
    ax.axvspan(20, 105, color=BAD, alpha=.06, lw=0,
               label="> 20% low-depth")
    ax.set_xlim(0, 105)
    ax.set_xlabel("Low-depth cells per FOV (%)")
    ax.set_ylabel("FOVs")
    ax.set_title(f"{label} \u00b7 {len(fov)} FOVs")
    ax.legend(frameon=False, fontsize=7.5, labelcolor=INK_2, loc="upper left")

    ax = axes[1]
    hi = fov["low_frac"] > 0.2
    for flag, color, lab in ((~hi, PALETTE[0], "\u2264 20% low-depth"),
                             (hi, BAD, "> 20% low-depth")):
        if flag.any():
            ax.scatter(fov.loc[flag, "med_counts"], lf[flag], s=14, alpha=.7,
                       color=color, linewidths=0, label=f"{lab} (n={int(flag.sum())})")
    ax.set_xlabel("FOV median counts")
    ax.set_ylabel("Low-depth fraction (%)")
    ax.set_title("Depth vs low-depth fraction")
    ax.legend(frameon=False, fontsize=7.5, labelcolor=INK_2, loc="lower left")
    fig.tight_layout()
    _save(fig, out, "fov_qc")
    plt.close(fig)
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
