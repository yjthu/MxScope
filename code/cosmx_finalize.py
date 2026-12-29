#!/usr/bin/env python3
"""把裁决结果写回 AnnData，并输出最终 UMAP。"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import scanpy as sc

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
_setup()



def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--adj", required=True)
    ap.add_argument("--out", default="runs/final")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(args.h5ad)
    adj = pd.read_csv(args.adj).astype({"leiden": str}).set_index("leiden")
    key = adata.obs["leiden"].astype(str)
    adata.obs["celltype_final"] = key.map(adj["final"]).astype("category")
    adata.obs["confidence_tier"] = key.map(adj["tier"]).astype("category")

    print("[info] 最终构成:")
    vc = adata.obs["celltype_final"].value_counts()
    for k, v in vc.items():
        print(f"       {k:<24s} {v:>8,}  ({v / len(adata) * 100:5.1f}%)")
    print("[info] 置信分层:")
    for k, v in adata.obs["confidence_tier"].value_counts().items():
        print(f"       {k:<12s} {v:>8,}  ({v / len(adata) * 100:5.1f}%)")

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), dpi=150)
    sc.pl.umap(adata, color="celltype_final", ax=axes[0], show=False,
               legend_loc="right margin", frameon=False, title="Final lineage (adjudicated)")
    sc.pl.umap(adata, color="confidence_tier", ax=axes[1], show=False,
               legend_loc="right margin", frameon=False, title="Confidence tier")
    fig.tight_layout()
    _save(fig, out, "umap_final")
    plt.close(fig)

    adata.write_h5ad(out / "adata_final.h5ad", compression="gzip")
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
