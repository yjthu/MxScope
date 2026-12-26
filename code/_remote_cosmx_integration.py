#!/usr/bin/env python3
"""Multi-sample integration: merge AnnData objects, add sample/chip keys,
and run optional batch correction by chip_id (not sample_id).

Contract: --dataset-ids s1,s2 --runs-root ... --out ...
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
from scipy import sparse

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset-ids", default="")
    ap.add_argument("--runs-root", default="runs")
    ap.add_argument("--out", required=True)
    ap.add_argument("--method", default="harmony")
    ap.add_argument("--batch-key", default="chip_id")
    ap.add_argument("--sample-key", default="sample_id")
    ap.add_argument("--reference-sample", default="")
    ap.add_argument("--harmony-theta", type=float, default=2.0)
    args = ap.parse_args()
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    ids = [x.strip() for x in args.dataset_ids.split(",") if x.strip()]
    if len(ids) < 2:
        raise SystemExit("integration requires >=2 dataset_ids")

    frames = []
    for sid in ids:
        p = Path(args.runs_root) / sid / "p1" / "adata_p1.h5ad"
        if not p.exists():
            raise SystemExit(f"missing {p}; run reader/qc/cluster first")
        a = ad.read_h5ad(p)
        a.obs[args.sample_key] = sid
        a.obs[args.batch_key] = sid  # refined by sources.yaml below
        frames.append(a)

    genes = list(frames[0].var_names)
    for a in frames[1:]:
        if list(a.var_names) != genes:
            common = [g for g in genes if g in set(a.var_names)]
            frames = [f[:, common].copy() for f in frames]
            genes = common
            break

    # Apply chip_id from the sample registry when available.
    import yaml
    reg_path = Path("config/sources.yaml")
    chips = {}
    if reg_path.exists():
        reg = (yaml.safe_load(reg_path.read_text(encoding="utf-8")) or {}).get("samples", {})
        chips = {k: str(v.get("chip_id", k)) for k, v in reg.items()}
    for a in frames:
        sid = str(a.obs[args.sample_key].iloc[0])
        a.obs[args.batch_key] = chips.get(sid, sid)

    X = sparse.vstack([a.X for a in frames], format="csr")
    obs = pd.concat([a.obs for a in frames], ignore_index=True)
    merged = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    merged.uns["integration"] = {"method": args.method,
                                 "batch_key": args.batch_key,
                                 "sample_key": args.sample_key,
                                 "n_samples": len(frames),
                                 "n_cells": int(merged.n_obs),
                                 "n_genes": int(merged.n_var)}

    # Harmony on PCA if available; otherwise record that only batch keys were added.
    corrected = False
    if args.method == "harmony":
        try:
            import scanpy as sc
            from harmony import harmonize
            sc.pp.normalize_total(merged, target_sum=1e4)
            sc.pp.log1p(merged)
            sc.pp.highly_variable_genes(merged, n_top_genes=2000)
            sc.tl.pca(merged, n_comps=30, use_highly_variable=True)
            merged.obsm["X_pca_harmony"] = harmonize(
                merged.obsm["X_pca"], merged.obs, batch_key=args.batch_key,
                theta=args.harmony_theta)
            corrected = True
        except Exception as exc:
            print(f"[warn] harmony failed: {type(exc).__name__}: {exc}")

    merged.write_h5ad(out / "adata_integrated.h5ad", compression="gzip")
    counts = merged.obs.groupby([args.batch_key, args.sample_key]).size()
    counts.to_csv(out / "sample_counts.csv")
    summary = {**merged.uns["integration"], "corrected": corrected,
               "chip_groups": {k: sorted(set(v)) for k, v in
                               merged.obs.groupby(args.batch_key)[args.sample_key].apply(set).items()}}
    (out / "integration_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print("[done] integrated", merged.shape, "corrected", corrected)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
