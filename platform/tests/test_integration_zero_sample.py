"""Integration must skip samples that lose all cells in QC (and keep the rest).

Regression: an empty batch in scanpy's batched HVG crashed the whole integrated
run with `ValueError: Cannot cut empty array`, leaving no joint object and a
misleading downstream 'p1/adata_p1.h5ad missing' error.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

CODE = Path(__file__).resolve().parents[2] / "code"
REMOTE = Path(__file__).resolve().parents[1] / "remote_scripts" / "fov_split_remote.py"


def _make_big_cosmx(root: Path) -> Path:
    """A 4-FOV / 4-sample CosMx export with >3000 genes (so HVG is applied)."""
    d = root / "big"
    d.mkdir(parents=True, exist_ok=True)
    rng_rows = []
    meta_rows = []
    pos_rows = []
    # 40 cells per FOV, 4 FOVs = 160 cells, 4 samples (one per FOV)
    for fov in (1, 2, 3, 4):
        fx = (fov - 1) * 1000.0
        pos_rows.append({"FOV": fov, "x_global_px": fx, "y_global_px": 0.0,
                         "x_global_mm": fx * 0.00012, "y_global_mm": 0.0})
        for j in range(40):
            cid = f"c{fov}_{j}"
            lx, ly = 10.0 + 5 * j, 12.0 + 3 * j
            meta_rows.append({
                "fov": fov, "cell_ID": cid,
                "CenterX_local_px": lx, "CenterY_local_px": ly,
                "CenterX_global_px": fx + lx, "CenterY_global_px": -ly,
                "Area": 100, "nCount_RNA": 120, "nFeature_RNA": 40,
            })
            row = {"fov": fov, "cell_ID": cid}
            # 3600 genes: deterministic pseudo-random counts, zero negative controls
            for g in range(3600):
                row[f"G{g:04d}"] = ((j * 7 + g * 3 + fov) % 4)
            row["NegativeA"] = 0
            rng_rows.append(row)
    df = pd.DataFrame(rng_rows)
    # FOV 4 的全部细胞负对照爆表 → QC (max_pct_ctrl=5%) 后该子样本 0 个细胞
    neg_mask = df["fov"] == 4
    df.loc[neg_mask, "NegativeA"] = 5000
    # 为节省生成时间直接写 gz
    df.to_csv(d / "s1_exprMat_file.csv.gz", index=False, compression="gzip")
    pd.DataFrame(meta_rows).to_csv(d / "s1_metadata_file.csv.gz", index=False, compression="gzip")
    pd.DataFrame(pos_rows).to_csv(d / "s1_fov_positions_file.csv.gz", index=False, compression="gzip")
    pd.DataFrame([
        {"FOV": 1, "Sample position": 1, "FFPE ID": "P1", "Genotype": "HET"},
        {"FOV": 2, "Sample position": 2, "FFPE ID": "P2", "Genotype": "HET"},
        {"FOV": 3, "Sample position": 3, "FFPE ID": "P3", "Genotype": "HET"},
        {"FOV": 4, "Sample position": 4, "FFPE ID": "P4", "Genotype": "KO"},
    ]).to_csv(d / "FOVindexing.csv", index=False)
    return d


def test_integration_skips_zero_cell_sample_and_keeps_hvg_path(tmp_path: Path):
    root = tmp_path / "data"
    d = _make_big_cosmx(root)
    parent = "big"
    res = subprocess.run(
        [sys.executable, str(REMOTE), "--dir", str(d), "--root", str(root),
         "--parent-id", parent, "--existing", "{}"],
        capture_output=True, text=True, cwd=str(CODE),
    )
    assert res.returncode == 0, res.stderr
    out = json.loads(res.stdout)
    children = out["created"]
    assert len(children) == 4
    empty_child = "big__P4-4"
    assert empty_child in children

    integ_out = tmp_path / "integration"
    env = dict(os.environ)
    env["PYTHONPATH"] = str(CODE)
    env["TMPDIR"] = str(tmp_path / "tmpcache")
    (tmp_path / "tmpcache").mkdir()
    r = subprocess.run(
        [sys.executable, str(CODE / "cosmx_integration.py"),
         "--data-root", str(root), "--dataset-ids", ",".join(children),
         "--out", str(integ_out), "--method", "pca",
         "--max-cells-per-sample", "150", "--resolution", "0.8"],
        capture_output=True, text=True, env=env, cwd=str(CODE),
    )
    assert r.returncode == 0, r.stderr[-2000:]
    summary = json.loads((integ_out / "integration_summary.json").read_text(encoding="utf-8"))
    assert summary["status"] == "ok"
    assert empty_child not in summary["samples"]
    assert summary["empty_samples"] == [empty_child]
    assert set(summary["samples"]) == {"big__P1-1", "big__P2-2", "big__P3-3"}
    assert summary["n_cells"] == 120
    assert summary["n_vars"] if "n_vars" in summary else True
    assert (integ_out / "adata_integrated.h5ad").is_file()
    # HVG path really ran (3600 genes > 3000) and no empty sample leaked in
    assert summary["n_hvg"] == 2000
    print("[test] integration skipped empty sample; n_hvg =", summary["n_hvg"])

    # If fewer than two non-empty samples remain, summary explains why instead of crashing.
    out2 = tmp_path / "insufficient"
    r2 = subprocess.run(
        [sys.executable, str(CODE / "cosmx_integration.py"),
         "--data-root", str(root), "--dataset-ids", f"{children[0]},{empty_child}",
         "--out", str(out2), "--method", "pca", "--max-cells-per-sample", "150"],
        capture_output=True, text=True, env=env, cwd=str(CODE),
    )
    assert r2.returncode == 0, r2.stderr[-1500:]
    s2 = json.loads((out2 / "integration_summary.json").read_text(encoding="utf-8"))
    assert s2["status"] == "insufficient_samples"
    assert s2["empty_samples"] == [empty_child]
    assert "QC 后 0 细胞" in s2["message"]
    assert not (out2 / "adata_integrated.h5ad").exists()
