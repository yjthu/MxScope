"""FOV-level sample metadata from FOVindexing.csv."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

CODE = Path(__file__).resolve().parents[2] / "code"
if str(CODE) not in sys.path:
    sys.path.insert(0, str(CODE))

import cosmx_reader as cr  # noqa: E402
from cosmx_platform.services.ingest_catalog import _fov_sample_probe, record_from_listing  # noqa: E402


def test_fov_index_parsing_and_summary(tmp_path: Path):
    pd.DataFrame({
        "FOV": [1, 2, 3, 4],
        "Sample position": [16, 16, 17, 17],
        "FFPE ID": ["P8", "P8", "P8", "P9"],
        "Genotype": ["HET", "HET", "KO", "KO"],
    }).to_csv(tmp_path / "FOVindexing.csv", index=False)
    idx = cr.read_fov_sample_index(tmp_path)
    assert list(idx["fov_sample_id"]) == ["P8:16", "P8:16", "P8:17", "P9:17"]
    cells = pd.DataFrame({"fov": [1, 1, 2, 3, 4, 9], "cell_ID": list("abcdef")})
    merged = cr.merge_fov_samples(cells, idx)
    assert list(merged.loc[merged["fov"] == 1, "fov_ffpe_id"]) == ["P8", "P8"]
    assert merged.loc[merged["fov"] == 9, "fov_sample_id"].iloc[0] == ""
    rep = cr.summarize_fov_samples(merged, idx)
    assert rep["available"] is True and rep["n_samples"] == 3
    assert rep["n_fov_unassigned"] == 1 and rep["warning"] is True
    assert {s["sample_id"]: s["n_fov"] for s in rep["samples"]} == {
        "P8:16": 2, "P8:17": 1, "P9:17": 1}
    # Missing index must be reported, not silently treated as one sample.
    empty = tmp_path / "empty"
    empty.mkdir()
    assert cr.read_fov_sample_index(empty).empty
    assert cr.summarize_fov_samples(cells, cr.read_fov_sample_index(empty))["available"] is False


def test_ingest_probe_and_dataset_summary(tmp_path: Path):
    pd.DataFrame({
        "FOV": [1, 2, 3], "Sample position": [1, 1, 2],
        "FFPE ID": ["S1", "S1", "S1"], "Genotype": ["Ctrl", "Ctrl", "KO"],
    }).to_csv(tmp_path / "FOVindexing.csv", index=False)
    probe = _fov_sample_probe(tmp_path)
    assert probe["available"] and probe["n_samples"] == 2
    rec = record_from_listing("demo", ["FOVindexing.csv"], 100, None, str(tmp_path),
                              fov_samples=probe)
    assert rec["n_fov_samples"] == 2
    assert "S1:2" in rec["fov_samples"]
