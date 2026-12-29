"""Tests for sample-matched default references (panel / species / tissue)."""
from __future__ import annotations

from pathlib import Path

import pytest
from fastapi.testclient import TestClient

import cosmx_platform.main as main_mod
from cosmx_platform.main import app
from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.services.sample_defaults import suggest_defaults


@pytest.fixture
def repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SqliteRepo:
    r = SqliteRepo(tmp_path / "defaults.db")
    monkeypatch.setattr(main_mod, "_repo", r)
    return r


def _add(repo: SqliteRepo, sid: str, **kw) -> None:
    row = {"sample_id": sid, "has_expr": 1, "has_metadata": 1, "has_positions": 1}
    row.update(kw)
    repo.upsert_sample(row)


def test_1k_mouse_colon_reference(repo: SqliteRepo) -> None:
    _add(repo, "mouse_colon", panel="1K", organism="mouse", tissue="colon")
    out = suggest_defaults(["mouse_colon"], repo)
    assert out["panel"]["class"] == "1k" and out["panel"]["label"] == "1K"
    assert out["organism"]["value"] == "mouse" and out["tissue"]["value"] == "colon"
    assert out["suggested"] == {"qc.min_counts": 50, "integration.min_counts": 50}
    assert out["qc_band"]["lo"] == 20 and out["qc_band"]["hi"] == 50
    assert out["qc_band"]["cap_pct"] == 10
    assert out["qc_band"]["cap_pct_lenient"] == 5
    assert any("非硬性上限" in n and "面积/分割/FOV" in n for n in out["notes"])
    mk = out["marker"]
    assert mk["n_lineages"] >= 8 and mk["n_subtypes"] >= 1
    assert "Epithelial" in mk["subtypes"]
    assert "Colonocyte" in mk["subtypes"]["Epithelial"]
    assert mk["custom"] == "" and mk["mode"] == "merge"
    assert out["atlas"] is not None
    assert "Adult_Mouse_Gut.pkl" in out["atlas"]["models"]
    assert any("1K" in n and "50" in n for n in out["notes"])


def test_6k_human_brain_reference(repo: SqliteRepo) -> None:
    _add(repo, "brain6k", panel="6K", organism="human", tissue="brain")
    out = suggest_defaults(["brain6k"], repo)
    assert out["panel"]["class"] == "mid" and out["panel"]["label"] == "6K"
    assert out["suggested"] == {"qc.min_counts": 100, "integration.min_counts": 100}
    assert out["qc_band"]["lo"] == 50 and out["qc_band"]["hi"] == 100
    assert out["marker"]["n_subtypes"] >= 1
    assert set(out["marker"]["tissue_lineages"]) >= {"Astrocyte", "Neuron", "Oligodendrocyte"}
    assert out["atlas"] and any("Prefrontal" in m or "MTG" in m or "Brain" in m
                                for m in out["atlas"]["models"])


def test_wtx_reference_mentions_official_floor(repo: SqliteRepo) -> None:
    _add(repo, "wtx", panel="WTA", organism="human", tissue="breast")
    out = suggest_defaults(["wtx"], repo)
    assert out["panel"]["class"] == "wtx" and out["panel"]["label"] == "WTx"
    assert out["suggested"]["qc.min_counts"] == 200
    assert out["qc_band"]["lo"] == 100 and out["qc_band"]["hi"] == 200
    assert out["qc_band"]["floor_counts"] == 256
    assert any("256" in n for n in out["notes"])


def test_mixed_panels_get_no_auto_threshold(repo: SqliteRepo) -> None:
    _add(repo, "k1", panel="1K", organism="human", tissue="kidney")
    _add(repo, "k6", panel="6K", organism="human", tissue="kidney")
    out = suggest_defaults(["k1", "k6"], repo)
    assert out["panel"]["mixed"] is True and out["panel"]["class"] is None
    assert out["suggested"] == {} and out["qc_band"] is None
    assert any("panel" in n.lower() and "不一致" in n for n in out["notes"])


def test_mixed_species_flags_and_no_atlas(repo: SqliteRepo) -> None:
    _add(repo, "h", panel="1K", organism="human", tissue="kidney")
    _add(repo, "m", panel="1K", organism="mouse", tissue="kidney")
    out = suggest_defaults(["h", "m"], repo)
    assert out["organism"]["mixed"] is True
    assert out["atlas"] is None and out["marker"]["mixed"] is True
    assert any("物种不一致" in n for n in out["notes"])


def test_missing_metadata_gives_actions(repo: SqliteRepo) -> None:
    _add(repo, "no_meta", panel="1K", organism="", tissue="")
    out = suggest_defaults(["no_meta"], repo)
    assert out["suggested"]["qc.min_counts"] == 50
    assert out["atlas"] is None and out["marker"]["n_lineages"] == 0
    joined = " ".join(out["notes"])
    assert "物种" in joined and "组织" in joined


def test_multi_sample_same_meta_supported(repo: SqliteRepo) -> None:
    _add(repo, "a", panel="1K", organism="mouse", tissue="colon")
    _add(repo, "b", panel="1K", organism="mouse", tissue="colon")
    out = suggest_defaults(["a", "b"], repo)
    assert out["panel"]["mixed"] is False
    assert out["suggested"]["qc.min_counts"] == 50
    assert out["atlas"] and "Adult_Mouse_Gut.pkl" in out["atlas"]["models"]


def test_defaults_endpoint(repo: SqliteRepo) -> None:
    _add(repo, "mouse_colon", panel="1K", organism="mouse", tissue="colon")
    c = TestClient(app)
    r = c.get("/api/v1/samples/defaults", params={"dataset_ids": "mouse_colon"})
    assert r.status_code == 200
    body = r.json()
    assert body["suggested"]["qc.min_counts"] == 50
    assert body["marker"]["n_subtypes"] >= 1
    r2 = c.get("/api/v1/samples/defaults", params={"dataset_ids": ""})
    assert r2.status_code == 400
    r3 = c.get("/api/v1/samples/defaults", params={"dataset_ids": "no_such"})
    assert r3.status_code == 400
