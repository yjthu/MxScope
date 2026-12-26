"""Guardrail tests for dialog parameter patches and read-only tool coverage."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from cosmx_platform.config import load_analysis_config
from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.schemas.dialog import IntentPatch, PatchBatch
from cosmx_platform.services import agent_tools
from cosmx_platform.services.patch import apply_patches


@pytest.fixture
def repo(tmp_path: Path) -> SqliteRepo:
    return SqliteRepo(tmp_path / "guard.db")


def _completed(repo: SqliteRepo, run_id: str, tweak: dict | None = None) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    for section, kv in (tweak or {}).items():
        cfg.setdefault(section, {}).update(kv)
    repo.create_run(run_id, ["s1"], cfg)
    repo.update_status(run_id, 1, "COMPLETED", "report")


def test_propose_change_rejects_unknown_param_path() -> None:
    ctx: dict = {}
    out = json.loads(agent_tools.execute(
        "propose_change",
        {"intent": "set_param", "path": "transfer.reference_model", "value": "Cells.pkl"}, ctx))
    assert out["accepted"] is False
    assert "未知参数路径" in out["error"]
    assert "transfer.model" in out["error"]   # 提示最近的真实参数
    assert not ctx.get("patches")


@pytest.mark.parametrize("path,value", [
    ("qc.min_counts", -5),
    ("qc.min_counts", "abc"),
    ("qc.max_pct_ctrl", 150),
    ("cluster.resolution", 0),
    ("cluster.n_pcs", 0),
    ("transfer.model", ""),
])
def test_propose_change_rejects_invalid_values(path: str, value) -> None:
    ctx: dict = {}
    out = json.loads(agent_tools.execute(
        "propose_change", {"intent": "set_param", "path": path, "value": value}, ctx))
    assert out["accepted"] is False
    assert not ctx.get("patches")


def test_propose_change_normalizes_valid_value() -> None:
    ctx: dict = {}
    out = json.loads(agent_tools.execute(
        "propose_change",
        {"intent": "set_param", "path": "qc.min_counts", "value": "80"}, ctx))
    assert out["accepted"] is True
    assert ctx["patches"][0]["path"] == "qc.min_counts"
    assert ctx["patches"][0]["value"] == 80 and isinstance(ctx["patches"][0]["value"], int)


def test_apply_patches_rejects_invalid_set_param(repo: SqliteRepo) -> None:
    _completed(repo, "guard1")
    with pytest.raises(ValueError, match="未知参数路径"):
        apply_patches(repo, "guard1", PatchBatch(patches=[
            IntentPatch(intent="set_param", path="transfer.reference_model", value="Cells.pkl")]))
    with pytest.raises(ValueError, match="不能小于"):
        apply_patches(repo, "guard1", PatchBatch(patches=[
            IntentPatch(intent="set_param", path="qc.min_counts", value=-5)]))
    assert repo.latest_revision("guard1") == 1   # 被拒的补丁不产生新 revision


def test_apply_patches_accepts_valid_set_param(repo: SqliteRepo) -> None:
    _completed(repo, "guard2")
    new = apply_patches(repo, "guard2", PatchBatch(patches=[
        IntentPatch(intent="set_param", path="cluster.resolution", value=1.2)]))
    assert new.revision == 2
    assert new.config.cluster["resolution"] == 1.2


def test_run_status_exposes_current_params(repo: SqliteRepo, monkeypatch) -> None:
    _completed(repo, "guard3", {"cluster": {"resolution": 1.5},
                                "transfer": {"model": "Cells_Human_Tonsil.pkl"}})
    monkeypatch.setattr(agent_tools, "_repo", lambda: (repo, None))
    d = json.loads(agent_tools.tool_run_status("guard3"))
    assert d["params"]["cluster.resolution"] == 1.5
    assert d["params"]["transfer.model"] == "Cells_Human_Tonsil.pkl"
    assert d["params"]["qc.min_counts"] == 100


def test_run_diagnosis_exposes_stability_v2(tmp_path: Path, monkeypatch) -> None:
    run = tmp_path / "run_v2"
    (run / "evaluation").mkdir(parents=True)
    (run / "evaluation_stability_v2").mkdir()
    (run / "evaluation" / "evaluation.json").write_text(json.dumps({
        "overall_verdict": "WITH_CAVEATS",
        "reasons": ["MIXED_LINEAGE: cluster 8"],
        "gates": [{"gate": "MIXED_LINEAGE", "level": "WARN", "detail": "cluster 8"}],
        "thresholds": {},
    }), encoding="utf-8")
    (run / "evaluation_stability_v2" / "evaluation.json").write_text(json.dumps({
        "stability_rule": "v2", "overall_verdict": "WITH_CAVEATS",
        "stability_v2": {"level": "SENSITIVE",
                         "operating_point": {"min_counts": 100, "resolution": 1.5},
                         "events": [{"type": "annotation_degraded", "lineage": "Unresolved",
                                     "severity": "SENSITIVE", "resolution": 2.0, "pct": 25.1}],
                         "band_max": 22.82},
    }), encoding="utf-8")
    monkeypatch.setattr(agent_tools, "run_dir", lambda run_id, s=None: run)
    d = json.loads(agent_tools.tool_run_diagnosis("run_v2"))
    assert d["verdict"] == "WITH_CAVEATS"
    assert d["stability_v2"]["level"] == "SENSITIVE"
    assert d["stability_v2"]["events"][0]["pct"] == 25.1
    assert d["stability_v2"]["band_max"] == 22.82


def test_run_diagnosis_reads_stability_v2_from_main_evaluation(tmp_path: Path, monkeypatch) -> None:
    """正常主流程：evaluator 把 stability_v2 直接写进 evaluation/evaluation.json。"""
    run = tmp_path / "run_main_v2"
    (run / "evaluation").mkdir(parents=True)
    (run / "evaluation" / "evaluation.json").write_text(json.dumps({
        "overall_verdict": "WITH_CAVEATS",
        "stability_rule": "v2",
        "reasons": ["MIXED_LINEAGE: cluster 8"],
        "gates": [{"gate": "MIXED_LINEAGE", "level": "WARN", "detail": "cluster 8"}],
        "thresholds": {},
        "stability_v2": {"rule": "v2", "level": "SENSITIVE",
                         "operating_point": {"min_counts": 100, "resolution": 1.5},
                         "events": [{"type": "rank_flip", "lineage": "Myeloid / Endothelial",
                                     "severity": "SENSITIVE", "resolution": 1.0, "pct": 1.2}],
                         "band_max": 7.7},
    }), encoding="utf-8")
    monkeypatch.setattr(agent_tools, "run_dir", lambda run_id, s=None: run)
    d = json.loads(agent_tools.tool_run_diagnosis("run_main_v2"))
    assert d["verdict"] == "WITH_CAVEATS"
    assert d["stability_v2"]["rule"] == "v2"
    assert d["stability_v2"]["level"] == "SENSITIVE"
    assert d["stability_v2"]["events"][0]["type"] == "rank_flip"
    assert d["stability_v2"]["band_max"] == 7.7


def test_run_diagnosis_prefers_main_evaluation_over_legacy_dir(tmp_path: Path, monkeypatch) -> None:
    run = tmp_path / "run_both"
    (run / "evaluation").mkdir(parents=True)
    (run / "evaluation_stability_v2").mkdir()
    (run / "evaluation" / "evaluation.json").write_text(json.dumps({
        "overall_verdict": "REPORTABLE", "stability_rule": "v2", "gates": [], "reasons": [],
        "stability_v2": {"rule": "v2", "level": "PASS", "operating_point": {},
                         "events": [], "band_max": 0.6},
    }), encoding="utf-8")
    (run / "evaluation_stability_v2" / "evaluation.json").write_text(json.dumps({
        "stability_rule": "v2", "overall_verdict": "WITH_CAVEATS",
        "stability_v2": {"level": "SENSITIVE", "events": [{"type": "legacy"}], "band_max": 9.9},
    }), encoding="utf-8")
    monkeypatch.setattr(agent_tools, "run_dir", lambda run_id, s=None: run)
    d = json.loads(agent_tools.tool_run_diagnosis("run_both"))
    assert d["stability_v2"]["level"] == "PASS"
    assert d["stability_v2"]["events"] == []


def test_run_diagnosis_omits_stability_v2_when_absent(tmp_path: Path, monkeypatch) -> None:
    run = tmp_path / "run_no_v2"
    (run / "evaluation").mkdir(parents=True)
    (run / "evaluation" / "evaluation.json").write_text(json.dumps({
        "overall_verdict": "REPORTABLE", "reasons": [], "gates": []}), encoding="utf-8")
    monkeypatch.setattr(agent_tools, "run_dir", lambda run_id, s=None: run)
    d = json.loads(agent_tools.tool_run_diagnosis("run_no_v2"))
    assert "stability_v2" not in d


@pytest.mark.parametrize("intent,value", [
    ("set_confirm_mode", "step"),
    ("set_purpose", "quality"),
    ("set_integration_method", "bbknn"),
    ("set_segmentation_mode", "rerun"),
])
def test_propose_change_rejects_invalid_enum_values(intent: str, value) -> None:
    ctx: dict = {}
    out = json.loads(agent_tools.execute(
        "propose_change", {"intent": intent, "value": value}, ctx))
    assert out["accepted"] is False
    assert not ctx.get("patches")


def test_propose_change_coerces_bool_and_sample_list() -> None:
    ctx: dict = {}
    out = json.loads(agent_tools.execute(
        "propose_change", {"intent": "toggle_spatial", "value": "false"}, ctx))
    assert out["accepted"] is True and ctx["patches"][0]["value"] is False
    ctx2: dict = {}
    out2 = json.loads(agent_tools.execute(
        "propose_change", {"intent": "set_samples", "value": "s1,s2"}, ctx2))
    assert out2["accepted"] is True and ctx2["patches"][0]["value"] == ["s1", "s2"]
