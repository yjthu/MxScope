"""Platform tests: config, repo, patch engine, report, API."""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from cosmx_platform.config import load_analysis_config
import cosmx_platform.main as main_mod
from cosmx_platform.main import app
from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.schemas.dialog import IntentPatch, PatchBatch
from cosmx_platform.services.patch import apply_patches
from cosmx_platform.services.report import render_report


@pytest.fixture
def repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SqliteRepo:
    r = SqliteRepo(tmp_path / "test.db")
    # Keep API tests away from the production queue: otherwise the worker picks
    # up test runs and burns through retries against non-existent datasets.
    monkeypatch.setattr(main_mod, "_repo", r)
    return r


def test_config_defaults() -> None:
    cfg = load_analysis_config()
    assert cfg.purpose.value == "composition"
    # 默认不冻结谱系：空列表 = 允许全部内置/组织谱系（旧默认 5 类会排除
    # Endothelial/T_NK/B 与脑谱系，6K/WTx 默认跑不对）
    assert cfg.annotate["frozen_types"] == []
    # 空间邻域默认开启：它是唯一回答「谁挨着谁」的模块，且成本只有几秒。
    # 谱系不足两类时脚本标 insufficient，不会伪造结论。
    assert cfg.spatial_neighborhood["enabled"] is True
    assert cfg.integration.enabled is False


def test_repo_multi_sample(repo: SqliteRepo) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    rec = repo.create_run("r1", ["s1", "s2"], cfg)
    assert rec.dataset_ids == ["s1", "s2"]
    assert repo.get_run("r1").dataset_ids == ["s1", "s2"]  # type: ignore[union-attr]
    assert len(repo.pending()) == 1


def test_patch_creates_revision(repo: SqliteRepo) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    rec = repo.create_run("r2", ["s1", "s2"], cfg)
    repo.update_status("r2", 1, "COMPLETED", "report")
    new = apply_patches(repo, "r2", PatchBatch(patches=[
        IntentPatch(intent="set_samples", value=["s1", "s3"]),
        IntentPatch(intent="toggle_integration", value=True),
        IntentPatch(intent="set_integration_method", value="combat"),
    ]))
    assert new.revision == 2
    assert new.dataset_ids == ["s1", "s3"]
    assert new.config.integration.method == "combat"
    assert new.config.integration.enabled is True


def test_patch_rejects_single_sample(repo: SqliteRepo) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("r3", ["s1"], cfg)
    repo.update_status("r3", 1, "COMPLETED", "report")
    with pytest.raises(ValueError, match="at least 2"):
        apply_patches(repo, "r3", PatchBatch(patches=[
            IntentPatch(intent="set_samples", value=["s1"]),
        ]))


def test_api_health_and_create(repo: SqliteRepo) -> None:
    c = TestClient(app)
    assert c.get("/api/v1/health").json()["status"] == "ok"
    r = c.post("/api/v1/runs", json={"run_id": "api_test", "dataset_ids": ["a", "b"]})
    assert r.status_code == 200
    assert r.json()["status"] == "QUEUED"


def test_api_config_exposes_spatial() -> None:
    c = TestClient(app)
    cfg = c.get("/api/v1/config").json()
    assert "spatial_neighborhood" in cfg
    assert "integration" in cfg


def test_report_marker_only_omits_transfer_chapter(
    repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """只用 marker 的跑法：报告不能说「已含参考转移裁决」，也不该留空章节。"""
    from cosmx_platform import config as cfgmod

    rec = repo.create_run("mk_only", ["s1"], load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    # report 模块在导入时就绑定了 run_dir/get_settings，只 patch config 模块不够
    from cosmx_platform.services import report as report_mod
    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config",
                  "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config",
                  "ssh_password": ""})())
    base = home / "runs" / "mk_only"
    (base / "annot").mkdir(parents=True)
    (base / "annot" / "annotation_summary.json").write_text(json.dumps({
        "organism": "human", "species": "human", "tissue": "kidney",
        "assayable_types": {"Epithelial": ["EPCAM", "KRT8"]},
        "not_assayable_types": {},
        "thresholds": {"min_markers": 2, "min_marker_expr": 1.0, "min_margin": 0.25},
        "custom_markers": {"mode": "merge", "source": "inline",
                           "types": ["Tumor_like"], "n_genes": {"Tumor_like": 3}},
    }), encoding="utf-8")
    (base / "adjudicate").mkdir()
    (base / "adjudicate" / "final_composition.csv").write_text(
        "final,n,pct\nEpithelial,100,50.0\nTumor_like,60,30.0\nUnresolved,40,20.0\n",
        encoding="utf-8")
    (base / "adjudicate" / "adjudication.csv").write_text(
        "leiden,n,marker_label,final,tier\n0,100,Epithelial,Epithelial,high\n"
        "1,60,Tumor_like,Tumor_like,high\n", encoding="utf-8")
    (base / "adjudicate" / "adjudication_summary.json").write_text(json.dumps({
        "mode": "marker_only", "marker_only": True, "transfer_used": False,
    }), encoding="utf-8")

    html = render_report(rec).read_text(encoding="utf-8")
    assert "只做 marker 注释" in html                 # 第 4 章头部改口径
    assert "已含参考转移裁决" not in html
    # 「参考转移与双方法裁决」这个词在第 4 章的说明句里也会出现（「已跳过…」），
    # 所以只断言没有这一章，不是没有这个词
    assert ". 参考转移与双方法裁决</h2>" not in html
    assert "自定义 marker 表" in html and "Tumor_like" not in html.split("自定义 marker 表")[1][:80]


def test_report_render(repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch,
                       tmp_path: Path) -> None:
    from cosmx_platform import config as cfgmod
    rec = repo.create_run("report_test", ["s1"], load_analysis_config().model_dump(mode="json"))
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": tmp_path, "config_dir": tmp_path / "config",
                  "ssh_password": ""})())
    p = render_report(rec)
    assert p.exists()
    assert "<!doctype html>" in p.read_text(encoding="utf-8")


def test_report_renders_stability_v2_events_and_qc_band(
    repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """v2 判据：报告给出结构性翻转事件表与 QC 敏感性表，英文版同步译出。"""
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("stab_v2", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    run = home / "runs" / "stab_v2"
    (run / "evaluation").mkdir(parents=True)
    (run / "stability").mkdir(parents=True)
    (run / "evaluation" / "evaluation.json").write_text(json.dumps({
        "overall_verdict": "WITH_CAVEATS",
        "reasons": ["STABILITY_V2: 推断轴上存在结构性翻转（存在性/排序/注释退化），详见稳定性章事件表"],
        "gates": [],
        "stability": [
            {"lineage": "Neuron", "median": 22.5, "min": 22.2, "max": 23.5,
             "range": 1.3, "verdict": "ROBUST"},
            {"lineage": "Myeloid", "median": 6.2, "min": 5.9, "max": 7.6,
             "range": 1.7, "verdict": "SENSITIVE"},
        ],
        "stability_v2": {
            "rule": "v2",
            "operating_point": {"min_counts": 100.0, "resolution": 1.5},
            "center_missing": [],
            "inference_axis": [1.0, 1.5, 2.0], "qc_axis": [50.0, 100.0, 130.0],
            "majors": ["Neuron", "Myeloid"], "band_max": 1.7,
            "events": [{
                "type": "rank_flip", "lineage": "Myeloid / Endothelial",
                "pair": ["Myeloid", "Endothelial"], "label": "主要谱系排序翻转",
                "severity": "SENSITIVE", "resolution": 1.0, "pct": 0.5, "reference": 0.5}],
            "bands": {"Neuron": {"min": 22.2, "max": 23.5, "range": 1.3}},
            "unresolved": {"median": 4.1, "min": 0.6, "max": 5.1, "range": 4.5, "threshold": 15.0},
            "qc_band": {"min_counts": ["50", "100", "130"],
                        "total_cells": {"50": 188686, "100": 178531, "130": 162000},
                        "rows": [{"lineage": "Neuron", "at_op": 22.5, "min": 22.2,
                                  "max": 24.1, "range": 1.9}]},
            "level": "SENSITIVE", "n_unstable": 0, "n_sensitive": 1,
        },
    }), encoding="utf-8")
    (run / "stability" / "stability_meta.json").write_text(json.dumps({
        "min_counts": [50, 100, 130], "resolutions": [1.0, 1.5, 2.0],
        "n_pcs": [30], "frozen_types": ["Neuron", "Myeloid", "Endothelial"],
        "min_margin": 0.25, "scope": "sample_h5ad", "n_total": 188686,
        "n_subsampled": 188686, "samples": [], "tissue": "brain",
        "species": "human", "lineage_source": "tissue_markers:human:brain",
        "n_hvg": 2000, "source": "x.h5ad",
    }), encoding="utf-8")
    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    html = render_report(rec).read_text(encoding="utf-8")
    assert "结构性翻转事件" in html and "主要谱系排序翻转" in html
    assert "QC 阈值敏感性（不参与降档）" in html and "进入分析的细胞数" in html
    assert "判定口径 v2" in html
    from cosmx_platform.services import report_i18n
    # translate_html 的种子从 config_dir 读；测试里 settings 被指到空目录，补一份真实种子
    cfgdir = tmp_path / "config"
    cfgdir.mkdir(parents=True, exist_ok=True)
    seed_src = Path(__file__).resolve().parents[1] / "config" / "report_i18n_seed.json"
    (cfgdir / "report_i18n_seed.json").write_text(
        seed_src.read_text(encoding="utf-8"), encoding="utf-8")
    en = report_i18n.translate_html(html)
    assert "Structural flips" in en and "Rank swap among major lineages" in en
    assert "QC threshold sensitivity (does not downgrade)" in en
    assert "STABILITY_V2" in en
    assert "推断轴上存在结构性翻转" not in en


def test_integration_chip_groups() -> None:
    from cosmx_platform.schemas.analysis import IntegrationConfig
    from cosmx_platform.services.samples import load_samples, validate_integration
    reg = load_samples()
    plan = validate_integration(
        ["kidney_tumor6", "kidney_tumor14"],
        IntegrationConfig(enabled=True, dataset_ids=["kidney_tumor6", "kidney_tumor14"]),
        reg,
    )
    assert plan["n_chips"] == 1
    assert len(plan["chip_groups"]["Zenodo23928600"]) == 2
    # 同芯片时按芯片校正没有可校正的批次，必须明确告知会退回按样本
    assert any(("芯片" in w) or ("chip" in w) for w in plan["warnings"])


def test_integration_rejects_cross_species() -> None:
    from cosmx_platform.schemas.analysis import IntegrationConfig
    from cosmx_platform.services.samples import load_samples, validate_integration
    with pytest.raises(ValueError, match="cross-species"):
        validate_integration(
            ["mouse_colon_cosmx", "gastric_full"],
            IntegrationConfig(enabled=True,
                              dataset_ids=["mouse_colon_cosmx", "gastric_full"]),
            load_samples(),
        )


def test_segmentation_default_provided() -> None:
    from cosmx_platform.services.stages import STAGES
    cfg = load_analysis_config()
    assert cfg.segmentation.mode == "provided"
    assert STAGES["segmentation"].enabled(cfg) is False


def test_segmentation_rerun_enables_stage() -> None:
    from cosmx_platform.services.stages import STAGES
    from cosmx_platform.schemas.analysis import AnalysisConfig
    d = load_analysis_config().model_dump(mode="json")
    d["segmentation"]["mode"] = "rerun"
    cfg = AnalysisConfig(**d)
    assert STAGES["segmentation"].enabled(cfg) is True
    args = STAGES["segmentation"].args(cfg, {"h5ad": "/r/a.h5ad"})
    assert "--mode" in args and "rerun" in args


def test_segmentation_patch(repo: SqliteRepo) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("seg_r", ["s1"], cfg)
    repo.update_status("seg_r", 1, "COMPLETED", "report")
    new = apply_patches(repo, "seg_r", PatchBatch(patches=[
        IntentPatch(intent="set_segmentation_mode", value="verify"),
    ]))
    assert new.config.segmentation.mode == "verify"


def test_mainline_vs_optional_stages() -> None:
    from cosmx_platform.services.stages import (
        STAGES, MAINLINE_STAGES, OPTIONAL_STAGES,
    )
    assert set(MAINLINE_STAGES).isdisjoint(OPTIONAL_STAGES)
    assert STAGES["ingest"].optional is False
    assert STAGES["cluster"].optional is False
    assert STAGES["segmentation"].optional is True
    assert STAGES["integration"].optional is True
    assert STAGES["spatial_neighborhood"].optional is True


def test_stage_args_are_whitelisted() -> None:
    """Every flag a stage emits must be reachable by the legacy script.

    白名单漏项会让远程脚本直接 argparse 失败（unrecognized arguments），
    而且只有在真跑数据时才暴露，所以在这里做成静态断言。
    """
    import yaml

    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    cfg.dataset_ids = ["s1", "s2"]
    cfg.integration.enabled = True
    cfg.integration.dataset_ids = ["s1", "s2"]
    cfg.spatial_neighborhood["enabled"] = True
    ctx = {
        "dataset_path": "/data/raw/s1", "run_dir": "/runs/r1",
        "h5ad": "/runs/r1/qc/s1.h5ad", "annot_dir": "/runs/r1/annot",
        "transfer_dir": "/runs/r1/transfer", "transfer_ok": "1",
        "data_root": "/data/raw", "chip_map": "/tmp/chip.json",
        "stability_csv": "/runs/r1/stability/stability_long.csv",
        "organism": "human", "tissue": "kidney", "dataset_id": "s1",
    }
    spec_path = Path(__file__).resolve().parents[1] / "config" / "script_args.yaml"
    spec = yaml.safe_load(spec_path.read_text(encoding="utf-8"))
    # 上下文参数由平台注入，不来自用户配置
    # --tissue/--species：从「配置→样本注册表」取值后注入，白名单只约束
    # 用户配置透传的那一段（与 --types 同理）。
    context = {
        "--dir", "--out", "--in", "--p1", "--marker", "--transfer", "--types",
        "--purpose", "--labels", "--data-root", "--dataset-ids", "--chip-map",
        "--dataset-id", "--stability", "--tissue", "--species", "--h5ad",
    }
    for name, stage in STAGES.items():
        entry = spec.get(stage.script)
        if entry is None:
            continue  # 未登记脚本不做过滤，由远程脚本自行校验
        allowed = {"--" + k.replace("_", "-")
                   for k in list(entry.get("flags") or []) + list(entry.get("values") or [])}
        emitted = {a for a in stage.args(cfg, ctx) if a.startswith("--")}
        unknown = emitted - allowed - context
        assert not unknown, f"{name} emits non-whitelisted args: {sorted(unknown)}"


def test_stability_and_evaluate_share_thresholds() -> None:
    """稳定性网格与判定必须用同一套阈值，且网格以工作点为中心（v2）。"""
    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    ctx = {"dataset_path": "/data/raw/s1", "run_dir": "/runs/r1",
           "stability_csv": "/runs/r1/stability/stability_long.csv"}
    stab = STAGES["stability"].args(cfg, ctx)
    ev = STAGES["evaluate"].args(cfg, ctx)
    # 默认配置 min_counts=50（1K 保守参考）、resolution=0.8 → 网格围绕工作点派生
    assert "25,50,65" in stab and "25,50,65" in ev            # min_counts 梯度含工作点
    assert "0.5,0.8,1.1" in stab and "0.5,0.8,1.1" in ev    # resolution 梯度含工作点
    # 整数值的浮点会按紧凑写法输出（5 而非 5.0），argparse 的 float 两者都收
    assert float(ev[ev.index("--low-cut") + 1]) == float(cfg.stability["low_cut_pp"])
    assert ev[ev.index("--resolution") + 1] == "0.8"
    assert ev[ev.index("--stability-rule") + 1] == "v2"
    # 显式配置网格时不派生
    cfg2 = load_analysis_config()
    cfg2.stability["min_counts_grid"] = [60, 120]
    cfg2.stability["resolution_grid"] = [0.4, 1.2]
    stab2 = STAGES["stability"].args(cfg2, ctx)
    assert "60,120" in stab2 and "0.4,1.2" in stab2
    assert "--strategy" not in ev and "--strategy" not in stab
    # 旧脚本没有 strategy / low-confidence-adopt，不能再下发
    adj = STAGES["adjudicate"].args(cfg, {"run_dir": "/runs/r1"})
    assert "--strategy" not in adj and "--low-confidence-adopt" not in adj


def test_cluster_inherits_qc_thresholds() -> None:
    """聚类脚本自带过滤阈值，必须跟随平台 QC 设置，否则两处口径不一致。"""
    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    cfg.qc["min_counts"] = 137
    args = STAGES["cluster"].args(cfg, {"dataset_path": "/data/raw/s1",
                                        "run_dir": "/runs/r1"})
    assert args[args.index("--min-counts") + 1] == "137"


def test_integration_thresholds_reach_script() -> None:
    """整合段的 QC/聚类参数必须真的下发。

    IntegrationConfig 早期没声明这些字段，Pydantic 会静默丢弃 base.yaml 里
    的值，脚本只能用自己的默认值——改平台配置等于没改。
    """
    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    cfg.dataset_ids = ["s1", "s2"]
    cfg.integration.enabled = True
    cfg.integration.dataset_ids = ["s1", "s2"]
    cfg.integration.min_counts = 77
    cfg.integration.resolution = 1.1
    cfg.integration.n_hvg = 1500
    args = STAGES["integration"].args(cfg, {"data_root": "/d", "run_dir": "/r"})
    assert args[args.index("--min-counts") + 1] == "77"
    assert args[args.index("--resolution") + 1] == "1.1"
    assert args[args.index("--n-hvg") + 1] == "1500"


def test_not_implemented_marker() -> None:
    from cosmx_platform.services.runner import RunResult
    assert RunResult(False, '{"status":"NOT_IMPLEMENTED"}', "", 42).not_implemented
    assert not RunResult(False, "", "syntax error", 1).not_implemented


def test_confirm_mode_default_interactive() -> None:
    cfg = load_analysis_config()
    assert cfg.confirm_mode == "interactive"


def test_checkpoint_lifecycle(repo: SqliteRepo) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("cp_r", ["s1"], cfg)
    repo.add_checkpoint("cp_r", 1, "after_qc", ["/tmp/qc.csv"])
    row = repo.checkpoint("cp_r", 1, "after_qc")
    assert row is not None and row["status"] == "WAITING"
    repo.resolve_checkpoint("cp_r", 1, "after_qc")
    assert repo.checkpoint("cp_r", 1, "after_qc")["status"] == "APPROVED"


def test_scale_estimate_dense_vs_sparse() -> None:
    from cosmx_platform.schemas.analysis import ResourceConfig
    from cosmx_platform.services.scale import estimate
    cfg = ResourceConfig(max_cells_full=2_000_000)
    small = estimate(276_000, 1_000, cfg=cfg)
    assert small.action == "full"
    big = estimate(2_500_000, 6_000, cfg=cfg)
    assert big.exceeds_limit is True
    assert big.action == "downsample"
    assert big.dense_gb > big.sparse_gb


def test_scale_auto_limit_varies_with_hardware() -> None:
    import dataclasses
    from cosmx_platform.services import resources
    hw_small = resources.Hardware(32.0, 8.0, 8, 100.0)
    hw_big = resources.Hardware(1024.0, 900.0, 128, 100000.0)
    small = resources.safe_max_cells(hw_small, genes=6000)
    big = resources.safe_max_cells(hw_big, genes=6000)
    assert small < big
    assert small >= 50_000


def test_scale_reject_when_downsample_disabled() -> None:
    from cosmx_platform.schemas.analysis import ResourceConfig
    from cosmx_platform.services.scale import estimate
    cfg = ResourceConfig(max_cells_full=100, downsample_if_over=False)
    est = estimate(1_000, 1_000, cfg=cfg)
    assert est.action == "reject"


def test_api_scale_guard_rejects() -> None:
    c = TestClient(app)
    r = c.post("/api/v1/runs", json={
        "run_id": "huge", "dataset_ids": ["s1"], "n_cells": 5_000_000, "n_genes": 6_000,
        "config": {"resources": {"max_cells_full": 1000, "downsample_if_over": False}},
    })
    assert r.status_code == 400


def test_sample_sheet_parse() -> None:
    from cosmx_platform.services.ingest_catalog import parse_sample_sheet
    rows = parse_sample_sheet(
        "folder,chip_id,tissue,organism,genotype\n"
        "s1,RunA,kidney,human,WT\n"
        "s2,RunA,kidney,human,KO\n")
    assert len(rows) == 2
    assert rows[0]["sample_id"] == "s1"
    assert rows[1]["chip_id"] == "RunA"
    assert rows[1]["genotype"] == "KO"


def test_sample_registry_crud(repo: SqliteRepo) -> None:
    repo.upsert_sample({"sample_id": "s1", "chip_id": "R1", "tissue": "kidney",
                        "organism": "human", "source": "scan"})
    repo.upsert_sample({"sample_id": "s1", "genotype": "KO", "source": "sheet"})
    rows = {r["sample_id"]: r for r in repo.all_samples()}
    assert rows["s1"]["chip_id"] == "R1"
    assert rows["s1"]["genotype"] == "KO"


def test_dialog_parse_turns_off_integration() -> None:
    from cosmx_platform.services.dialog import parse_prompt
    r = parse_prompt("把整合关掉", ["s1", "s2"])
    assert r["patches"] == [{"intent": "toggle_integration", "value": False}]
    assert "关闭" in r["summary"]


def test_dialog_parse_unknown_is_not_a_patch() -> None:
    from cosmx_platform.services.dialog import parse_prompt
    r = parse_prompt("随便聊聊", ["s1", "s2"])
    assert r["patches"] == []
    assert "未识别" in r["summary"]


def test_patch_rerun_from_marks_resume_stage(repo: SqliteRepo) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("rerun_case", ["s1"], cfg)
    repo.update_status("rerun_case", 1, "COMPLETED", "report")
    new = apply_patches(repo, "rerun_case", PatchBatch(patches=[
        IntentPatch(intent="rerun_from", value="qc"),
    ]))
    rec = repo.get_run("rerun_case", new.revision)
    assert rec is not None
    from cosmx_platform.services.stages import STAGE_ORDER
    # 标记「qc 的前一个阶段」为 approved，worker 据此从 qc 续跑
    assert rec.current_stage == STAGE_ORDER[STAGE_ORDER.index("qc") - 1] + ":approved"


def test_rerun_endpoint_queues_from_annotate(repo: SqliteRepo) -> None:
    """人工复核保存后的「一键重跑」：排队、标记起点、留下审计事件。"""
    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("rr1", ["s1"], cfg)
    repo.update_status("rr1", 1, "COMPLETED", "report")
    c = TestClient(app)
    r = c.post("/api/v1/runs/rr1/rerun",
               json={"from_stage": "annotate", "note": "人工复核 2 条"})
    assert r.status_code == 200, r.text
    d = r.json()
    assert d["status"] == "QUEUED" and d["from_stage"] == "annotate"
    names = [s["name"] for s in d["stages"]]
    # 起点是注释，报告不在循环里（末尾自动重出），所以不进名单
    assert names[0] == "annotate" and "report" not in names
    assert {"transfer", "adjudicate", "evaluate"} <= set(names)
    rec = repo.get_run("rr1")
    assert rec is not None and rec.status == "QUEUED"
    assert rec.current_stage == "annotate:rerun"   # worker 据此定位起点
    assert rec.error == ""                         # 正常动作不该在界面上显红字
    msgs = [str(e.get("message") or "") for e in repo.events("rr1", 1)]
    assert any("人工复核 2 条" in m for m in msgs)


def test_rerun_endpoint_rejects_bad_stage_and_busy_run(repo: SqliteRepo) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("rr2", ["s1"], cfg)
    repo.update_status("rr2", 1, "COMPLETED", "report")
    c = TestClient(app)
    assert c.post("/api/v1/runs/rr2/rerun", json={"from_stage": "annotation"}
                  ).status_code == 422
    # 报告是本机渲染，走 /report 就够，不该触发上游重算
    assert c.post("/api/v1/runs/rr2/rerun", json={"from_stage": "report"}
                  ).status_code == 422
    assert c.post("/api/v1/runs/nosuch/rerun", json={"from_stage": "annotate"}
                  ).status_code == 404
    repo.update_status("rr2", 1, "RUNNING", "annotate")
    assert c.post("/api/v1/runs/rr2/rerun", json={"from_stage": "annotate"}
                  ).status_code == 409


def test_rerun_from_checkpoint_voids_the_pending_approval(repo: SqliteRepo) -> None:
    """停在确认点时改主意：直接作废确认点重跑，而不是先「继续」再回头。"""
    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("rr3", ["s1"], cfg)
    repo.add_checkpoint("rr3", 1, "after_annotate", [])
    repo.update_status("rr3", 1, "WAITING_APPROVAL", "after_annotate")
    r = TestClient(app).post("/api/v1/runs/rr3/rerun",
                             json={"from_stage": "annotate"})
    assert r.status_code == 200, r.text
    cp = repo.checkpoint("rr3", 1, "after_annotate")
    assert cp is not None and cp["status"] == "APPROVED"   # 旧确认点作废
    rec = repo.get_run("rr3")
    assert rec is not None and rec.status == "QUEUED"


def test_worker_translates_rerun_marker_to_start_index() -> None:
    """``annotate:rerun`` → 从注释开始跑；顺带说明其它后缀都不该被误读。"""
    from cosmx_platform.services.stages import STAGE_ORDER
    from cosmx_platform.workers.worker import _rerun_start

    assert _rerun_start("annotate:rerun") == STAGE_ORDER.index("annotate")
    assert _rerun_start("q c:rerun") == -1
    assert _rerun_start("cluster:approved") == -1      # 确认点续跑走另一条分支
    assert _rerun_start("") == -1
    # 重跑起点必须在下游留下 transfer/adjudicate，否则标签改了结论没改
    i = _rerun_start("annotate:rerun")
    tail = STAGE_ORDER[i:]
    assert "transfer" in tail and "adjudicate" in tail


def test_worker_marks_annotate_current_when_queued_for_rerun() -> None:
    """流程条要显示「正在重跑注释」，而不是从头再来一遍。"""
    from cosmx_platform.services.stages import stage_states

    cfg = load_analysis_config()
    states = {s["name"]: s["state"]
              for s in stage_states(cfg, [], "QUEUED", "annotate:rerun")}
    assert states["annotate"] == "current"
    assert states["qc"] == "pending" and states["report"] == "pending"


def test_ui_offers_rerun_after_saving_review() -> None:
    """保存复核只写文件；界面必须把「重跑才生效」这步直接摆到用户面前。

    否则最常见的结局是：标签改了、报告没变，读的人以为人工复核没生效。
    """
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    assert "function offerRerun(rid" in html
    assert "from_stage:'annotate'" in html and "'/rerun'" in html
    save = html.split("async function saveOverride", 1)[1].split("function offerRerun", 1)[0]
    assert "offerRerun(rid" in save          # 保存成功后立刻弹出确认框
    assert 'onclick="offerRerun(' in html    # 「稍后再说」之后还能从面板回来
    assert "rerun" in html.split("function overrideBoxHtml", 1)[1].split("async function saveOverride", 1)[0]


def test_execute_run_starts_at_annotate_when_marked(
    repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """标记了 ``annotate:rerun`` 的任务，worker 不许把前五个阶段再跑一遍。

    这是「一键重跑」的核心承诺：只重算受影响的部分。跑错起点不会有报错，
    只会白白烧掉几小时算力，所以用假阶段把实际执行顺序钉住。
    """
    from cosmx_platform.workers import worker as w

    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("rerun_t", ["s1"], cfg)
    repo.update_status("rerun_t", 1, "QUEUED", "annotate:rerun", message="人工复核 1 条")
    ran: list[str] = []

    class FakeStage:
        optional = False

        def __init__(self, name: str) -> None:
            self.name = name

        def enabled(self, _cfg) -> bool:  # noqa: ANN001
            return True

        def execute(self, _cfg, _runner, _ctx):  # noqa: ANN001
            ran.append(self.name)
            return type("R", (), {"ok": True, "stderr": "", "stdout": "",
                                  "not_implemented": False})()

    from cosmx_platform.services.stages import STAGE_ORDER

    names = [n for n in STAGE_ORDER if n != "report"]  # report 由平台本地渲染
    monkeypatch.setattr(w, "STAGES", {n: FakeStage(n) for n in names})
    monkeypatch.setattr(w, "build_context", lambda rec: {
        "run_dir": str(tmp_path / "run"), "data_root": str(tmp_path), "remote": True})
    monkeypatch.setattr(w, "_pull_artifacts", lambda _repo, _rec: [])
    monkeypatch.setattr(w, "_organism_from_annot", lambda _rec: "human")

    rec = repo.get_run("rerun_t")
    assert rec is not None
    w.execute_run(repo, None, rec)  # 逐步确认模式：跑完注释就停在确认点

    assert ran and ran[0] == "annotate"
    assert not ({"ingest", "reader", "qc", "cluster"} & set(ran))
    after = repo.get_run("rerun_t")
    assert after is not None and after.status == "WAITING_APPROVAL"


def test_archive_zip_contains_report_without_internal_json(
    repo: SqliteRepo, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """结果 ZIP 带报告与可见产物；内部 JSON（配置/汇总）不打包下载。"""
    import io
    import zipfile

    from cosmx_platform.config import Settings

    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("zipcase", ["s1"], cfg)
    home = tmp_path / "home"
    run_dir = home / "runs" / "zipcase"
    (run_dir / "p1").mkdir(parents=True)
    (run_dir / "report_r1.html").write_text("<html>x</html>", encoding="utf-8")
    (run_dir / "config_r1.json").write_text("{}", encoding="utf-8")
    (run_dir / "p1" / "qc_summary.json").write_text("{}", encoding="utf-8")
    (run_dir / "p1" / "qc_counts.csv").write_text("a,b\n1,2\n", encoding="utf-8")
    monkeypatch.setattr(main_mod, "get_settings", lambda: Settings(home=home))

    with TestClient(app) as client:
        res = client.get("/api/v1/runs/zipcase/archive")
    assert res.status_code == 200
    assert res.headers["content-type"] == "application/zip"
    names = zipfile.ZipFile(io.BytesIO(res.content)).namelist()
    assert "zipcase/report_r1.html" in names and "zipcase/p1/qc_counts.csv" in names
    assert "zipcase/config_r1.json" not in names
    assert "zipcase/p1/qc_summary.json" not in names


def test_backfill_refreshes_sample_facts_without_adding_rows(
    repo: SqliteRepo, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A finished run updates observed facts but never inserts a sample row."""
    from cosmx_platform.config import Settings
    from cosmx_platform.services.samples_backfill import backfill_samples

    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("bf", ["s1"], cfg)
    repo.upsert_sample({"sample_id": "s1", "tissue": "kidney"})
    home = tmp_path / "home"
    p1 = home / "runs" / "bf" / "p1"
    p1.mkdir(parents=True)
    (p1 / "qc_summary.json").write_text(json.dumps({
        "n_cells_kept": 1234, "n_genes": 1000, "spatial_coords": 1234,
    }), encoding="utf-8")
    (home / "runs" / "bf" / "annot").mkdir()
    (home / "runs" / "bf" / "annot" / "annotation_summary.json").write_text(
        json.dumps({"organism": "human"}), encoding="utf-8")

    monkeypatch.setattr(main_mod, "get_settings", lambda: Settings(home=home))
    rec = repo.get_run("bf")
    assert backfill_samples(repo, rec, Settings(home=home)) == 1

    rows = {r["sample_id"]: r for r in repo.all_samples()}
    assert list(rows) == ["s1"]
    assert rows["s1"]["n_cells"] == 1234
    assert rows["s1"]["panel"] == "1K"
    assert rows["s1"]["organism"] == "human"
    assert rows["s1"]["has_positions"] == 1
    assert rows["s1"]["last_run_id"] == "bf"


def test_software_versions_exclude_web_framework(tmp_path: Path) -> None:
    from cosmx_platform.services.report import _software_versions

    run_dir = tmp_path / "r"
    (run_dir / "p1").mkdir(parents=True)
    (run_dir / "p1" / "provenance.json").write_text(json.dumps({
        "versions": {"python": "3.11.18", "scanpy": "1.11.5",
                     "anndata": "0.12.19", "fastapi": "0.165.0",
                     "jinja2": "3.1.6", "uvicorn": "0.55.0"},
    }), encoding="utf-8")
    names = [v["name"] for v in _software_versions(run_dir)]
    assert "Scanpy" in names
    assert "FastAPI" not in names and "Jinja2" not in names
    assert "Python" not in names


@pytest.fixture
def llm_home(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Redirect the UI-managed LLM config to a temp file.

    Without this, a key saved through the web UI would leak into tests that
    expect the unconfigured (rules-only) behaviour.
    """
    from cosmx_platform.services import llm
    path = tmp_path / "llm.json"
    monkeypatch.setattr(llm, "settings_path", lambda: path)
    for k in ("COSMX_LLM_BASE_URL", "COSMX_LLM_API_KEY", "COSMX_LLM_MODEL"):
        monkeypatch.delenv(k, raising=False)
    return path


def test_capabilities_reports_rules_without_key(monkeypatch, llm_home) -> None:
    from cosmx_platform.main import capabilities
    c = capabilities()
    assert c["engine"] == "rules"
    assert c["llm"]["ready"] is False
    assert "propose_change" in c["tools"]


def test_dialog_chat_falls_back_to_local_answers(monkeypatch, llm_home) -> None:
    from cosmx_platform.services import dialog
    r = dialog.chat("有哪些样本")
    assert r["engine"] in ("rules", "local")
    assert r["reply"]
    assert "COSMX_LLM" in r.get("hint", "") or "模型设置" in r.get("hint", "")


def test_dialog_chat_runs_tool_loop(monkeypatch, llm_home) -> None:
    """模型要求调用工具时，应执行工具并把结果回灌，再给出答复。"""
    from cosmx_platform.services import dialog, llm, agent_tools

    monkeypatch.setenv("COSMX_LLM_BASE_URL", "http://example.invalid/v1")
    monkeypatch.setenv("COSMX_LLM_API_KEY", "test-key")
    monkeypatch.setenv("COSMX_LLM_MODEL", "test-model")

    replies = [
        {"choices": [{"message": {"content": "", "tool_calls": [
            {"id": "call_1", "type": "function",
             "function": {"name": "list_samples", "arguments": "{}"}}]}}]},
        {"choices": [{"message": {"content": "样本库共 5 条。"}}]},
    ]
    monkeypatch.setattr(llm, "chat", lambda *a, **k: replies.pop(0))
    r = dialog.chat("有几个样本？")
    assert r["engine"] == "llm"
    assert "list_samples" in r["tools_used"]
    assert r["reply"] == "样本库共 5 条。"


def test_propose_change_rejects_unknown_intent() -> None:
    from cosmx_platform.services import agent_tools
    ctx: dict = {}
    out = agent_tools.execute("propose_change",
                              {"intent": "delete_everything", "value": 1}, ctx)
    assert '"accepted": false' in out.replace("False", "false").lower()
    assert not ctx.get("patches")


def test_propose_change_records_patch_only() -> None:
    from cosmx_platform.services import agent_tools
    ctx: dict = {}
    out = agent_tools.execute("propose_change",
                              {"intent": "set_param", "path": "cluster.resolution",
                               "value": 1.0, "reason": "簇太粗"}, ctx)
    assert "accepted" in out
    assert ctx["patches"][0]["path"] == "cluster.resolution"


def test_dialog_progress_panel_auto_refreshes() -> None:
    """右栏「任务进度」要自己跟着跑，而不是靠一个点了没反馈的刷新按钮。"""
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    assert "function dlgPollStop(" in html and "function dlgRefresh(" in html
    assert 'id="dlgRefreshBtn"' in html
    assert "dlgPollTimer=setTimeout(()=>loadDialogStatus(true),4000)" in html
    # 轮询时不重复拉表格清单（读磁盘的活不该每 4 秒干一次）
    assert "if(!quiet)wsLoadTables();" in html
    # 离开对话页要停掉定时器
    assert "if(target!=='dialog')dlgPollStop();" in html
    # 旧的无反馈刷新按钮已替换
    assert 'onclick="loadDialogRuns()">刷新' not in html


def test_adjudicate_strong_margin_and_transfer_share_really_apply(tmp_path: Path) -> None:
    """裁决的两个阈值必须是真的能被脚本接收并影响结论。

    历史问题：``strong_margin`` / ``min_transfer_share`` 只在参数面板与配置里
    存在，``script_args.yaml`` 白名单把它们丢掉，脚本也没有对应 argparse ——
    面板上是两个改了没反应的假开关。这里真跑一遍脚本，用同一份输入在两组阈值
    下比较 tier，确认它们确实起作用。
    """
    import subprocess
    import sys

    import pandas as pd

    root = Path(__file__).resolve().parents[1]
    script = root.parent / "code" / "cosmx_adjudicate.py"
    if not script.exists():
        pytest.skip("cosmx_adjudicate.py 不在仓库里")

    marker = tmp_path / "cluster_scores.csv"
    pd.DataFrame(
        {"label": ["Epithelial", "Myeloid", "T_NK"], "margin": [0.9, 0.30, 0.9]},
        index=["0", "1", "2"]).rename_axis("leiden").to_csv(marker)
    transfer = tmp_path / "transfer.csv"
    pd.DataFrame({
        "leiden": ["0", "1", "2"],
        "label": ["Fibroblast", "Fibroblast", "T_NK"],
        # 0 簇：强 marker、转移不同；1 簇：弱 marker、转移不同；2 簇：一致
        "share": [0.9, 0.9, 0.9],
        "coarse": ["Fibroblast", "Fibroblast", "T_NK"],
        "agree": [False, False, True],
        "reliable": [True, True, True],
    }).to_csv(transfer, index=False)

    def run(tag: str, extra: list[str]) -> pd.DataFrame:
        out = tmp_path / tag
        r = subprocess.run(
            [sys.executable, str(script), "--marker", str(marker),
             "--transfer", str(transfer), "--out", str(out)] + extra,
            capture_output=True, text=True, encoding="utf-8", errors="replace")
        assert r.returncode == 0, r.stderr[-800:]
        return pd.read_csv(out / "adjudication.csv").astype({"leiden": str}).set_index("leiden")

    # 默认阈值：0.5，0 簇 margin 0.9 视为强证据 → high；1 簇 margin 0.30 → conflict
    base = run("base", [])
    assert base.loc["0", "tier"] == "high"
    assert base.loc["1", "tier"] == "conflict"

    # 把强证据门槛提高到 0.95：0 簇不再算强证据，退化为 conflict
    high = run("high", ["--strong-margin", "0.95"])
    assert high.loc["0", "tier"] == "conflict"
    # 1 簇本来就低于门槛，仍是 conflict
    assert high.loc["1", "tier"] == "conflict"

    # 把转移置信下限提到 0.95：所有簇的转移都算「无信号」，不再有冲突
    strict = run("strict", ["--min-transfer-share", "0.95"])
    assert strict["tier"].tolist() == ["high", "high", "high"]
    assert not strict["note"].astype(str).str.contains("vs transfer").any()

    # 白名单必须把这些参数放行，否则 Stage.args 会把它们丢掉
    import yaml
    spec = yaml.safe_load(
        (root / "config" / "script_args.yaml").read_text(encoding="utf-8"))
    allowed = set(spec["cosmx_adjudicate.py"]["values"])
    assert {"min_margin", "strong_margin", "min_transfer_share"} <= allowed


def test_stage_quote_lists_that_stage_artifacts(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """引用「某个阶段」时要把那一步的产物名字给模型，否则它只能泛泛而谈。"""
    from cosmx_platform.services import dialog
    import cosmx_platform.config as cfgmod

    runs = tmp_path / "runs"
    (runs / "r1" / "annot").mkdir(parents=True)
    (runs / "r1" / "annot" / "cluster_scores.csv").write_text("a,b\n1,2\n",
                                                              encoding="utf-8")
    (runs / "r1" / "report_r1.html").write_text("<html>x</html>", encoding="utf-8")
    monkeypatch.setattr(cfgmod, "local_runs_dir", lambda: runs)

    txt = dialog._refs_block("r1", [{"kind": "stage", "path": "r1:annotate"}])
    assert "注释" in txt and "annot/cluster_scores.csv" in txt
    assert "read_table" in txt          # 告诉模型下一步怎么读数值

    rep = dialog._refs_block("r1", [{"kind": "stage", "path": "r1:report"}])
    assert "report_r1.html" in rep

    # 没有产物的阶段也要说清楚，而不是留一个空列表
    empty = dialog._refs_block("r1", [{"kind": "stage", "path": "r1:adjudicate"}])
    assert "还没有产物" in empty


def test_fs_files_lists_only_requested_extensions(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """marker 表的「浏览…」要能列出可选的 csv/tsv/json，且不混进其它文件。"""
    from cosmx_platform.config import get_settings
    import cosmx_platform.config as cfgmod
    import cosmx_platform.main as _main

    (tmp_path / "sub").mkdir()
    for name in ("markers.csv", "markers.tsv", "markers.json", "other.h5ad"):
        (tmp_path / name).write_text("x", encoding="utf-8")
    # 测试环境的 base.yaml 是远程模式；文件浏览只在本地模式接管路径
    monkeypatch.setattr(cfgmod, "is_remote", lambda _s=None: False)
    monkeypatch.setattr(_main, "data_root_str", lambda _s=None: str(tmp_path))
    c = TestClient(app)
    r = c.get("/api/v1/fs/files", params={"path": str(tmp_path),
                                          "ext": ".json,.csv,.tsv"})
    assert r.status_code == 200, r.text
    body = r.json()
    names = {f["name"] for f in body["files"]}
    assert names == {"markers.csv", "markers.tsv", "markers.json"}
    assert [d["name"] for d in body["dirs"]] == ["sub"]
    assert body["parent"]
    # 目录不存在要 404，而不是返回空列表让人以为「没有文件」
    assert c.get("/api/v1/fs/files", params={"path": str(tmp_path / "nope")}
                 ).status_code == 404


def test_schema_placeholder_has_english_source() -> None:
    """参数面板的输入框灰字提示必须能跟着界面语言走。

    属性翻译（applyAttrs）对 innerHTML 动态生成的节点时序不可靠——英文界面
    出现过「自定义 marker 表」输入框仍是中文「可留空…」的问题。这里要求
    schema 显式给出 ``placeholder_en``，界面按语言直接取，不依赖翻译遍历。
    """
    import yaml

    root = Path(__file__).resolve().parents[1]
    schema = yaml.safe_load(
        (root / "config" / "param_schema.yaml").read_text(encoding="utf-8"))
    for sec, body in schema.items():
        for p in (body or {}).get("params") or []:
            if not p.get("placeholder"):
                continue
            assert p.get("placeholder_en"), f"{sec}.{p.get('key')} 缺 placeholder_en"

    html = (root / "src" / "cosmx_platform" / "static" / "app.html"
            ).read_text(encoding="utf-8")
    assert "function schemaPlaceholder(" in html
    assert "function refreshSchemaPlaceholders(" in html
    # 渲染时按语言取，渲染后与切语言时各再算一次
    assert "placeholder=\"${esc(schemaPlaceholder(p))}\"" in html
    assert "refreshSchemaPlaceholders();" in html
    assert "T(p.placeholder||'', p.placeholder_en||p.placeholder||'')" in html


def test_de_between_figures_use_small_multiples_and_dumbbell() -> None:
    """pseudobulk 的两张图是「按类型分块的小多图 + 哑铃图」。

    原来把所有「类型 × 基因」堆进一张热图：9 个类型 × 每类型 20 个基因 =
    上百行，标签糊成一条灰带；点图则是 4 个几乎空白的小面板、每个面板两个点。
    这里守住新结构，避免以后又被改回去。
    """
    src = (Path(__file__).resolve().parents[1] / "remote_scripts"
           / "de_between.py").read_text(encoding="utf-8")
    # 每个类型只保留一个比较，面板数有上限
    assert "per_type" in src and "panels = [v[1]" in src
    assert "[:9]" in src
    # 共享一条色标，列名只在最底一行
    assert "fig.colorbar(im, cax=cax)" in src
    assert "tick_params(labelbottom=False)" in src
    # 哑铃图：两端点 + 连线 + 行末 logFC
    assert "solid_capstyle=\"round\"" in src or "solid_capstyle='round'" in src
    assert "logFC at right" in src
    # 只有 2 个样本时必须标注「行内 z 恒为 ±1」，否则会被读成效应很大
    assert "2 samples: every row is" in src
    # 改造绘图时曾把下游 summary 要用的 cond_list 一起删掉
    assert "cond_list = list(conds)" in src


def test_protein_export_is_not_an_rna_sample(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """蛋白导出不能被 RNA 扫描当成样本，RNA 导出也不该被蛋白页收走。

    CosMx 最小的 RNA panel 是 1000 基因，蛋白 panel 最多几十列——用表头列数
    区分是最稳的判据（文件名各版本差异太大）。
    """
    import gzip

    from cosmx_platform.services import ingest_catalog
    from cosmx_platform.main import app

    # 蛋白目录：71 列（64 抗体 + 2 同型 + 5 通道）
    pdir = tmp_path / "S1_protein"
    pdir.mkdir()
    cols = ["fov", "cell_ID"] + [f"AB{i}" for i in range(69)]
    with gzip.open(pdir / "S1_proteinExpr_file.csv.gz", "wt",
                   encoding="utf-8") as f:
        f.write(",".join(cols) + "\n")
        f.write(",".join(["1", "1"] + ["1.0"] * 69) + "\n")

    rec = ingest_catalog.describe_folder(pdir, str(tmp_path))
    # n_analytes 沿用 RNA 那一套「总列数 − 3 个键列」的口径（71 − 3 = 68），
    # 蛋白页自己用 classify_markers 算精确的 69；这里只用来判断「是不是蛋白」
    assert rec["kind"] == "protein" and rec["n_analytes"] == 68

    # RNA 目录：1000 基因
    rdir = tmp_path / "S2_rna"
    rdir.mkdir()
    rcols = ["fov", "cell_ID", "cell"] + [f"G{i}" for i in range(1000)]
    with gzip.open(rdir / "S2_exprMat_file.csv.gz", "wt",
                   encoding="utf-8") as f:
        f.write(",".join(rcols) + "\n")
    rrec = ingest_catalog.describe_folder(rdir, str(tmp_path))
    assert rrec["kind"] == "rna"

    # 扫描接口要把蛋白目录单独列出，不混进 RNA 候选。
    # 测试环境的 base.yaml 是远程模式，这里强制走本地分支。
    import cosmx_platform.services.ingest_catalog as _ing
    monkeypatch.setattr(_ing, "_remote_config", lambda _s=None: {"remote_mode": False})
    c = TestClient(app)
    r = c.post("/api/v1/datasets/scan", json={"path": str(tmp_path)})
    assert r.status_code == 200
    body = r.json()
    assert [x["sample_id"] for x in body.get("protein", [])] == ["S1_protein"]
    assert "S1_protein" not in [x["sample_id"] for x in body["samples"]]
    assert "蛋白导出" in body.get("protein_hint", "")


def test_protein_ui_matches_rna_workbench_patterns() -> None:
    """蛋白页的样本表、任务列表、弹窗主题要与 RNA 工作台同一套形态。"""
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    # 样本表补齐列
    assert "${T('组织','Tissue')}" in html and "${T('物种','Organism')}" in html
    assert "n_cells?Number(s.n_cells).toLocaleString()" in html
    # 任务列表是卡片行，不是表格
    assert "${esc(j.label||j.sample||'')} <span class=\"badge b-gray\">" in html
    assert "font-size:11px;color:var(--muted);margin-top:2px" in html
    # 蛋白弹窗有自己的主题色，且关闭时会清掉（否则 RNA 弹窗继承）
    assert "#confirmModal.theme-protein .btn.primary" in html
    assert "m.classList.remove('theme-protein')" in html
    assert "function protConfirmHtml(" in html and "protConfirmHtml(T('开始蛋白分析？'" in html
    # 蛋白没有 revision：改参数重跑 = 新 job，靠「照此参数重跑」把参数搬回第 2 段
    assert "function protRerun(" in html and "function protApplyParams(" in html
    assert "T('照此重跑','Re-run')" in html
    # 输入逻辑与 RNA 一致：一个数据源（扫描/直接使用）+ 上传 ZIP + 候选列表，
    # 不再是三个并列的「方式」；扫描目录必须由用户指定，不能默认扫数据根
    assert 'id="protScanRoot"' in html and 'id="protFoldList"' in html
    assert "function protScan(" in html
    assert "方式一" not in html and "Option 1: auto-scan" not in html
    assert 'id="protManualPath"' not in html
    # 蛋白没有 revision：改参数重跑 = 新 job，靠「照此参数重跑」把参数搬回第 2 段
    assert "function protRerun(" in html and "function protApplyParams(" in html
    assert "T('照此重跑','Re-run')" in html
    # 输入逻辑与 RNA 一致：一个数据源（扫描/直接使用）+ 上传 ZIP + 候选列表，
    # 不再是三个并列的「方式」；扫描目录必须由用户指定，不能默认扫数据根
    assert 'id="protScanRoot"' in html and 'id="protFoldList"' in html
    assert "function protScan(" in html
    assert "方式一" not in html and "Option 1: auto-scan" not in html
    assert 'id="protManualPath"' not in html


def test_protein_modules_do_not_touch_rna() -> None:
    """蛋白页与蛋白任务里不得出现 RNA 结果依赖（联合分析另开页面）。"""
    from cosmx_platform.services import protein_jobs as pj

    for mid, spec in pj.MODULES.items():
        assert spec.get("reads") == "protein", mid
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    i0 = html.index('// ---------- 蛋白分析（独立视图')
    i1 = html.index('async function boot(){')
    seg = html[i0:i1]
    # 蛋白区的代码里不出现读 RNA 产物的接口
    for bad in ("/runs/'", "/workspace/", "adata_p1", "/reports/"):
        assert bad not in seg, bad
    # 分割质量核查归「扩展分析」：standalone 声明 → 不进本次提交的勾选项，
    # 也不再默认勾选（它不产出下游依赖，按需单跑才能换阈值复跑）。
    assert pj.MODULES["seg_qc"]["standalone"] is True
    assert not pj.MODULES["seg_qc"].get("default_on")
    # 从第 3 段挪走的东西必须在界面上留出去向，不能静默消失
    assert "在 ⑤ 扩展分析里" in html and "live in ⑤ Extra analyses" in html
    # 扩展模块走第 5 段的卡片区，且独立模块不进提交换选
    assert 'id="protFoldModules"' in html and 'id="protModCards"' in html
    assert "function loadProtModuleCards(" in html and "function protRunModule(" in html
    assert "!(m.extra&&m.standalone)&&" in html
    assert "PROT_MODULES.filter(m=>!m.standalone)" in html
    assert "m.extra&&m.standalone" in html
    # 段落顺序要和 RNA 一致：任务与结果（4）在扩展分析（5）之前
    assert html.index('id="protFoldResult"') < html.index('id="protFoldModules"')
    # 模块清单接口必须整份透传声明（default_on/standalone 丢了会导致默认不勾）
    assert '{k: v for k, v in spec.items() if k != "script"}' in \
        (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
         / "main.py").read_text(encoding="utf-8")


def test_stage_scripts_all_exist_on_disk() -> None:
    """每个阶段的脚本必须真的找得到。

    历史上 segmentation 登记成 ``cosmx_segmentation.py``，而磁盘上是
    ``_remote_cosmx_segmentation.py``：阶段直接失败、被当成「可选支线跳过」，
    表现就是「分割核查永远没有结果」，却没有任何报错提示。
    """
    from cosmx_platform.config import analysis_config, get_settings
    from cosmx_platform.services.stages import STAGES

    a = analysis_config(get_settings())
    # code_root 为空 = 还没有本机 profile（安装包刚解压、没跑 launcher config）。
    # 这时 Path("") 是当前工作目录（也就是 platform/），会拿 platform/code 去比，
    # 结果是 12 个阶段脚本全部「缺失」——那不是缺文件，是配置还没生成。
    if a.get("remote_mode"):
        pytest.skip("远程模式：阶段脚本在分析服务器上执行，本机不落脚本（由上传流程保证同步）")
    code_root = str(a.get("code_root") or "").strip()
    if not code_root:
        pytest.skip("code_root 未配置（尚未生成本机 profile），无法校验脚本是否就位")
    root = Path(code_root)
    if not root.is_dir():
        pytest.skip("code_root 不在本机（远程模式），无法校验脚本是否就位")
    subs = a.get("code_subdir") or ["code"]
    subs = [subs] if isinstance(subs, str) else list(subs)
    missing = [f"{n}:{st.script}" for n, st in STAGES.items()
               if not any((root / s / st.script).exists() for s in subs)]
    assert missing == [], missing


def test_report_falls_back_to_the_other_language(
        repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """只有英文版报告时，中文界面也要能打开，而不是「报告未生成」。

    报告语言跟随提交时的界面语言：在英文界面提交的 revision 只产出
    ``report_r2_en.html``，回到中文界面点「打开报告」会 404。
    """
    home = tmp_path / "home"
    rec = repo.create_run("rep_lang", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    base = home / "runs" / rec.run_id
    base.mkdir(parents=True)
    (base / f"report_r{rec.revision}_en.html").write_text(
        "<html><body>english report</body></html>", encoding="utf-8")
    monkeypatch.setattr(main_mod, "run_dir", lambda rid, _s=None: base)
    c = TestClient(app)
    r = c.get("/api/v1/reports/rep_lang")
    assert r.status_code == 200 and "english report" in r.text
    # 旧 revision 只要文件在也能取到，取不到就明确 404
    assert c.get("/api/v1/reports/rep_lang?revision=99").status_code == 404


def test_revise_ignores_report_only_sections(repo: SqliteRepo) -> None:
    """只改主题/资源这类「不影响算出来什么」的项，不该从 ingest 重跑。"""
    from cosmx_platform.services.revise import infer_anchor, SECTION_STAGE

    assert SECTION_STAGE["theme"] == "report"
    assert SECTION_STAGE["resources"] == "report"
    assert infer_anchor([{"path": "theme", "old": "a", "new": "b"}]) == "report"
    assert infer_anchor([{"path": "resources.cpu", "old": 1, "new": 2}]) == "report"
    # 真正影响结果的参数仍然按最早阶段走
    assert infer_anchor([{"path": "cluster.resolution", "old": .8, "new": 1.2}]) == "cluster"


def test_stage_plan_follows_configuration() -> None:
    """流程条必须按任务配置给阶段，而不是固定 13 步。"""
    from cosmx_platform.services.stages import plan_stages, stage_states
    cfg = load_analysis_config()
    plan = plan_stages(cfg)
    assert "integration" not in plan and "segmentation" not in plan
    assert plan[-1] == "report" and "qc" in plan

    cfg.integration.enabled = True
    cfg.integration.dataset_ids = ["a", "b"]
    cfg.spatial_neighborhood["enabled"] = True
    cfg.segmentation.mode = "verify"
    plan2 = plan_stages(cfg)
    for name in ("integration", "segmentation"):
        assert name in plan2
    # 整合模式没有逐样本聚类；空间邻域可以做（后端按样本分组建图）
    assert "cluster" not in plan2
    assert "spatial_neighborhood" in plan2

    # 被跳过的支线即使任务完成也要标灰，不能算成已完成
    events = [{"stage": "qc", "status": "RUNNING"},
              {"stage": "transfer:skipped", "status": "RUNNING"},
              {"stage": "report", "status": "COMPLETED"}]
    states = {s["name"]: s["state"] for s in stage_states(cfg, events, "COMPLETED", "report")}
    assert states["transfer"] == "skipped"
    assert states["qc"] == "done"
    # 停在确认点时，刚跑完的那个阶段要标为当前
    waiting = {s["name"]: s["state"]
               for s in stage_states(cfg, events, "WAITING_APPROVAL", "after_qc")}
    assert waiting["qc"] == "current"


def test_stage_states_clears_failed_after_rerun_in_same_revision() -> None:
    """失败后在同一 revision 续跑成功，阶段不能一直标红（WTx 演示任务实测）。"""
    from cosmx_platform.services.stages import stage_states

    cfg = load_analysis_config()
    events = [
        {"stage": "cluster", "status": "RUNNING"},
        {"stage": "cluster", "status": "FAILED"},
        {"stage": "cluster:rerun", "status": "QUEUED"},
        {"stage": "cluster", "status": "RUNNING"},
        {"stage": "annotate", "status": "RUNNING"},
        {"stage": "annotate", "status": "FAILED"},
        {"stage": "annotate:rerun", "status": "QUEUED"},
        {"stage": "annotate", "status": "RUNNING"},
        {"stage": "report", "status": "COMPLETED"},
    ]
    states = {s["name"]: s["state"]
              for s in stage_states(cfg, events, "COMPLETED", "report")}
    assert states["cluster"] == "done" and states["annotate"] == "done"
    # 真失败（没有后续重试）仍要标红
    bad = {s["name"]: s["state"] for s in stage_states(
        cfg, [{"stage": "cluster", "status": "FAILED"}], "FAILED", "cluster")}
    assert bad["cluster"] == "failed"


def test_stage_states_marks_inherited_stages(repo: SqliteRepo) -> None:
    """修订从 cluster 起跑：ingest/reader/segmentation/qc 标「沿用」而非「待运行」。

    否则用户看到一条几乎全灰的流水线，会以为平台把前面的步骤跳过了。
    """
    from cosmx_platform.services.stages import stage_states

    cfg = load_analysis_config()
    cfg.segmentation.mode = "verify"     # 让分割阶段进入流程条，才能验证 4 段都沿用
    # 创建 revision 时写的续跑标记（qc:approved = 从 cluster 开始）
    events = [{"stage": "qc:approved", "status": "QUEUED"},
              {"stage": "cluster", "status": "RUNNING"}]
    states = {s["name"]: s["state"]
              for s in stage_states(cfg, events, "RUNNING", "cluster")}
    for name in ("ingest", "reader", "segmentation", "qc"):
        assert states[name] == "reused", name
    assert states["cluster"] == "current"
    assert states["report"] == "pending"

    # 从头跑（没有续跑标记）时不能有任何「沿用」
    fresh = {s["name"]: s["state"]
             for s in stage_states(cfg, [{"stage": "qc", "status": "RUNNING"}],
                                   "RUNNING", "qc")}
    assert "reused" not in fresh.values()

    # 实际建一个只跑 report 的 revision，串一遍真实事件
    repo.create_run("inh1", ["s1"], load_analysis_config().model_dump(mode="json"))
    repo.update_status("inh1", 1, "COMPLETED", "report")
    from cosmx_platform.services.revise import create_revision

    create_revision(repo, "inh1", {"output_format": "html+zip"})
    rec = repo.get_run("inh1", 2)
    assert rec is not None
    rows = repo.events("inh1", 2) if hasattr(repo, "events") else []
    states2 = {s["name"]: s["state"]
               for s in stage_states(rec.config, rows, rec.status, rec.current_stage)}
    assert states2["ingest"] == "reused" and states2["report"] != "reused"


def test_llm_settings_roundtrip_masks_key(llm_home: Path) -> None:
    """网页保存的配置应立即生效，且接口只返回密钥掩码。"""
    c = TestClient(app)
    r = c.put("/api/v1/llm/settings", json={
        "base_url": "https://api.deepseek.com/v1/", "model": "deepseek-chat",
        "api_key": "sk-abcdefghijklmn", "temperature": 0.3, "timeout": 30})
    assert r.status_code == 200
    body = r.json()
    assert body["ready"] is True
    assert body["base_url"] == "https://api.deepseek.com/v1"  # 末尾斜杠被裁掉
    assert body["key_hint"] == "sk-a…klmn"
    assert "sk-abcdefghijklmn" not in json.dumps(body, ensure_ascii=False)
    assert body["source"] == "saved"
    assert llm_home.exists()

    # 读回：仍然是掩码，明文密钥不落响应
    g = c.get("/api/v1/llm/settings").json()
    assert g["has_key"] is True and g["key_hint"] == "sk-a…klmn"

    # 留空 api_key = 保留原密钥，只改模型
    r2 = c.put("/api/v1/llm/settings", json={"model": "deepseek-reasoner"}).json()
    assert r2["has_key"] is True and r2["model"] == "deepseek-reasoner"
    assert r2["temperature"] == 0.3

    # capabilities 无需重启即切换为 llm
    assert c.get("/api/v1/capabilities").json()["engine"] == "llm"

    # clear_key 显式清空密钥
    r3 = c.put("/api/v1/llm/settings", json={"clear_key": True}).json()
    assert r3["has_key"] is False and r3["ready"] is False

    # 删除配置后回落 rules
    d = c.delete("/api/v1/llm/settings").json()
    assert d["removed"] is True
    assert c.get("/api/v1/capabilities").json()["engine"] == "rules"


def test_llm_settings_validates_input(llm_home: Path) -> None:
    c = TestClient(app)
    assert c.put("/api/v1/llm/settings",
                 json={"base_url": "api.deepseek.com/v1", "model": "m"}).status_code == 400
    assert c.put("/api/v1/llm/settings",
                 json={"base_url": "https://x/v1", "model": ""}).status_code == 400
    assert c.put("/api/v1/llm/settings",
                 json={"base_url": "https://x/v1", "model": "m",
                       "temperature": 9}).status_code == 400
    assert c.put("/api/v1/llm/settings",
                 json={"base_url": "https://x/v1", "model": "m",
                       "timeout": 1}).status_code == 400
    assert not llm_home.exists()  # 校验失败不落盘


def test_llm_test_endpoint(llm_home: Path, monkeypatch) -> None:
    """测试接口：缺 key 报 not ok，成功时返回延迟与模型名；两种情况都不抛 500。"""
    from cosmx_platform.services import llm
    c = TestClient(app)
    no_key = c.post("/api/v1/llm/test", json={
        "base_url": "https://api.deepseek.com/v1", "model": "deepseek-chat"}).json()
    assert no_key["ok"] is False and "Key" in no_key["error"]

    monkeypatch.setattr(llm, "chat", lambda *a, **k: {
        "model": "deepseek-chat", "choices": [{"message": {"content": "可用"}}]})
    ok = c.post("/api/v1/llm/test", json={
        "base_url": "https://api.deepseek.com/v1", "model": "deepseek-chat",
        "api_key": "sk-test-1234567890"}).json()
    assert ok["ok"] is True and ok["reply"] == "可用" and ok["model"] == "deepseek-chat"
    assert not llm_home.exists()  # 测试不写配置


# ---- 独立分析模块 ----

def test_modules_catalog_has_core_modules() -> None:
    """目录至少覆盖 FOV、基因、分割三类，且参数声明完整（前端据此渲染）。"""
    from cosmx_platform.services import modules
    cat = {m["id"]: m for m in modules.catalog()}
    assert {"fov_stitch", "lowdepth", "gene_expr", "seg_view"} <= set(cat)
    assert {"FOV", "基因", "分割"} <= {m["category"] for m in cat.values()}
    for mid, m in cat.items():
        assert m["label"] and m["desc"]
        assert modules.MODULES[mid]["script"].endswith(".py")
        for p in m["params"]:
            assert {"key", "label", "type", "default"} <= set(p)


def test_module_args_only_forward_declared_params() -> None:
    """未声明的参数不能透传给脚本，否则用户乱填会把命令行打挂。"""
    from cosmx_platform.services import modules
    spec = modules.MODULES["gene_expr"]
    ctx = {"h5ad": "/r/h5ad", "adj": "/r/adj.csv"}
    args = modules._build_args("gene_expr", spec, ctx,
                               {"genes": "ACE", "max_cells": 500, "evil": "--rm"}, "/o")
    assert "--genes" in args and "ACE" in args
    assert "--max-cells" in args and "500" in args
    assert "evil" not in " ".join(args)


def test_module_run_rejects_unknown_module(repo: SqliteRepo, monkeypatch) -> None:
    from cosmx_platform.services import modules
    monkeypatch.setattr(modules, "_repo", lambda: repo)
    with pytest.raises(ValueError):
        modules.start("not_a_module", "run_x", {})


def test_module_requires_existing_run(repo: SqliteRepo, monkeypatch) -> None:
    from cosmx_platform.services import modules
    monkeypatch.setattr(modules, "_repo", lambda: repo)
    with pytest.raises(ValueError):
        modules.start("gene_expr", "missing_run", {})


def test_fov_detail_forwards_selected_fov() -> None:
    """单视野细查要真的把 --fov 传下去，并且沿用 --dir（只依赖原始数据）。"""
    from cosmx_platform.services import modules
    spec = modules.MODULES["fov_detail"]
    args = modules._build_args("fov_detail", spec, {"dataset_path": "/data/raw"},
                               {"fov": "14,15", "top": "3"}, "/o")
    assert "--dir" in args and "/data/raw" in args
    assert "--fov" in args and "14,15" in args
    assert "--top" in args and "3" in args


def test_seg_view_source_becomes_dir_flag(tmp_path) -> None:
    """图像来源要换成 --dir，不能作为 --source 透传（脚本没有这个参数）。

    0.1.5 起提交前会校验目录：不存在/没图都当场说明白，不再把空目录丢给脚本。
    """
    from cosmx_platform.services import modules
    spec = modules.MODULES["seg_view"]
    img_dir = tmp_path / "gastric_F011"
    img_dir.mkdir()
    (img_dir / "x_F011_Z004.TIF").write_bytes(b"fake")
    args = modules._build_args("seg_view", spec, {"dataset_path": str(tmp_path / "x")},
                               {"source": str(img_dir), "max_size": "1200"}, "/o")
    assert args[:2] == ["--dir", str(img_dir)]
    assert "--source" not in args
    assert "--max-size" in args and "1200" in args

    # 不选来源时退回当前任务的数据目录（该目录存在且有图）
    args2 = modules._build_args("seg_view", spec, {"dataset_path": str(img_dir)}, {}, "/o")
    assert "--dir" in args2 and str(img_dir) in args2


def test_seg_view_rejects_missing_image_dir(tmp_path) -> None:
    """手填的路径不存在时要报「目录不存在」，而不是让脚本 FileNotFoundError。"""
    from cosmx_platform.services import modules
    spec = modules.MODULES["seg_view"]
    with pytest.raises(ValueError, match="不存在"):
        modules._build_args("seg_view", spec, {"dataset_path": str(tmp_path)},
                            {"source": str(tmp_path / "nope")}, "/o")
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(ValueError, match="没有 tif"):
        modules._build_args("seg_view", spec, {"dataset_path": str(tmp_path)},
                            {"source": str(empty)}, "/o")


def test_image_set_file_rules() -> None:
    """上传文件名要挡住路径穿越与非图像，并正确识别标签图。"""
    from cosmx_platform.services import images
    with pytest.raises(ValueError):
        images._safe_name("notes.txt")
    with pytest.raises(ValueError):
        images._safe_name("../")
    assert images._safe_name("C:\\tmp\\CellLabels_F011.tif") == "CellLabels_F011.tif"
    assert images._role("CellLabels_F011.tif") == "mask"
    assert images._role("20221003_F011_Z004.TIF") == "image"
    assert images._role("CompartmentLabels_F011.tif") == "ignore"
    assert images._fov_no("CellLabels_F011.tif") == 11
    assert images._fov_no("FOV_7_morph.png") == 7


def test_list_fovs_reads_qc_table(tmp_path, monkeypatch) -> None:
    """视野下拉的候选来自已同步的 qc/fov_qc.csv；低深度占比要换算成百分数。"""
    from types import SimpleNamespace

    from cosmx_platform.services import modules
    qc = tmp_path / "runs" / "r1" / "qc"
    qc.mkdir(parents=True)
    (qc / "fov_qc.csv").write_text(
        "fov,n_cells,low_frac,med_counts\n2,90,0.1,30\n1,100,0.25,10\n", encoding="utf-8")
    monkeypatch.setattr(modules, "get_settings", lambda: SimpleNamespace(home=tmp_path))

    out = modules.list_fovs("r1")
    assert [f["fov"] for f in out["fovs"]] == [1, 2]
    assert out["fovs"][0]["low_frac"] == 25.0
    assert modules.list_fovs("")["fovs"] == []
    assert modules.list_fovs("no_such_run")["fovs"] == []


def test_infer_organism_and_tissue() -> None:
    """物种优先看目录名；目录名没线索时用基因符号大小写（人=全大写，鼠=首字母大写）。"""
    from cosmx_platform.services.ingest_catalog import (
        _upper_ratio, infer_organism, infer_tissue)

    assert infer_organism("mouse_colon_cosmx", 0.0) == "mouse"
    assert infer_organism("Human_lung_01", 1.0) == "human"
    # 目录名无关键词时靠基因大小写判定
    assert infer_organism("kidney_tumor6", 1.0) == "human"
    assert infer_organism("kidney_tumor6", 0.02) == "mouse"
    # 两侧都不确定就留空，交给人工填
    assert infer_organism("unknown_set", 0.5) == ""
    assert infer_tissue("gastric_full") == "stomach"
    assert infer_tissue("kidney_tumor14") == "kidney"
    assert infer_tissue("sample_01") == ""
    # 少于 50 个基因符号不判物种，避免小 panel 误判
    assert _upper_ratio(["ACTB", "ACTG1"]) is None


def test_datasets_unavailable_without_expr(repo: SqliteRepo, monkeypatch) -> None:
    """注册表里缺表达矩阵的样本既不算「可用」，也不能被勾选提交。"""
    from types import SimpleNamespace

    from cosmx_platform.services import catalog

    repo.upsert_sample({"sample_id": "good", "tissue": "kidney", "organism": "human",
                        "has_expr": 1, "has_metadata": 1, "has_positions": 1})
    repo.upsert_sample({"sample_id": "no_files", "has_expr": 0, "has_metadata": 0,
                        "has_positions": 0, "source": "legacy"})
    (repo.db_path.parent / "base.yaml").write_text(
        "analysis: {remote_mode: false}\n", encoding="utf-8")
    # 本地模式要求目录真的在：否则「勾得上、跑不动」
    (repo.db_path.parent / "data" / "raw" / "good").mkdir(parents=True)
    monkeypatch.setattr(catalog, "SqliteRepo", lambda _p: repo)
    monkeypatch.setattr(catalog, "get_settings",
                        lambda: SimpleNamespace(home=repo.db_path.parent,
                                                config_dir=repo.db_path.parent))

    rows = {d["id"]: d for d in catalog.list_datasets()}
    assert rows["good"]["available"] is True and rows["good"]["missing"] == []
    assert rows["good"]["on_disk"] is True
    assert rows["no_files"]["available"] is False
    # 缺三类文件；目录本身也不在，所以额外多一条「数据目录」
    assert {"exprMat", "metadata", "fov_positions"} <= set(rows["no_files"]["missing"])
    assert "数据目录" in rows["no_files"]["missing"]


def _sample_env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
                repo: SqliteRepo, samples: list[str]) -> Path:
    """造一个「本地模式 + 数据根下有样本目录」的环境，返回数据根。"""
    from types import SimpleNamespace

    from cosmx_platform.services import catalog

    home = tmp_path / "home"
    (home / "data" / "raw").mkdir(parents=True, exist_ok=True)
    (home / "base.yaml").write_text("analysis: {remote_mode: false}\n", encoding="utf-8")
    root = home / "data" / "raw"
    for sid in samples:
        d = root / sid
        d.mkdir(parents=True, exist_ok=True)
        (d / "exprMat_file.csv").write_text("fov,cell,x,y\n1,1,0,0\n", encoding="utf-8")
        (d / "metadata_file.csv").write_text("fov,cell\n1,1\n", encoding="utf-8")
    settings = SimpleNamespace(home=home, config_dir=home)
    monkeypatch.setattr(catalog, "get_settings", lambda: settings)
    monkeypatch.setattr(catalog, "SqliteRepo", lambda _p: repo)
    monkeypatch.setattr(main_mod, "get_settings", lambda: settings)
    return root


def test_sample_delete_keeps_files_by_default(tmp_path: Path,
                                              repo: SqliteRepo,
                                              monkeypatch: pytest.MonkeyPatch) -> None:
    """默认只注销记录：扫描来的目录可能在共享盘上，删记录不该动它。"""
    root = _sample_env(tmp_path, monkeypatch, repo, ["s1"])
    repo.upsert_sample({"sample_id": "s1", "has_expr": 1, "has_metadata": 1})
    c = TestClient(app)

    prev = c.get("/api/v1/datasets/s1/delete-preview").json()
    assert prev["on_disk"] is True
    assert prev["n_files"] == 2 and prev["bytes"] > 0
    # 目录就在数据根下，才允许「连目录一起删」
    assert prev["purge_files"] is True
    assert prev["n_runs"] == 0

    r = c.delete("/api/v1/datasets/s1")
    assert r.status_code == 200 and r.json()["purged"] is False
    assert not [s for s in repo.all_samples() if s["sample_id"] == "s1"]
    assert (root / "s1" / "exprMat_file.csv").is_file()
    assert c.get("/api/v1/datasets/s1/delete-preview").status_code == 404


def test_sample_delete_moves_dir_to_trash_with_confirm(tmp_path: Path,
                                                       repo: SqliteRepo,
                                                       monkeypatch: pytest.MonkeyPatch) -> None:
    """要删文件必须有 confirm，且先进回收站——误点一次不该是终局。"""
    root = _sample_env(tmp_path, monkeypatch, repo, ["s2"])
    repo.upsert_sample({"sample_id": "s2", "has_expr": 1, "has_metadata": 1})
    c = TestClient(app)

    r = c.delete("/api/v1/datasets/s2", params={"purge_files": "true"})
    assert r.status_code == 400 and "confirm" in r.text
    assert (root / "s2").is_dir()          # 拒绝之后什么都没发生

    ok = c.delete("/api/v1/datasets/s2", params={"purge_files": "true", "confirm": "s2"})
    assert ok.status_code == 200
    body = ok.json()
    assert body["purged"] is True and body["n_files"] == 2
    assert not (root / "s2").exists()
    assert Path(body["trash"]).is_dir()
    assert Path(body["trash"]).parent.name == ".trash_samples"


def test_sample_delete_refuses_files_outside_data_root(tmp_path: Path,
                                                       repo: SqliteRepo,
                                                       monkeypatch: pytest.MonkeyPatch) -> None:
    """共享盘上的样本只能注销，不能从平台里删文件。"""
    root = _sample_env(tmp_path, monkeypatch, repo, [])
    outside = tmp_path / "shared" / "s3"
    outside.mkdir(parents=True)
    (outside / "exprMat_file.csv").write_text("x\n", encoding="utf-8")
    repo.upsert_sample({"sample_id": "s3", "data_root": str(outside.parent),
                        "has_expr": 1, "has_metadata": 1})
    c = TestClient(app)

    prev = c.get("/api/v1/datasets/s3/delete-preview").json()
    assert prev["purge_files"] is False
    r = c.delete("/api/v1/datasets/s3",
                 params={"purge_files": "true", "confirm": "s3"})
    assert r.status_code == 400 and "数据根" in r.text
    assert (outside / "exprMat_file.csv").is_file()
    assert (root).is_dir()


def test_batch_sample_delete_needs_matching_confirm(tmp_path: Path,
                                                    repo: SqliteRepo,
                                                    monkeypatch: pytest.MonkeyPatch) -> None:
    """批量注销必须回填与所选完全一致的 id 串，少一格就报错。"""
    _sample_env(tmp_path, monkeypatch, repo, ["a", "b", "c"])
    for sid in ("a", "b", "c"):
        repo.upsert_sample({"sample_id": sid, "has_expr": 1, "has_metadata": 1})
    repo.create_run("r_a", ["a", "b"], load_analysis_config().model_dump(mode="json"))
    c = TestClient(app)

    bad = c.post("/api/v1/datasets/delete", json={"sample_ids": ["a", "b"],
                                                  "confirm": "a"})
    assert bad.status_code == 400
    ok = c.post("/api/v1/datasets/delete", json={"sample_ids": ["a", "b"],
                                                 "confirm": "a,b"})
    assert ok.status_code == 200
    body = ok.json()
    assert body["n"] == 2 and body["deleted"] == ["a", "b"]
    # 被任务用过的样本要报出来，别让用户以为删了就彻底没痕迹
    assert body["referenced_by"]["a"] == ["r_a"]
    assert [s["sample_id"] for s in repo.all_samples()] == ["c"]



def test_files_detail_and_download_headers(tmp_path: Path,
                                            monkeypatch: pytest.MonkeyPatch) -> None:
    """产物接口要能给出大小、强制下载，并能整包打 ZIP。

    浏览器的默认行为是把 CSV 当文本内联打开、把 PNG 当页面显示，
    所以 ``download=1`` 必须真的带 attachment 头，否则用户拿到的是
    「打开」而不是「保存」，批量取产物时很碍事。
    """
    from cosmx_platform import main as main_mod

    home = tmp_path
    run_dir = home / "runs" / "rr"
    (run_dir / "qc").mkdir(parents=True)
    (run_dir / "p1").mkdir(parents=True)
    (run_dir / "qc" / "fov_qc.csv").write_text("fov,n_cells\n1,10\n", encoding="utf-8")
    (run_dir / "p1" / "qc_summary.json").write_text("{}", encoding="utf-8")
    (run_dir / "big.tif").write_bytes(b"x" * 2048)
    monkeypatch.setattr(main_mod, "get_settings",
                        lambda: type("S", (), {"home": home})())
    c = TestClient(app)

    plain = c.get("/api/v1/runs/rr/files").json()
    assert "qc/fov_qc.csv" in plain and all(isinstance(x, str) for x in plain)
    assert "p1/qc_summary.json" not in plain  # 内部 JSON 不列给网页

    rows = {r["name"]: r for r in c.get("/api/v1/runs/rr/files?detail=1").json()}
    assert rows["qc/fov_qc.csv"]["kind"] == "csv"
    assert rows["qc/fov_qc.csv"]["size"] > 0
    assert "p1/qc_summary.json" not in rows

    inline = c.get("/api/v1/artifact/rr/qc/fov_qc.csv")
    assert inline.headers.get("content-disposition") is None
    forced = c.get("/api/v1/artifact/rr/qc/fov_qc.csv?download=1")
    assert "attachment" in forced.headers["content-disposition"]
    # 内部 JSON 不能通过 artifact 接口直接下载/展示
    assert c.get("/api/v1/artifact/rr/p1/qc_summary.json").status_code == 404
    assert c.get("/api/v1/artifact/rr/p1/qc_summary.json?download=1").status_code == 404

    archive = c.get("/api/v1/runs/rr/archive")
    assert archive.status_code == 200
    import io
    import zipfile
    names = zipfile.ZipFile(io.BytesIO(archive.content)).namelist()
    assert "rr/qc/fov_qc.csv" in names
    assert "rr/p1/qc_summary.json" not in names
    # 大二进制不进包：h5ad/tif 动辄几个 GB，打包只会让下载失败
    assert "rr/big.tif" not in names


def test_files_detail_and_download_headers(tmp_path: Path,
                                            monkeypatch: pytest.MonkeyPatch) -> None:
    """产物接口要能给出大小、强制下载，并能整包打 ZIP。

    浏览器的默认行为是把 CSV 当文本内联打开、把 PNG 当页面显示，
    所以 ``download=1`` 必须真的带 attachment 头，否则用户拿到的是
    「打开」而不是「保存」，批量取产物时很碍事。
    """
    from cosmx_platform import main as main_mod

    home = tmp_path
    run_dir = home / "runs" / "rr"
    (run_dir / "qc").mkdir(parents=True)
    (run_dir / "p1").mkdir(parents=True)
    (run_dir / "qc" / "fov_qc.csv").write_text("fov,n_cells\n1,10\n", encoding="utf-8")
    (run_dir / "p1" / "qc_summary.json").write_text("{}", encoding="utf-8")
    (run_dir / "big.tif").write_bytes(b"x" * 2048)
    monkeypatch.setattr(main_mod, "get_settings",
                        lambda: type("S", (), {"home": home})())
    c = TestClient(app)

    plain = c.get("/api/v1/runs/rr/files").json()
    assert "qc/fov_qc.csv" in plain and all(isinstance(x, str) for x in plain)
    assert "p1/qc_summary.json" not in plain  # 内部 JSON 不列给网页

    rows = {r["name"]: r for r in c.get("/api/v1/runs/rr/files?detail=1").json()}
    assert rows["qc/fov_qc.csv"]["kind"] == "csv"
    assert rows["qc/fov_qc.csv"]["size"] > 0
    assert "p1/qc_summary.json" not in rows

    inline = c.get("/api/v1/artifact/rr/qc/fov_qc.csv")
    assert inline.headers.get("content-disposition") is None
    forced = c.get("/api/v1/artifact/rr/qc/fov_qc.csv?download=1")
    assert "attachment" in forced.headers["content-disposition"]
    # 内部 JSON 不能通过 artifact 接口直接下载/展示
    assert c.get("/api/v1/artifact/rr/p1/qc_summary.json").status_code == 404
    assert c.get("/api/v1/artifact/rr/p1/qc_summary.json?download=1").status_code == 404

    archive = c.get("/api/v1/runs/rr/archive")
    assert archive.status_code == 200
    import io
    import zipfile
    names = zipfile.ZipFile(io.BytesIO(archive.content)).namelist()
    assert "rr/qc/fov_qc.csv" in names
    assert "rr/p1/qc_summary.json" not in names
    # 大二进制不进包：h5ad/tif 动辄几个 GB，打包只会让下载失败
    assert "rr/big.tif" not in names


def test_atlas_filter_compatible_keeps_unknown_species() -> None:
    """跨物种图谱要剔除，但「判断不出物种」的不能一起被扔。

    旧实现的写法是 `"Human" not in model`，把 Cells_Intestinal_Tract 这种
    货真价实的人类图谱也判成不兼容——名字里没有 Human 不等于不是人类图谱。
    """
    from cosmx_platform.services import atlases

    assert atlases.confident_species("Cells_Intestinal_Tract.pkl") == "human"
    assert atlases.confident_species("Adult_Mouse_Gut.pkl") == "mouse"
    assert atlases.confident_species("MyHandmadeAtlas.pkl") == ""

    keep = atlases.filter_compatible(
        ["Human_Lung_Atlas.pkl", "Adult_Mouse_Gut.pkl", "MyHandmadeAtlas.pkl"],
        "human")
    assert keep == ["Human_Lung_Atlas.pkl", "MyHandmadeAtlas.pkl"]
    # 物种不明时不筛（宁可让脚本报零重叠，也别静默改用户的选择）
    assert len(atlases.filter_compatible(["Human_Lung_Atlas.pkl"], "")) == 1


def test_chartdata_annotation_extra(monkeypatch: pytest.MonkeyPatch,
                                    tmp_path: Path) -> None:
    """注释覆盖面接口：真亚型与「未细分」必须分开，缺口要如实给出。"""
    from cosmx_platform.services import chartdata

    ann = tmp_path / "annot"
    ann.mkdir()
    (ann / "annotation_summary.json").write_text(json.dumps({
        "species": "mouse", "tissue": "colon",
        "thresholds": {"min_markers": 2, "min_marker_expr": 1.0,
                       "min_marker_detect": 0.05, "min_contrast": 3.0},
        "detectability": {"rescued": ["CDH5(Endothelial)"]},
        "assayable_types": {"Epithelial": ["EPCAM", "KRT8"]},
        "not_assayable_types": {"T_NK": []},
        "subtype": {"coverage": {"parents": {"Epithelial": {
            "Enterocyte": {"measurable": True}, "Goblet": {"measurable": False}}}}},
    }, ensure_ascii=False), encoding="utf-8")
    (ann / "subtype_counts.csv").write_text(
        "celltype_subtype,parent,n_cells,is_subtype\n"
        "Enterocyte,Epithelial,120,1\n"
        "Epithelial_unspecified,Epithelial,30,0\n", encoding="utf-8")

    monkeypatch.setattr(chartdata, "_run_dir", lambda run_id, s=None: tmp_path)
    d = chartdata.annotation_extra("r1")
    assert d["species"] == "mouse" and d["tissue"] == "colon"
    assert [c["subtype"] for c in d["subtype"]["counts"]] == ["Enterocyte"]
    assert [c["subtype"] for c in d["subtype"]["unspecified"]] == ["Epithelial_unspecified"]
    assert d["subtype"]["measurable"] == 1 and d["subtype"]["total"] == 2
    assert d["subtype"]["gaps"] == ["Goblet"]
    assert d["detectability"]["rescued"] == ["CDH5(Endothelial)"]


def test_atlas_filter_compatible_keeps_unknown_species() -> None:
    """跨物种图谱要剔除，但「判断不出物种」的不能一起被扔。

    旧实现的写法是 `"Human" not in model`，把 Cells_Intestinal_Tract 这种
    货真价实的人类图谱也判成不兼容——名字里没有 Human 不等于不是人类图谱。
    """
    from cosmx_platform.services import atlases

    assert atlases.confident_species("Cells_Intestinal_Tract.pkl") == "human"
    assert atlases.confident_species("Adult_Mouse_Gut.pkl") == "mouse"
    assert atlases.confident_species("MyHandmadeAtlas.pkl") == ""

    keep = atlases.filter_compatible(
        ["Human_Lung_Atlas.pkl", "Adult_Mouse_Gut.pkl", "MyHandmadeAtlas.pkl"],
        "human")
    assert keep == ["Human_Lung_Atlas.pkl", "MyHandmadeAtlas.pkl"]
    # 物种不明时不筛（宁可让脚本报零重叠，也别静默改用户的选择）
    assert len(atlases.filter_compatible(["Human_Lung_Atlas.pkl"], "")) == 1


def test_chartdata_annotation_extra(monkeypatch: pytest.MonkeyPatch,
                                    tmp_path: Path) -> None:
    """注释覆盖面接口：真亚型与「未细分」必须分开，缺口要如实给出。"""
    from cosmx_platform.services import chartdata

    ann = tmp_path / "annot"
    ann.mkdir()
    (ann / "annotation_summary.json").write_text(json.dumps({
        "species": "mouse", "tissue": "colon",
        "thresholds": {"min_markers": 2, "min_marker_expr": 1.0,
                       "min_marker_detect": 0.05, "min_contrast": 3.0},
        "detectability": {"rescued": ["CDH5(Endothelial)"]},
        "assayable_types": {"Epithelial": ["EPCAM", "KRT8"]},
        "not_assayable_types": {"T_NK": []},
        "subtype": {"coverage": {"parents": {"Epithelial": {
            "Enterocyte": {"measurable": True}, "Goblet": {"measurable": False}}}}},
    }, ensure_ascii=False), encoding="utf-8")
    (ann / "subtype_counts.csv").write_text(
        "celltype_subtype,parent,n_cells,is_subtype\n"
        "Enterocyte,Epithelial,120,1\n"
        "Epithelial_unspecified,Epithelial,30,0\n", encoding="utf-8")

    monkeypatch.setattr(chartdata, "_run_dir", lambda run_id, s=None: tmp_path)
    d = chartdata.annotation_extra("r1")
    assert d["species"] == "mouse" and d["tissue"] == "colon"
    assert [c["subtype"] for c in d["subtype"]["counts"]] == ["Enterocyte"]
    assert [c["subtype"] for c in d["subtype"]["unspecified"]] == ["Epithelial_unspecified"]
    assert d["subtype"]["measurable"] == 1 and d["subtype"]["total"] == 2
    assert d["subtype"]["gaps"] == ["Goblet"]
    assert d["detectability"]["rescued"] == ["CDH5(Endothelial)"]


def test_purge_moves_files_to_trash_and_keeps_config(
    repo: SqliteRepo, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """清除只删产物、保留任务记录：软删先落回收站，配置快照留着以便重跑。"""
    from cosmx_platform.config import Settings

    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("pg1", ["s1"], cfg)
    repo.update_status("pg1", 1, "COMPLETED", "report")
    home = tmp_path / "home"
    base = home / "runs" / "pg1"
    (base / "annot").mkdir(parents=True)
    (base / "annot" / "a.csv").write_text("x" * 1024, encoding="utf-8")
    (base / "config_r1.json").write_text("{}", encoding="utf-8")
    monkeypatch.setattr(main_mod, "get_settings", lambda: Settings(home=home))

    with TestClient(app) as client:
        pv = client.get("/api/v1/runs/pg1/purge-preview").json()
        assert pv["n_files"] == 1 and pv["bytes"] == 1024  # 配置快照不算进账
        assert pv["keep"] == ["config_r1.json"] and pv["can_purge"]

        bad = client.post("/api/v1/runs/pg1/purge", json={"confirm": ""})
        assert bad.status_code == 400

        res = client.post("/api/v1/runs/pg1/purge", json={"confirm": "pg1"})
    out = res.json()
    assert out["n_files"] == 1 and out["trash"]
    assert [p.name for p in base.iterdir()] == ["config_r1.json"]
    assert (Path(out["trash"]) / "annot" / "a.csv").is_file()  # 可恢复
    assert repo.get_run("pg1") is not None  # 记录保留


def test_purge_refuses_running_run(
    repo: SqliteRepo, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """运行中的任务不允许清除：产物正在写，删了也白删。"""
    from cosmx_platform.config import Settings

    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("pg2", ["s1"], cfg)
    repo.update_status("pg2", 1, "RUNNING", "qc")
    home = tmp_path / "home"
    (home / "runs" / "pg2").mkdir(parents=True)
    monkeypatch.setattr(main_mod, "get_settings", lambda: Settings(home=home))

    with TestClient(app) as client:
        assert client.get("/api/v1/runs/pg2/purge-preview").json()["can_purge"] is False
        res = client.post("/api/v1/runs/pg2/purge", json={"confirm": "pg2"})
    assert res.status_code == 409


def test_module_job_delete_and_clear(tmp_path: Path, monkeypatch: pytest.MonkeyPatch
                                     ) -> None:
    """执行记录可删可清；旧式平铺任务只删记录，不动共用目录里的文件。"""
    from types import SimpleNamespace

    from cosmx_platform.services import modules

    repo = SqliteRepo(tmp_path / "m.db")
    monkeypatch.setattr(modules, "_repo", lambda: repo)
    monkeypatch.setattr(modules, "get_settings", lambda: SimpleNamespace(home=tmp_path))
    base = tmp_path / "runs" / "r1" / "modules" / "x"
    (base / "own").mkdir(parents=True)          # 新式：job 自己的目录
    (base / "own" / "a.png").write_text("a", encoding="utf-8")
    (base / "legacy.png").write_text("b", encoding="utf-8")  # 旧式：平铺共用
    for jid in ("own", "legacy"):
        repo.create_module_job(jid, "x", "r1", "", {}, str(base / jid))
        repo.update_module_job(jid, status="DONE")

    got = modules.delete_job("own")
    assert got["n_files"] == 1 and got["kept_files"] is False
    assert not (base / "own").exists()

    got = modules.delete_job("legacy")
    assert got["kept_files"] is True and (base / "legacy.png").is_file()

    assert modules.list_jobs(run_id="r1")["n"] == 0
    with pytest.raises(ValueError):
        modules.clear_jobs()  # 不给范围就是误清全库


def test_tissue_lineages_only_when_tissue_known(tmp_path: Path) -> None:
    """组织级父谱系：只有组织确定时才补，不指定组织的样本行为不变。"""
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "code"))
    import tissue_markers as tm

    base = tm.lineages_for("human")
    assert "Astrocyte" not in base and "Cardiomyocyte" not in base
    brain = tm.lineages_for("human", "brain")
    assert {"Astrocyte", "Oligodendrocyte", "Neuron"} <= set(brain)
    heart = tm.lineages_for("human", "cardiac")
    assert "Cardiomyocyte" in heart
    # 通用八类不能被组织表顶掉
    assert {"Epithelial", "Myeloid", "Fibroblast"} <= set(brain)
    # 脑面板不再把星形胶质挂成成纤维的亚型
    panel = tm.panel_for("brain", "human", lineages={"Astrocyte", "Myeloid"})
    assert "Astrocyte" in panel and "Fibroblast" not in panel


def test_apply_override_changes_labels_and_reports_missing() -> None:
    """人工复核：改标签、记 from/to、锁定标记，不存在的簇要报出来而不是静默丢。"""
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "code"))
    import pandas as pd
    from cosmx_annotate import apply_override

    lm = pd.Series(["Epithelial", "Myeloid"], index=["0", "1"])
    applied, missing = apply_override(lm, {"labels": {"0": "T_NK", "9": "B"},
                                           "locked": ["0"]})
    assert lm.loc["0"] == "T_NK"
    assert applied["0"] == {"from": "Epithelial", "to": "T_NK", "locked": True}
    assert missing == ["9"]
    # 与算法结论相同的条目不算覆盖：否则 summary 里会写一堆「改了但其实没改」
    applied2, _ = apply_override(lm, {"labels": {"0": "T_NK"}})
    assert applied2 == {}


def test_report_renders_override_and_smoothing(repo: SqliteRepo,
                                               monkeypatch: pytest.MonkeyPatch,
                                               tmp_path: Path) -> None:
    """报告要把「人改的」「平滑过的」「按组织补的谱系」都写出来。"""
    from cosmx_platform import config as cfgmod

    rec = repo.create_run("annot_extras", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    ann = home / "runs" / "annot_extras" / "annot"
    ann.mkdir(parents=True)
    (ann / "annotation_summary.json").write_text(json.dumps({
        "species": "human", "tissue": "brain",
        "tissue_lineages": ["Astrocyte", "Neuron"],
        "assayable_types": {"Astrocyte": ["AQP4", "GFAP"]},
        "not_assayable_types": {},
        "thresholds": {"min_markers": 2, "min_marker_expr": 1.0, "min_margin": 0.25},
        "manual_override": {"n_overridden": 1, "source": "annotations_override.json",
                            "locked": ["3"],
                            "items": {"3": {"from": "Fibroblast", "to": "Astrocyte",
                                            "locked": True}}},
        "spatial_smoothing": {"enabled": True, "k": 15, "min_share": 0.6,
                              "n_changed": 120, "pct_changed": 4.2},
    }), encoding="utf-8")
    # report 模块在导入时就绑定了 run_dir/get_settings，只 patch config 模块不够，
    # 否则报告读到的是真实 runs/ 目录，断言会因为「没数据」而假失败。
    from cosmx_platform.services import report as report_mod
    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    html = render_report(rec).read_text(encoding="utf-8")
    assert "人工复核" in html and "Astrocyte" in html
    assert "空间邻域平滑" in html and "120 个细胞" in html
    assert "按组织" in html and "Neuron" in html


def test_report_adds_module_chapters_and_toc(repo: SqliteRepo,
                                            monkeypatch: pytest.MonkeyPatch,
                                            tmp_path: Path) -> None:
    """跑过差异分析与重分割的任务：报告要新增两章，目录要能点到它们。"""
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("mod_rep", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    run = home / "runs" / "mod_rep"
    de_dir = run / "modules" / "diff_expr" / "job_de"
    seg_dir = run / "modules" / "segment_mosaiik" / "job_seg"
    de_dir.mkdir(parents=True)
    seg_dir.mkdir(parents=True)
    (de_dir / "de_summary.json").write_text(json.dumps({
        "group_key": "celltype", "n_cells": 1000, "n_genes": 500,
        "focus_groups": ["Epithelial"], "n_groups_analysed": 1,
        "n_sig_up": 12, "n_sig_down": 3, "lfc_threshold": 0.5,
        "k_neighbors": 8, "interface_share": 0.5, "interior_share": 0.2,
        "n_interface_pairs": 1, "n_interface_sig": 7,
        "groups": [{"group": "Epithelial", "n_cells": 400, "n_sig_up": 12,
                    "n_sig_down": 3, "n_tested": 480,
                    "top_up": "KRT8", "top_down": "CD68"}],
        "interface_pairs": [{"group": "Epithelial", "partner": "Myeloid",
                             "n_interface": 60, "n_interior": 300, "n_sig": 7,
                             "top_gene": "KRT18", "top_logfc": 0.9}],
        "spatial_top": [{"gene": "KRT8", "moran_i": 0.41}],
    }), encoding="utf-8")
    (seg_dir / "seg_summary.json").write_text(json.dumps({
        "image": "F001.TIF", "width": 1000, "height": 800, "n_channels": 5,
        "nucleus_channel": 4, "nucleus_reason": "按核区亮度比自动判定",
        "backend": "watershed+expand", "backend_note": "未安装 cellpose",
        "n_cells": 900, "n_before_filter": 950, "median_area_um2": 21.3,
        "density_per_mm2": 25710.4,
        "compare": {"n_ref": 880, "median_iou": 0.47, "matched_frac": 0.47,
                    "split_ref_cells": 40, "merged_new_cells": 25,
                    "area_new_median": 1470, "area_ref_median": 1854},
        "filter": {"min_area": 40, "max_area": 40000, "min_solidity": 0.35,
                   "max_axis_ratio": 8.0},
        "filter_reasons": {"kept": 900, "too_small": 50},
    }), encoding="utf-8")

    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())

    html = render_report(rec).read_text(encoding="utf-8")
    # 章节标题按实际启用的阶段渲染：跑过模块才出现这两章
    assert "空间感知差异（界面 vs 内部）" in html
    assert "细胞分割质量（MOSAIK 重分割）" in html
    # 目录是按渲染后的标题生成的，条件章节不会留空链接
    assert '<a href="#s7">' in html or '<a href="#s6">' in html
    assert "<!--TOC-->" not in html and 'class="toc"' in html
    assert "KRT8" in html and "watershed+expand" in html
    # 一眼看完的卡片要带重分割与差异两组结论
    assert "重分割一致性" in html and "差异表达" in html


def test_report_skips_module_chapters_when_absent(repo: SqliteRepo,
                                                  monkeypatch: pytest.MonkeyPatch,
                                                  tmp_path: Path) -> None:
    """没跑过模块的任务不能凭空长出两章（也不能因为缺字段而报错）。"""
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("mod_none", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())

    html = render_report(rec).read_text(encoding="utf-8")
    # 卷首导语里会提到这两项分析的名字，所以按「章节标题」判断，而不是全文搜词
    assert "MOSAIK 重分割</h2>" not in html
    assert "空间感知差异（界面 vs 内部）</h2>" not in html
    assert "Marker 证据（该群 vs 其余）" not in html
    # 没跑标定就也没有标定小节
    assert "阈值标定：这两个数到底改变了什么" not in html
    # 目录仍然要生成（至少含概览）
    assert '<a href="#s1">' in html


def test_marker_evidence_sits_in_chapter4_not_own_chapter(
        repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """传统 DE（群 vs 其余）是注释证据，归第 4 章；单样本没有界面/内部之分，
    所以「界面 vs 内部」整章不该出现——否则读者会把位置效应当成注释依据。
    """
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("de_marker", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())

    job = home / "runs" / "de_marker" / "modules" / "diff_expr" / "job_de"
    job.mkdir(parents=True)
    (job / "de_summary.json").write_text(json.dumps({
        "group_key": "lineage", "n_cells": 1200, "n_genes": 960,
        "n_groups_analysed": 5, "n_sig_up": 42, "n_sig_down": 17,
        "lfc_threshold": 0.5, "k_neighbors": 8,
        "groups": [{"group": "T_NK", "n_cells": 300, "n_sig_up": 20,
                    "n_sig_down": 5, "n_tested": 900,
                    "top_up": "CD3E", "top_down": "COL1A1"}],
        # 单样本：既没有跨样本比较，也没有可定义的界面/内部拆分
        "n_interface_pairs": 0, "n_interface_sig": 0,
    }, ensure_ascii=False), encoding="utf-8")
    # 有构成表，第 4 章的「最终谱系构成」小节才会渲染出来；没有它，
    # 断言会误撞上正文里的同名文字，等于没测到章节顺序
    comp = home / "runs" / "de_marker" / "adjudicate"
    comp.mkdir(parents=True)
    (comp / "final_composition.csv").write_text(
        "final,n,pct\nT_NK,300,25.0\nEpithelial,900,75.0\n", encoding="utf-8")

    html = render_report(rec).read_text(encoding="utf-8")
    assert "Marker 证据（该群 vs 其余）" in html
    # 「q 只用于排序」这句话必须在，否则单样本 p 值会被当成推断结论
    assert "q 值只用来看排序" in html
    assert "空间感知差异（界面 vs 内部）</h2>" not in html
    # 第 4 章的 marker 小节要排在「最终谱系构成」之前（先证据、后结论）
    assert html.index("Marker 证据") < html.index("最终谱系构成")


def test_chapter4_says_why_marker_evidence_is_missing(
        repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """没跑「差异表达」模块时，第 4 章不能默默少一段证据。

    Marker 证据表来自扩展模块，不是主线产物。整段消失而不解释，读者会顺着
    「注释以 marker 可检出性为主」往下读，把「没有证据表」误读成「没有差异」。
    """
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("no_de", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())

    html = render_report(rec).read_text(encoding="utf-8")
    # 不能凭空长出一节（沿用「没跑模块就没有该章节」的约束）
    assert "Marker 证据（该群 vs 其余）" not in html
    # 但必须有一句脚注说清为什么没有，以及去哪补
    assert "关于「群 vs 其余」的 marker 证据" in html
    assert "扩展分析" in html and "差异表达" in html
    assert "不要把「没有证据表」读成「没有差异」" in html
    # 不能再把扩展模块的产物说成「标准流程内容」
    assert "这是<strong>标准流程内容</strong>" not in html


def test_manual_review_receipt_flags_lost_rename(
        repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """人工改名后如果没落到最终裁决，诊断章必须点出来。

    这是「改了像没改」的唯一可查证据：构成表按裁决结果出，人工复核表按覆盖文件出，
    两边对不上时读者只会觉得报告自相矛盾。
    """
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("ovr_rep", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    run = home / "runs" / "ovr_rep"
    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())

    (run / "annot").mkdir(parents=True)
    (run / "annot" / "annotation_summary.json").write_text(json.dumps({
        "manual_override": {
            "n_overridden": 2, "source": "annotations_override.json",
            "locked": ["0"],
            "items": {"0": {"from": "Fibroblast", "to": "SmoothMuscle_Pericyte",
                            "locked": True},
                      "3": {"from": "Epithelial", "to": "Myeloid", "locked": False}},
        },
        "thresholds": {"min_margin": 0.25},
    }, ensure_ascii=False), encoding="utf-8")
    # 簇 0 的人工标签进去了，簇 3 没有（模拟「没重跑注释」或「只跑到裁决前」）
    (run / "adjudicate").mkdir(parents=True)
    (run / "adjudicate" / "adjudication.csv").write_text(
        "leiden,n,marker_label,marker_margin,final,tier\n"
        "0,100,SmoothMuscle_Pericyte,0.4,SmoothMuscle_Pericyte,high\n"
        "3,50,Epithelial,0.4,Epithelial,high\n", encoding="utf-8")
    # 稳定性章要能渲染出来，才能验「本章不含人工结论」那句
    (run / "stability").mkdir(parents=True)
    (run / "stability" / "stability_summary.csv").write_text(
        "lineage,median,min,max,range,verdict\n"
        "Epithelial,48.2,44.0,52.5,8.5,SENSITIVE\n", encoding="utf-8")
    (run / "adjudicate" / "final_composition.csv").write_text(
        "final,n,pct\nEpithelial,50,33.3\nSmoothMuscle_Pericyte,100,66.7\n",
        encoding="utf-8")

    html = render_report(rec).read_text(encoding="utf-8")
    assert "人工复核回执" in html
    assert "1 个簇的人工标签没有出现在裁决结果里" in html
    assert "簇 3" in html and "裁决为 Epithelial" in html
    # 职责边界要写进报告：诊断章不再提供第二次改名
    assert "不再提供第二次改标签的机会" in html
    # 稳定性章要说明「本章不含人工结论」
    assert "本章不含这些人工结论" in html


def test_between_sample_chapter_explains_power_limit(
        repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """样本量不足以过 BH 时，报告必须说「不可能显著」，而不是干巴巴报 0 个显著。

    「0 个差异基因」和「样本量不够，本来就不可能显著」在读者眼里是两回事，
    前者会被当成生物学结论。
    """
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("de_between_rep", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())

    job = home / "runs" / "de_between_rep" / "modules" / "de_between" / "job_btw"
    job.mkdir(parents=True)
    (job / "de_summary.json").write_text(json.dumps({
        "group_key": "celltype", "conditions": ["control", "treated"],
        "n_samples": 6, "n_conditions": 2,
        "samples": [{"name": f"P{i}", "condition": "control" if i < 3 else "treated"}
                    for i in range(6)],
        "n_types_compared": 4, "n_groups_analysed": 8,
        "n_sig": None, "n_sig_up": 0, "n_sig_down": 0,
        "lfc_threshold": 1.0, "min_pct": 10.0, "min_cells": 20,
        "tested": True,
        "power": {"any_attainable": False, "n_comparisons": 8,
                  "n_not_attainable": 8, "min_q_floor": 1.0, "max_q_floor": 1.0,
                  "suggested_n_per_group": 8},
        "min_samples_per_side": 3,
        "groups": [{"group": "Epithelial", "condition": "treated",
                    "n_samples_cond": 3, "n_samples_rest": 3, "n_tested": 171,
                    "n_sig_up": 0, "n_sig_down": 0, "tested": True,
                    "q_floor": 1.0, "attainable": False,
                    "top_up": "KRT8, KRT18", "top_down": "—"}],
        "warnings": ["Epithelial / treated：3 vs 3 个样本、检验 171 个基因，"
                     "BH 后最小可能 q ≈ 1.00"],
    }, ensure_ascii=False), encoding="utf-8")

    html = render_report(rec).read_text(encoding="utf-8")
    assert "样本间差异（pseudobulk）</h2>" in html
    assert "这批数据在当前样本量下不可能得出显著结果" in html
    assert "每组至少要 8 个样本" in html
    # 没做检验的比较要用「—」，不能写 0（0 会被读成「测过但没差异」）
    assert "右侧两列列出的是效应量最大的基因" in html
    # 读图引导必须在：读者要知道「一个点就是一个样本」，否则会把散点当条形图
    assert "一个点就是一个样本" in html


def test_between_samples_requires_condition(monkeypatch: pytest.MonkeyPatch) -> None:
    """样本没填「实验分组」时要直接说清去哪补，不能让脚本自己报 KeyError。"""
    from cosmx_platform.services import modules as mod

    class _Rec:
        run_id = "r1"
        dataset_ids = ["s1"]

    class _Repo:
        def get_run(self, rid):
            return _Rec() if rid in ("r1", "r2") else None

        def all_samples(self):
            return [{"sample_id": "s1", "condition": ""}]

    monkeypatch.setattr(mod, "_repo", lambda: _Repo())
    with pytest.raises(ValueError) as ei:
        mod._between_samples({"runs": "r1,r2"})
    msg = str(ei.value)
    assert "实验分组" in msg and "数据" in msg

    # 只选一个任务也要拒绝（一个样本谈不上「样本间」）
    with pytest.raises(ValueError):
        mod._between_samples({"runs": "r1"})


def test_between_samples_rejects_same_sample_twice(monkeypatch: pytest.MonkeyPatch) -> None:
    """同一份数据的两次任务不能当两个重复样本——比出来恒为 0，且看起来像「没差异」。"""
    from cosmx_platform.services import modules as mod

    class _Rec:
        def __init__(self, sid: str) -> None:
            self.run_id = "x"
            self.dataset_ids = [sid]

    class _Repo:
        def get_run(self, rid):  # noqa: ANN001
            return _Rec("s1") if rid in ("r1", "r2") else _Rec("s2")

        def all_samples(self):
            return [{"sample_id": "s1", "condition": "tumor"},
                    {"sample_id": "s2", "condition": "normal"}]

    monkeypatch.setattr(mod, "_repo", lambda: _Repo())
    # r1/r2 都是 s1 的任务：要报「同一样本」，而不是笼统地说「同一分组」
    monkeypatch.setattr(mod, "_ctx", lambda rec: {"run_dir": "/x"})
    with pytest.raises(ValueError) as ei:
        mod._between_samples({"runs": "r1,r2"})
    msg = str(ei.value)
    assert "同一个样本" in msg and "恒为 0" in msg
    # 换成两个不同样本就能通过
    out = mod._between_samples({"runs": "r1,r3"})
    assert [c for _p, c in out] == ["tumor", "normal"]


def test_ui_sample_picker_and_free_text_labels() -> None:
    """两处交互的守门测试：多选不能被自绘下拉吃掉；改标签要能填词表外的名字。"""
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    # 自绘下拉只接管单选：multiple 走原生，否则点第二项会取消第一项
    assert "if(sel&&!sel.multiple)" in html
    # 样本多选是勾选列表（按样本去重、显示分组、默认勾当前样本）
    assert "function runsBySample(" in html and "rs-cb" in html
    assert "data-multi" in html and "syncRunsetHint" in html
    # 列表不够两行时要解释原因（只有一个样本跑过任务），而不是只说「至少选 2 个」
    assert 'data-rows="' in html
    assert "勾不出第二个" in html and "只保留主样本的产物" in html
    # 复核标签是「可输入的下拉」，不再是只能从候选里挑
    assert 'list="ovCandidates"' in html and "<datalist id=\"ovCandidates\">" in html
    assert 'class="ov-sel" list=' in html


def test_custom_markers_parsing(tmp_path: Path) -> None:
    """自定义 marker 三种写法都要认：内联、CSV、JSON。"""
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "code"))
    from cosmx_annotate import parse_custom_markers

    assert parse_custom_markers("") == {}
    inline = parse_custom_markers("T_NK: CD3D,CD3E; Tumor: EPCAM KRT8")
    assert inline == {"T_NK": ["CD3D", "CD3E"], "Tumor": ["EPCAM", "KRT8"]}
    csv_p = tmp_path / "m.csv"
    csv_p.write_text("celltype,gene\nT_NK,CD3D\nT_NK,CD3E\nTumor,EPCAM\n", encoding="utf-8")
    assert parse_custom_markers(str(csv_p)) == {"T_NK": ["CD3D", "CD3E"], "Tumor": ["EPCAM"]}
    json_p = tmp_path / "m.json"
    json_p.write_text(json.dumps({"Tumor": ["EPCAM", "KRT8"]}), encoding="utf-8")
    assert parse_custom_markers(str(json_p)) == {"Tumor": ["EPCAM", "KRT8"]}


def test_marker_only_skips_transfer_and_marks_adjudication() -> None:
    """「只用 marker」必须真的不跑 CellTypist，且裁决脚本要收到显式标记。"""
    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    assert STAGES["transfer"].enabled(cfg) is True      # 默认双方法
    cfg.adjudicate = {**(cfg.adjudicate or {}), "method": "marker_only"}
    assert STAGES["transfer"].enabled(cfg) is False     # 整步跳过，连图谱都不解析

    ctx = {"run_dir": "/r", "annot_dir": "/r/annot",
           "transfer_ok": "1", "transfer_dir": "/r/transfer"}
    args = STAGES["adjudicate"].args(cfg, ctx)
    assert "--marker-only" in args
    # 即使转移产物还在（上一次跑过），也不能把它塞给 marker_only 的裁决
    assert "--transfer" not in args


def test_annotate_passes_custom_marker_table() -> None:
    """自定义 marker 表要真的到脚本命令行上——白名单漏登记会静默不传。"""
    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    cfg.annotate = {**(cfg.annotate or {}),
                    "markers": "T_NK: CD3D,CD3E", "markers_mode": "replace"}
    args = STAGES["annotate"].args(cfg, {
        "run_dir": "/r", "dataset_path": "/d", "h5ad": "/r/p1/adata_p1.h5ad",
        "tissue": "", "organism": "human"})
    assert "--markers" in args and args[args.index("--markers") + 1] == "T_NK: CD3D,CD3E"
    assert "--markers-mode" in args and args[args.index("--markers-mode") + 1] == "replace"
    # 留空时不能传成 --markers ""（argparse 收到空串会当成路径去读）
    cfg.annotate = {**(cfg.annotate or {}), "markers": ""}
    args2 = STAGES["annotate"].args(cfg, {"run_dir": "/r", "h5ad": "/r/p1/adata_p1.h5ad"})
    assert "--markers" not in args2


# ---------------------------------------------------------------------------
# 对话工作区：表格分析
# ---------------------------------------------------------------------------
@pytest.fixture
def ws_home(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """把任务的产物目录指到临时目录，并造两张表（含 NaN 与中文字段）。"""
    from cosmx_platform import config as cfgmod

    home = tmp_path / "home"
    run = home / "runs" / "ws1"
    job = run / "modules" / "de_between" / "job_a"
    job.mkdir(parents=True)
    (job / "de_between.csv").write_text(
        "celltype,gene,logFC,qval\n"
        "T_NK,CD3D,2.41,0.001\n"
        "T_NK,GZMB,1.80,0.004\n"
        "T_NK,COL1A1,-2.10,0.002\n"
        "B,MS4A1,3.05,0.0005\n"
        "B,CD3D,-0.20,0.900\n"
        ",UNKNOWN,0.00,\n", encoding="utf-8")
    (run / "p1").mkdir(parents=True)
    (run / "p1" / "celltype_counts.csv").write_text(
        "celltype,n_cells,pct\nT_NK,1200,40.1\nB,300,10.0\nMyeloid,900,30.0\n",
        encoding="utf-8")
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    # main.py 在导入时就绑定了 get_settings，只 patch config 模块拦不住它的 404 检查
    monkeypatch.setattr(main_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    return home


def test_workspace_lists_tables_with_shape(ws_home: Path) -> None:
    """列表要带行数与列名：只给文件名答不了「哪张表有我要的那列」。"""
    from cosmx_platform.services import workspace

    got = workspace.list_tables("ws1")
    rels = {t["rel"]: t for t in got["tables"]}
    de = rels["modules/de_between/job_a/de_between.csv"]
    assert de["n_rows"] == 6 and "logFC" in de["columns"]
    assert de["group"].startswith("模块")
    assert rels["p1/celltype_counts.csv"]["group"] == "主分析"


def test_workspace_rejects_path_escape(ws_home: Path) -> None:
    """路径必须落在任务目录内——../ 与绝对路径都要拒，否则等于任意文件读取。"""
    from cosmx_platform.services import workspace

    for bad in ("../secret.csv", "/etc/passwd", "modules/../../x.csv"):
        with pytest.raises(ValueError):
            workspace.read_table("ws1", bad)
    with pytest.raises(ValueError):
        workspace.read_table("ws1", "p1/not_here.csv")


def test_workspace_read_table_paginates_and_cleans_nan(ws_home: Path) -> None:
    """分页要准，且 NaN 必须变成 null——裸 NaN 会让前端 JSON.parse 直接报错。"""
    from cosmx_platform.services import workspace

    rel = "modules/de_between/job_a/de_between.csv"
    one = workspace.read_table("ws1", rel, offset=0, limit=2)
    assert one["n_rows"] == 6 and one["returned"] == 2
    assert "note" in one                      # 还有更多行要说出来
    last = workspace.read_table("ws1", rel, offset=5, limit=2)
    assert last["returned"] == 1
    assert last["rows"][0]["qval"] is None     # 空单元格
    assert last["rows"][0]["celltype"] is None
    json.dumps(last, allow_nan=False)          # 严格 JSON：有裸 NaN 就会抛
    # limit=0 当 schema 用
    schema = workspace.read_table("ws1", rel, limit=0)
    assert "rows" not in schema and schema["n_cols"] == 4


def test_workspace_operators(ws_home: Path) -> None:
    """白名单算子：筛选、取前 N、分组汇总、计数、描述统计。"""
    from cosmx_platform.services import workspace

    rel = "modules/de_between/job_a/de_between.csv"
    f = workspace.query("ws1", {"op": "filter", "table": rel,
                               "column": "qval", "cmp": "<", "value": 0.01})
    assert f["n_out"] == 4
    # 数值列的比较值即使是字符串也要按数字比，否则 '0.01' > 0.01 会静默错
    f2 = workspace.query("ws1", {"op": "filter", "table": rel,
                                 "column": "logFC", "cmp": ">", "value": "2"})
    assert f2["n_out"] == 2

    t = workspace.query("ws1", {"op": "top", "table": rel, "by": "logFC", "n": 2})
    assert [r["gene"] for r in t["rows"]] == ["MS4A1", "CD3D"]

    g = workspace.query("ws1", {"op": "groupby", "table": rel, "by": "celltype",
                                "aggs": {"logFC": "mean"}})
    names = {r["celltype"]: r["logFC_mean"] for r in g["rows"]}
    assert abs(names["T_NK"] - (2.41 + 1.80 - 2.10) / 3) < 1e-6

    vc = workspace.query("ws1", {"op": "value_counts", "table": rel, "column": "celltype"})
    assert {r["celltype"]: r["count"] for r in vc["rows"]}["T_NK"] == 3

    d = workspace.query("ws1", {"op": "describe", "table": rel})
    assert "mean" in d["columns"]


def test_workspace_rejects_unknown_op_and_bad_column(ws_home: Path) -> None:
    """算子与列名写错时要说清可用项，而不是抛 KeyError 让模型瞎猜。"""
    from cosmx_platform.services import workspace

    rel = "modules/de_between/job_a/de_between.csv"
    with pytest.raises(ValueError) as ei:
        workspace.query("ws1", {"op": "exec_python", "table": rel})
    assert "filter" in str(ei.value)          # 提示可用算子
    with pytest.raises(ValueError) as ei2:
        workspace.query("ws1", {"op": "filter", "table": rel,
                                "column": "nope", "value": 1})
    assert "可用列" in str(ei2.value)


def test_workspace_api(ws_home: Path, repo: SqliteRepo) -> None:
    """接口层：表列表 200、非法算子 422、任务不存在 404、结果可另存。"""
    c = TestClient(app)
    r = c.get("/api/v1/runs/ws1/workspace/tables")
    assert r.status_code == 200 and len(r.json()["tables"]) == 2

    rel = "modules/de_between/job_a/de_between.csv"
    r2 = c.post("/api/v1/runs/ws1/workspace/query",
                json={"op": "top", "table": rel, "by": "logFC", "n": 1})
    assert r2.status_code == 200 and r2.json()["rows"][0]["gene"] == "MS4A1"

    r3 = c.post("/api/v1/runs/ws1/workspace/query",
                json={"op": "drop_table", "table": rel})
    assert r3.status_code == 422

    r4 = c.post("/api/v1/runs/__nope__/workspace/query", json={"op": "top", "table": rel})
    assert r4.status_code == 404

    r5 = c.post("/api/v1/runs/ws1/workspace/query",
                json={"op": "top", "table": rel, "by": "logFC", "n": 2,
                      "save_as": "top genes"})
    assert r5.status_code == 200
    saved = r5.json()["saved"]["rel"]
    assert saved.startswith("workspace/") and saved.endswith(".csv")
    assert (ws_home / "runs" / "ws1" / saved).exists()


def test_list_tables_tool_keeps_every_table(ws_home: Path) -> None:
    """表很多时不能只给前 12 张。

    早先直接把 47 张表连同列名一起塞给 `_json`，结构化收缩把列表砍到 12 条，
    模型据此断言「这个任务没有富集结果」——查不到和不存在被混成同一件事。
    """
    from cosmx_platform.services import agent_tools

    run = ws_home / "runs" / "ws1"
    for i in range(30):
        d = run / "modules" / f"m{i}" / "job"
        d.mkdir(parents=True, exist_ok=True)
        (d / "t.csv").write_text("a,b\n1,2\n", encoding="utf-8")

    payload = json.loads(agent_tools.tool_list_tables("ws1", limit=60))
    rels = [t["rel"] for t in payload["tables"]]
    assert payload["n_total"] == 32          # 30 张新表 + 之前那 2 张
    assert len(rels) == 32, "表被截断了，模型会误判「没有这张表」"
    assert all("n_rows" in t and "group" in t for t in payload["tables"])


def test_workspace_tools_registered() -> None:
    """对话要能自己选工具：三个工作区工具必须在注册表里且带 schema。"""
    from cosmx_platform.services.agent_tools import TOOLS

    for name in ("list_tables", "read_table", "query_table"):
        assert name in TOOLS
        assert TOOLS[name]["schema"]["function"]["name"] == name
    ops = TOOLS["query_table"]["schema"]["function"]["parameters"]["properties"]["op"]["enum"]
    assert set(ops) == {"filter", "sort", "top", "groupby", "value_counts",
                        "describe", "join"}


def test_workspace_read_op_previews_rows(ws_home: Path) -> None:
    """read 算子：原样分页预览，不排序不聚合，供界面「点开看看」。"""
    from cosmx_platform.services import workspace

    rel = "modules/de_between/job_a/de_between.csv"
    r = workspace.query("ws1", {"op": "read", "table": rel, "limit": 2})
    assert r["op"] == "read" and r["n_in"] == 6 and r["n_out"] == 2
    assert [c["name"] for c in r["schema"]][:2] == ["celltype", "gene"]
    assert r["rows"][0]["gene"] == "CD3D"


def test_workspace_plot_writes_png_and_pdf(ws_home: Path) -> None:
    """出图：同一份表换画法，PNG 与矢量 PDF 都要落地，且不改原表。"""
    from cosmx_platform.services import workspace_plots

    rel = "p1/celltype_counts.csv"
    before = (ws_home / "runs" / "ws1" / rel).read_text(encoding="utf-8")
    r = workspace_plots.plot("ws1", {"table": rel, "kind": "barh", "x": "celltype",
                                    "y": "n_cells", "top": 2, "stem": "t_barh"})
    names = {f["name"] for f in r["files"]}
    assert names == {"t_barh.png", "t_barh.pdf"}
    assert r["n_rows"] == 2
    assert (ws_home / "runs" / "ws1" / "workspace" / "t_barh.png").exists()
    # 原表一个字节都不能变
    assert (ws_home / "runs" / "ws1" / rel).read_text(encoding="utf-8") == before

    # 参数给错要说清缺什么，而不是抛 matplotlib 的底层异常
    with pytest.raises(ValueError) as ei:
        workspace_plots.plot("ws1", {"table": rel, "kind": "barh", "x": "celltype"})
    assert "需要同时给 x 与 y" in str(ei.value)
    with pytest.raises(ValueError) as ei2:
        workspace_plots.plot("ws1", {"table": rel, "kind": "pie", "x": "a", "y": "b"})
    assert "不支持的图型" in str(ei2.value)


def test_workspace_plot_api(ws_home: Path, repo: SqliteRepo) -> None:
    """接口层：正常 200、图型非法 422、列名写错 422。"""
    c = TestClient(app)
    rel = "p1/celltype_counts.csv"
    r = c.post("/api/v1/runs/ws1/workspace/plot",
               json={"table": rel, "kind": "bar", "x": "celltype", "y": "n_cells"})
    assert r.status_code == 200 and r.json()["files"]
    assert c.post("/api/v1/runs/ws1/workspace/plot",
                  json={"table": rel, "kind": "pie", "x": "a", "y": "b"}).status_code == 422
    bad = c.post("/api/v1/runs/ws1/workspace/plot",
                 json={"table": rel, "kind": "bar", "x": "celltype", "y": "nope"})
    assert bad.status_code == 422 and "列不存在" in bad.json()["detail"]


def test_workspace_ui_wired() -> None:
    """界面入口要真的接上：区块、列表、预览、出图缺一个都点不通。

    工作台属于智能体页，嵌在对话与结果面板下方（不是弹窗）：
    弹窗会盖住刚看的图，这块内容又长又会反复用，贴在对话页下方更顺。
    """
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    for token in ('id="wsCard"', "function openWorkspace(", "function wsPick(",
                  "function wsTableInfo(", "function wsClose(", 'id="wsFileInfo"',
                  "/workspace/files", "/workspace/outputs", "op:'read'",
                  '文件预览', 'id="wsPanes"', "function wsToggle(", "function wsExpand(",
                  "wsSyncToggle()"):
        assert token in html, f"工作区界面缺少 {token}"
    # 工作区折叠只能收起内容，不能把整个卡片（含展开按钮）藏掉——收起后回不来
    assert 'onclick="wsToggle()"' in html and 'onclick="wsToggle()">收起</button>' in html
    assert "$('wsCard').style.display='none'" not in html
    # 从其它页进入工作区、点页签都要先展开
    assert "wsExpand();" in html
    # 三列各自滚动、整体等高：否则一张长表会把页面拉到几屏
    assert ".ws-wrap{display:grid;grid-template-columns:250px" in html
    assert "height:min(60vh,520px)" in html
    # 工作区随任务选中就直接显示，不能要用户先点按钮（点了也不知道在哪）
    assert 'id="wsCard" style="margin-top:16px">' in html
    assert "wsLoadTables();" in html and "function wsLoadTables(" in html
    # 文件列表必须限高：上百个文件展开后能把工作区推到几十屏之外
    assert "#fileList{max-height:min(52vh,440px);overflow:auto" in html
    # 工作区随任务选中就直接显示，不能要用户先点按钮（点了也不知道在哪）
    assert 'id="wsCard" style="margin-top:16px">' in html
    assert "wsLoadTables();" in html and "function wsLoadTables(" in html
    # 文件列表必须限高：上百个文件展开后能把工作区推到几十屏之外
    assert "#fileList{max-height:min(52vh,440px);overflow:auto" in html
    # 旧的弹窗不能残留，否则两处 DOM 抢同一个 id
    assert 'id="wsModal"' not in html


def test_protein_submit_matches_rna_and_entry_always_visible() -> None:
    """提交区与 RNA 对齐、且蛋白入口不再按「有没有扫到样本」隐藏。

    两个都是真出过问题的点：``protExpect`` 收字符串会抛
    ``tasks.some is not a function``，点了提交没有任何反应（异常吞在事件里）；
    入口则因为 available=False 直接 display:none，功能看起来凭空消失。
    """
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    # 提交：按钮和「任务名称 + 换一个」同一行，输出目录改成下面一行提示（RNA 形态）
    assert "function protNextLabel(" in html and "function renderProtOutDir(" in html
    assert 'id="protOutDirHint"' in html
    # protExpect 必须收到显示名数组，不能收到 join 后的字符串
    assert "protExpect(labs)" in html and "protExpect(lab)" not in html
    # 蛋白入口常显：不再有 display:none，且能力探测失败也不隐藏
    assert 'id="navProtein" style="display:none"' not in html
    assert "nav.style.display='';" in html
    assert "nav.style.display='none'" not in html


def test_protein_submit_matches_rna_and_entry_always_visible() -> None:
    """提交区与 RNA 对齐、且蛋白入口不再按「有没有扫到样本」隐藏。

    两个都是真出过问题的点：``protExpect`` 收字符串会抛
    ``tasks.some is not a function``，点了提交没有任何反应（异常吞在事件里）；
    入口则因为 available=False 直接 display:none，功能看起来凭空消失。
    """
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    # 提交：按钮和「任务名称 + 换一个」同一行，输出目录改成下面一行提示（RNA 形态）
    assert "function protNextLabel(" in html and "function renderProtOutDir(" in html
    assert 'id="protOutDirHint"' in html
    # protExpect 必须收到显示名数组，不能收到 join 后的字符串
    assert "protExpect(labs)" in html and "protExpect(lab)" not in html
    # 蛋白入口常显：不再有 display:none，且能力探测失败也不隐藏
    assert 'id="navProtein" style="display:none"' not in html
    assert "nav.style.display='';" in html
    assert "nav.style.display='none'" not in html


def test_protein_cards_run_and_collapse_like_rna() -> None:
    """蛋白扩展卡片要和 RNA 一样能直接跑、能回看结果，五段都有收起按钮。

    曾经的三个缺口：选了导出按钮还是灰的（卡片只在加载模块时渲染一次）、
    跑完没有「查看结果」入口、折叠区底部没有收起。前两个直接决定「能不能用」。
    """
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    # 能不能跑只看「有没有选导出」——扩展模块不依赖本次提交
    assert "const canRun=!!protState.sample;" in html
    # 选/换样本后卡片立刻重渲染，按钮状态才跟得上
    assert "loadProtModuleCards();   // 选中/换样本后" in html
    # 每个模块最近一次成功的任务：卡片上的「上次 / 查看结果」都靠它
    assert "async function loadProtModLast(" in html
    # 结果在 ⑤ 原地面板里显示（RNA 的做法），不跳到 ④
    assert "protShowModule('${m.key}','${last.job_id}')" in html
    assert 'id="protModTabs"' in html and 'id="protModResult"' in html
    assert "function renderProtModTabs(" in html and "function protShowModule(" in html
    assert "T('查看结果','View results')" in html
    # 跑完要把卡片刷一遍（点亮「查看结果」）
    assert "loadProtModuleCards();   // 跑完要把「查看结果」点亮" in html
    # 五个折叠段都带「收起」
    for fid in ("protFoldInput", "protFoldParams", "protFoldSubmit",
                "protFoldResult", "protFoldModules"):
        assert f"""onclick="toggleFold('{fid}')">${{T('收起""" in html, f"{fid} 缺收起按钮"


def test_module_cards_have_tabs_icons_and_clamped_desc() -> None:
    """扩展模块的视觉分层：分类标签页、每模块图标、长说明默认收起。

    十几个模块平铺时最难读的不是信息少，而是每张卡都塞一整段说明，
    扫视时无法靠形状定位。这三样东西都缺一不可：
    标签页决定「只看一类」，图标决定「先找形状」，收起的说明决定「一眼能扫完」。
    """
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    assert 'id="modTabs"' in html
    for fn in ("renderModTabs(", "applyModFilter(", "markModDesc(",
               "toggleModDesc(", "modIcon("):
        assert f"function {fn}" in html, f"缺少 {fn}"
    # 每个模块都要有图标，缺的走默认图标而不是留空
    assert "const MOD_ICONS=" in html and "_default:" in html
    # 蛋白的四个扩展模块也各要有自己的图标：全都用同一个星号等于没有图标
    from cosmx_platform.services import protein_jobs as pj
    icon_block = html[html.index("const MOD_ICONS="):html.index("let modCat='';")]
    for mid in pj.MODULES:
        assert f"{mid}:'" in icon_block, f"蛋白模块 {mid} 缺图标"
    # 卡片左边线：默认中性灰，悬停才点亮成主题色（RNA / 蛋白同一套）；
    # 不能按分类上色——一屏十几张卡各一条彩色竖线太吵
    assert ".mod-card{border-left:3px solid var(--line-2)}" in html
    assert "border-left-color:var(--brand)" in html
    assert ".mod-card{border-left:3px solid var(--cat" not in html
    # 卡片带分类（供标签页筛选与左侧色条），说明可收起
    assert 'data-cat="${esc(m.category)}"' in html
    assert 'class="mod-desc clamp"' in html and "mod-more" in html
    # 截断判断要在切标签之后重算，否则隐藏时量到 0、按钮再也不出现
    assert html.index("markModDesc();") > html.index("function applyModFilter(")
    for mid in ("ora_enrich", "de_between", "fov_stitch", "seg_view",
                "annot_calib", "lr_comm"):
        assert f"{mid}:'" in html, f"{mid} 没有图标"


def test_dialog_patch_validation_rejects_bad_export_and_stage() -> None:
    """对话登记的补丁必须在登记时就合法，否则用户点确认才失败。"""
    from cosmx_platform.services import agent_tools

    ctx: dict[str, Any] = {"patches": []}
    ok = agent_tools.tool_propose_change(ctx, intent="rerun_from", value="report")
    assert "accepted" in ok and ctx["patches"][0]["value"] == "report"
    bad = agent_tools.tool_propose_change(ctx, intent="export", value=None)
    assert "accepted" in bad and "rerun_from" in bad
    bad2 = agent_tools.tool_propose_change(ctx, intent="rerun_from", value="nonsense")
    assert "accepted" in bad2 and "阶段名" in bad2
    assert len(ctx["patches"]) == 1


def test_patch_rerun_from_report_is_applicable(repo: SqliteRepo) -> None:
    """「只重出报告」经 rerun_from=report 生成新 revision 并从 report 续跑。"""
    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("rr_report", ["s1"], cfg)
    repo.update_status("rr_report", 1, "COMPLETED", "report")
    new = apply_patches(repo, "rr_report", PatchBatch(patches=[
        IntentPatch(intent="rerun_from", value="report"),
    ]))
    assert new.revision == 2
    rec = repo.get_run("rr_report", new.revision)
    assert rec is not None and rec.current_stage.endswith(":approved")
    assert rec.current_stage == "spatial_neighborhood:approved"


def test_dialog_patch_ui_applies_into_run_list() -> None:
    """对话补丁确认后跳回第 4 段看新增任务，而不是开新窗口。"""
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    assert "待确认改动" in html and "applyPatch()" in html
    assert "function discardPatch(" in html
    assert "const hasCp=!!cp.checkpoint,hasPatch=!!pendingPatch;" in html
    assert "a.target='_blank'" in html and "function dlgOpenResult()" in html
    # 应用完直接 gotoRun：留在对话页会让人以为「点了没反应」
    assert "function gotoRun(" in html and "await gotoRun(id)" in html
    assert "if(opt&&opt.openNew)" not in html
    # 重出报告现在由 rerun_from 表达，不再错误登记成 export null
    prompt = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
              / "services" / "dialog.py").read_text(encoding="utf-8")
    assert "value=report" in prompt and "不要用 export" in prompt


def test_revise_lives_on_run_rows_and_section4_row_is_gone() -> None:
    """「修订」入口在任务行；第 4 段的确认模式行已并入第 3 段提交。"""
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    assert 'onclick="startRevise(' in html          # 任务行按钮
    assert "function startRevise(" in html
    assert "function fillFormFromConfig(" in html     # 回填参数面板
    assert "function submitRevision(" in html         # 走第 3 段同一个提交按钮
    assert "/revise/preview" in html and "+'/revise'," in html
    assert 'id="reviseBar"' in html and "function cancelRevise(" in html
    assert "function gotoRun(" in html
    # 修订只能从第 2 段开始：第 1 段的样本/输入源整段冻结
    assert 'id="inputLock"' in html and "function lockInput(" in html
    assert "if(reviseFrom){" in html          # toggle / dropSamples 的守卫
    assert "${reviseFrom?'disabled':''}" in html  # 样本勾选框在修订下禁用
    # 第 1 段冻结不影响第 3 段：条件满足的支线默认勾上
    assert "function applyDefaultModules(" in html and "moduleTouched" in html
    assert "if(key==='integration')return selected.size>=2" in html
    # 流程条标签走前端 stageLabel：后端给的是中文 label，英文界面会漏出「分割」「空间邻域」
    assert html.count("stageLabel(s.name)") == 3   # 工作台 / 对话右栏 / 阶段引用的提示
    assert "function stageLabel(" in html and "const STAGE_EN=" in html
    # 第 4 段那条「确认模式 + 应用（生成新 revision）」整行删掉
    assert "runConfirmMode" not in html
    assert "function setRunMode(" not in html
    assert "Apply (new revision)" not in html


def test_revise_reruns_only_affected_stages(repo: SqliteRepo) -> None:
    """改 cluster 参数就从 cluster 起跑，上游四个阶段复用磁盘产物。"""
    from cosmx_platform.services.revise import create_revision, preview_revision

    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("rv1", ["s1", "s2"], cfg)
    repo.update_status("rv1", 1, "COMPLETED", "report")
    before = repo.get_run("rv1", 1)
    assert before is not None

    pv = preview_revision(repo, "rv1", {"cluster": {"resolution": 1.2}})
    assert pv["rerun_from"] == "cluster" and pv["rerun_from_label"] == "聚类"
    assert pv["reused"] == ["ingest", "reader", "segmentation", "qc"]
    assert [c["path"] for c in pv["changes"]] == ["cluster.resolution"]
    assert pv["new_revision"] == 2

    # 只动报告口径（分析目的）时从 evaluate 起，不必重算聚类
    assert preview_revision(repo, "rv1", {"purpose": "differential"})["rerun_from"] == "evaluate"
    # 什么都没改 → 只重出报告
    assert preview_revision(repo, "rv1", {})["rerun_from"] == "report"

    rec = create_revision(repo, "rv1", {"cluster": {"resolution": 1.2}})
    assert rec["revision"] == 2 and rec["reused"] == pv["reused"]
    after = repo.get_run("rv1", 2)
    assert after is not None
    assert after.config.cluster["resolution"] == 1.2
    # 表单里没暴露的字段必须从旧 revision 继承，不能被清成默认值
    assert after.config.annotate == before.config.annotate
    # worker 用「上一阶段:approved」判断续跑起点
    assert after.current_stage == "qc:approved"


def test_revise_rejects_busy_run(repo: SqliteRepo) -> None:
    """运行中的任务不能修订：此时换配置会和新产物对不上。"""
    from cosmx_platform.services.revise import create_revision, preview_revision

    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("rv2", ["s1"], cfg)
    repo.update_status("rv2", 1, "RUNNING", "cluster")
    with pytest.raises(ValueError, match="运行"):
        preview_revision(repo, "rv2", {})
    with pytest.raises(ValueError, match="运行"):
        create_revision(repo, "rv2", {})
    with pytest.raises(ValueError, match="not found"):
        preview_revision(repo, "nope", {})
    # 任务结束后才轮到阶段名校验
    repo.update_status("rv2", 1, "COMPLETED", "report")
    with pytest.raises(ValueError, match="重跑起点"):
        create_revision(repo, "rv2", {}, rerun_from="nonsense")


def test_revise_api_preview_and_create(repo: SqliteRepo) -> None:
    """两个新接口：算改动、建 revision；非法请求返回 400 而不是 500。"""
    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("rv3", ["s1"], cfg)
    repo.update_status("rv3", 1, "COMPLETED", "report")
    c = TestClient(app)

    r = c.post("/api/v1/runs/rv3/revise/preview",
               json={"config": {"cluster": {"resolution": 1.1}}})
    assert r.status_code == 200
    pv = r.json()
    assert pv["rerun_from"] == "cluster" and pv["n_changes"] == 1

    r2 = c.post("/api/v1/runs/rv3/revise",
                json={"config": {"cluster": {"resolution": 1.1}},
                      "rerun_from": "report", "note": "只重出报告"})
    assert r2.status_code == 200
    body = r2.json()
    assert body["revision"] == 2 and body["rerun_from"] == "report"
    assert body["stages"] == ["report"]

    assert c.post("/api/v1/runs/missing/revise", json={"config": {}}).status_code == 400
    repo.update_status("rv3", 2, "RUNNING", "report")
    assert c.post("/api/v1/runs/rv3/revise/preview",
                  json={"config": {}}).status_code == 400


def test_patch_preview_infers_stage_without_explicit_anchor(repo: SqliteRepo) -> None:
    """对话补丁也走同一套阶段推断：只改导出格式就只重出报告。"""
    from cosmx_platform.services.patch import preview_patches

    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("pp1", ["s1"], cfg)
    repo.update_status("pp1", 1, "COMPLETED", "report")
    batch = PatchBatch(patches=[IntentPatch(intent="export", value="html+zip")])

    pv = preview_patches(repo, "pp1", batch)
    assert pv["rerun_from"] == "report" and pv["explicit_anchor"] is False
    assert [c["path"] for c in pv["changes"]] == ["output_format"]

    # 显式指定起点时以显式值为准（此时补丁本身不改配置）
    pv2 = preview_patches(repo, "pp1", PatchBatch(patches=[
        IntentPatch(intent="rerun_from", value="cluster")]))
    assert pv2["rerun_from"] == "cluster" and pv2["explicit_anchor"] is True

    new = apply_patches(repo, "pp1", batch)
    rec = repo.get_run("pp1", new.revision)
    assert rec is not None and rec.current_stage == "spatial_neighborhood:approved"


def test_report_has_side_toc_backtotop_and_footer(
        repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """报告要有左侧常驻目录、返回顶部按钮、页脚版权。

    长报告最难受的不是内容多，是读到第 9 章想回第 4 章要一路往上滚。
    屏幕上看侧栏，打印时看卷首那份两列目录（`.toc-print` 只在 print 下显示），
    两者都由同一份 h2 列表生成，不会出现「目录指向不存在的章节」。
    """
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("nav_rep", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())

    html = render_report(rec).read_text(encoding="utf-8")
    assert '<nav class="tocside"' in html and 'id="tocside"' in html
    assert 'id="totop"' in html and "window.scrollTo" in html
    assert '<footer class="rfoot">' in html
    assert "© " in html and "MxScope" in html
    # 侧栏目录与正文章节一一对应（同一份 h2 列表生成）
    heads = re.findall(r'<h2 id="(s\d+)">', html)
    assert heads, "报告没有章节标题"
    for anchor in heads:
        assert f'href="#{anchor}"' in html
    # 卷首目录只给打印用，屏幕上不该重复一份
    assert 'class="toc-print"' in html
    assert "@media screen{.toc-print{display:none}}" in html


def test_report_i18n_translates_nodes_and_attributes(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """英文化：文本节点与 title/alt 都要翻，style/script 一个字都不能动。"""
    from cosmx_platform.services import report_i18n as ri

    monkeypatch.setattr(ri, "_cache_path", lambda: tmp_path / "cache.json")
    monkeypatch.setattr(ri, "load_seed", lambda: {"exact": {}, "patterns": {}, "regex": []})
    monkeypatch.setattr(ri, "load_seed", lambda: {"exact": {}, "patterns": {}, "regex": []})
    monkeypatch.setattr(ri, "_ask_llm", lambda items: {x: "EN<" + x + ">" for x in items})
    monkeypatch.setattr(ri, "_ask_one", lambda t: {t: "EN<" + t + ">"})

    html = ('<style>.a{color:red}</style>'
            '<p title="悬停说明">概览</p><p>   数据接入与质控   </p>'
            "<script>var x='中文不该动';</script>")
    out = ri.translate_html(html, cache={})
    assert "EN<概览>" in out and "EN<数据接入与质控>" in out
    # 带缩进的节点也要翻（缓存键若不 strip 会静默漏译）
    assert "   数据接入与质控" not in out
    assert 'title="EN<悬停说明>"' in out
    # style / script 原样保留
    assert ".a{color:red}" in out and "var x='中文不该动';" in out
    assert (tmp_path / "cache.json").exists()


def test_report_i18n_rejects_translation_that_drops_numbers(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """数字是结论本身：译文改掉数字就必须拒收，宁可留中文。"""
    from cosmx_platform.services import report_i18n as ri

    monkeypatch.setattr(ri, "_cache_path", lambda: tmp_path / "c.json")
    monkeypatch.setattr(ri, "load_seed", lambda: {"exact": {}, "patterns": {}, "regex": []})
    monkeypatch.setattr(ri, "load_seed", lambda: {"exact": {}, "patterns": {}, "regex": []})
    monkeypatch.setattr(ri, "_ask_llm",
                        lambda items: {x: "Retention 99.9%" for x in items})
    monkeypatch.setattr(ri, "_ask_one", lambda t: {t: "Retention 99.9%"})
    out = ri.translate_html("<p>保留比例 32,747 / 113,851</p>", cache={})
    assert "保留比例 32,747 / 113,851" in out, "数字不符的译文不该被采用"


def test_report_i18n_reuses_cache_without_calling_model(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """同一句必须永远同一个译法：第二次渲染不许再问模型。"""
    from cosmx_platform.services import report_i18n as ri

    monkeypatch.setattr(ri, "_cache_path", lambda: tmp_path / "c.json")
    monkeypatch.setattr(ri, "load_seed", lambda: {"exact": {}, "patterns": {}, "regex": []})
    monkeypatch.setattr(ri, "load_seed", lambda: {"exact": {}, "patterns": {}, "regex": []})
    calls: list[int] = []

    def fake(items):  # noqa: ANN001
        calls.append(len(items))
        return {x: "EN<" + x + ">" for x in items}

    monkeypatch.setattr(ri, "_ask_llm", fake)
    monkeypatch.setattr(ri, "_ask_one", lambda t: {t: "EN<" + t + ">"})
    ri.translate_html("<p>概览</p>", cache={})
    first = len(calls)
    out = ri.translate_html("<p>概览</p>", cache={})   # 重新读缓存
    assert "EN<概览>" in out
    assert len(calls) == first, "缓存命中时不应再请求模型"


def test_report_english_language_switch(
        repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """配置里选 en，出报告就该是英文——这条以前是坏的（模板全中文硬编码）。"""
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod
    from cosmx_platform.services import report_i18n as ri

    cfg = load_analysis_config().model_dump(mode="json")
    cfg["language"] = "en"
    rec = repo.create_run("en_rep", ["s1"], cfg)
    home = tmp_path / "home"
    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(ri, "_cache_path", lambda: tmp_path / "config" / "c.json")
    # 假翻译器必须保住原文数字，否则会被「数字不符」校验拦下来（那是另一条测试的事）
    def fake(items):  # noqa: ANN001
        return {x: ("[EN] " + " ".join(re.findall(r"\d+(?:\.\d+)?", x))).strip()
                for x in items}

    monkeypatch.setattr(ri, "_ask_llm", fake)
    monkeypatch.setattr(ri, "_ask_one",
                        lambda t: {t: ("[EN] " + " ".join(re.findall(r"\d+(?:\.\d+)?", t))).strip()})

    html = render_report(rec).read_text(encoding="utf-8")
    assert ri.stats(html)["chinese_nodes"] == 0, "英文报告里不该再有成段中文"
    assert "[EN]" in html


def test_report_language_follows_interface_not_a_param() -> None:
    """报告语言跟着界面走，不作为参数暴露给用户。

    曾经加过「报告语言」下拉，等于让用户在一个已经选了语言界面的产品里
    再选一次语言——两处可能不一致，还会让人以为报告语言是独立配置。
    现在的口径：界面中文 → 中文报告，界面 English → 英文报告。
    """
    root = Path(__file__).resolve().parents[1]
    html = (root / "src" / "cosmx_platform" / "static" / "app.html").read_text(encoding="utf-8")
    yaml = (root / "config" / "param_schema.yaml").read_text(encoding="utf-8")
    # 参数界面里不该再有报告语言
    assert "报告语言" not in yaml
    # 建任务时把当前界面语言写进配置
    assert "cfg.language=LANG" in html
    # 打开/下载报告都把当前语言带给 URL（服务端缺该语言版本时现场生成）
    assert "'/reports/'+encodeURIComponent(id)+'?language='+encodeURIComponent(LANG)" in html
    assert "'/download?language='+encodeURIComponent(LANG)" in html
    # 打开报告必须是同步跳转：先 await 再开新窗口会被弹窗拦截（表现为「点了没反映」）
    assert "function openReport(){" in html
    assert "async function openReport()" not in html
    # 不再有独立的「English 报告」按钮
    assert "exportEnglishReport" not in html


def test_get_report_picks_language_file(
        repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """接口按 ?language 取对应文件，没有英文版时退回中文，不能 404。"""
    rec = repo.create_run("lang_rep", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    rd = home / "runs" / "lang_rep"
    rd.mkdir(parents=True)
    (rd / f"report_r{rec.revision}.html").write_text("<p>中文版</p>", encoding="utf-8")
    monkeypatch.setattr(main_mod, "_settings", type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    c = TestClient(app)
    assert "中文版" in c.get("/api/v1/reports/lang_rep").text
    # 英文版还没生成：退回中文而不是报错
    assert "中文版" in c.get("/api/v1/reports/lang_rep?language=en").text
    (rd / f"report_r{rec.revision}_en.html").write_text("<p>EN</p>", encoding="utf-8")
    assert "EN" in c.get("/api/v1/reports/lang_rep?language=en").text


def test_workspace_lists_outputs_for_gallery(ws_home: Path) -> None:
    """对话画的图要能在工作区里翻到：按图优先、新的在前。"""
    from cosmx_platform.services import workspace

    out = ws_home / "runs" / "ws1" / "workspace"
    out.mkdir(parents=True)
    (out / "a.png").write_bytes(b"x")
    (out / "a.pdf").write_bytes(b"x")
    (out / "saved.csv").write_text("a\n1\n", encoding="utf-8")
    got = workspace.list_outputs("ws1")
    # 本轮产物只列 workspace/ 下的新结果（图、PDF、另存 CSV 都算）
    assert got["n_figures"] == 1
    assert {o["kind"] for o in got["outputs"]} == {"png", "pdf", "csv"}
    assert all(o["group"] == "workspace" for o in got["outputs"])


def test_workspace_outputs_api(ws_home: Path, repo: SqliteRepo) -> None:
    c = TestClient(app)
    (ws_home / "runs" / "ws1" / "workspace").mkdir(parents=True, exist_ok=True)
    (ws_home / "runs" / "ws1" / "workspace" / "fig.png").write_bytes(b"x")
    r = c.get("/api/v1/runs/ws1/workspace/outputs")
    assert r.status_code == 200 and r.json()["n_figures"] == 1
    assert c.get("/api/v1/runs/__nope__/workspace/outputs").status_code == 404


def test_workspace_files_api_hides_internal_json(ws_home: Path) -> None:
    """工作台文件预览列出图/表/PDF 等可见文件，内部 JSON 不列。"""
    run = ws_home / "runs" / "ws1"
    (run / "modules" / "x" / "job").mkdir(parents=True)
    (run / "p1" / "qc.json").write_text("{}", encoding="utf-8")
    (run / "modules" / "x" / "job" / "fig.png").write_bytes(b"x")
    got = TestClient(app).get("/api/v1/runs/ws1/workspace/files")
    assert got.status_code == 200
    rows = {r["rel"]: r for r in got.json()["files"]}
    assert "p1/qc.json" not in rows, "内部 JSON 不应出现在工作台文件列表"
    assert rows["modules/x/job/fig.png"]["dir"] == "modules/x/job"
    assert rows["p1/celltype_counts.csv"]["kind"] == "csv"


def test_internal_json_not_exposed_by_module_and_joint_endpoints(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """JSON 属内部文件：模块/联合的文件接口、下载包都不暴露，交互图数据走专用接口。"""
    import io
    import zipfile

    from cosmx_platform.services import joint, modules

    c = TestClient(app)
    art = tmp_path / "job"
    art.mkdir()
    (art / "fig.png").write_bytes(b"x")
    (art / "gene_expression.json").write_text('{"genes": []}', encoding="utf-8")
    (art / "de_summary.json").write_text("{}", encoding="utf-8")
    monkeypatch.setattr(modules, "job_detail", lambda jid: {"job_id": jid,
                                                            "module_id": "gene_expr"})
    monkeypatch.setattr(modules, "artifact_dir", lambda job: art)
    for name in ("gene_expression.json", "de_summary.json"):
        assert c.get("/api/v1/modules/jobs/j1/file", params={"name": name}).status_code == 404
    r = c.get("/api/v1/modules/jobs/j1/gene_expression")
    assert r.status_code == 200 and r.json() == {"genes": []}
    r = c.get("/api/v1/modules/jobs/j1/package")
    assert r.status_code == 200
    names = zipfile.ZipFile(io.BytesIO(r.content)).namelist()
    assert any(n.endswith("fig.png") for n in names)
    assert not any(n.endswith(".json") for n in names)

    d = tmp_path / "joint1"
    d.mkdir()
    (d / "pairs.csv").write_text("a,b\n1,2\n", encoding="utf-8")
    (d / "joint_summary.json").write_text(
        '{"files": ["pairs.csv", "joint_summary.json"]}', encoding="utf-8")
    (d / "job.json").write_text('{"status": "DONE"}', encoding="utf-8")
    monkeypatch.setattr(joint, "_job_dir", lambda jid: d if jid == "joint1" else None)
    assert joint.get("joint1")["files"] == ["pairs.csv"]
    z = joint.package("joint1")
    assert zipfile.ZipFile(z).namelist() == ["pairs.csv"]
    assert c.get("/api/v1/joint/joint1/file/joint_summary.json").status_code == 404
    assert c.get("/api/v1/joint/joint1/file/pairs.csv").status_code == 200


def test_web_ui_has_no_raw_json_controls() -> None:
    """蛋白任务的「原始 JSON」按钮等内部 JSON 展示入口必须移除。"""
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    assert "原始 JSON" not in html and "Raw JSON" not in html
    # 模块结果与工作台列表不再展示 JSON 文件
    assert "f.kind!=='json'" in html
    assert "!/\\.json$/i.test(f.name||f)" in html
    assert "!/\\.json$/i.test(n)" in html


def test_workspace_ui_previews_only_tables_and_figures() -> None:
    """工作台只预览结果表格与图片，其它文件不进列表也不预览。"""
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    assert "/workspace/files" in html
    assert "function wsPreviewRaw(" in html
    assert "${T('上级目录','Parent')}" in html
    # 过滤集合只允许表格和图片；PDF/文本预览分支已移除
    assert "['csv','tsv','png','jpg','jpeg','svg','webp','pdf']" in html
    assert "ext==='pdf'" in html
    assert "(await fetch(url)).text()" not in html
    # 对话页打开时主动加载，不能等用户先去结果页
    # 对话页打开时一次性载入所有面板；后续加了下文同步，按片段断言（避免改一行就断）
    assert "if(target==='dialog'){" in html
    assert "loadCapabilities();loadDialogRuns();wsLoadTables();dlgSetCtx(dlgCtx);" in html


def test_workspace_ui_has_output_gallery() -> None:
    """工作台要展示任务下所有图，并能预览、引用到对话。"""
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    for token in ('id="wsPaneOutputs"', 'id="wsOutCount"', "function wsTab(",
                  "function wsLoadOutputs(", "/workspace/outputs", 'id="wsOutFilter"',
                  "function wsPreviewOutput(", "function wsRenderOutputs(",
                  'id="wsOutPreview"', 'id="wsOutInfo"', "addRef('image',"):
        assert token in html, f"工作台产物视图缺少 {token}"
    # 右侧只保留任务进度，原先的图片/文件页签要撤掉
    assert 'data-pane="figs"' not in html and 'data-pane="files"' not in html
    assert 'id="dlgPane-progress"' in html


def test_chat_tool_round_budget_is_enough_and_degrades() -> None:
    """改一张图要「找表→出图→调参再画」三步，轮次上限不能卡在 4。

    而且用完轮次时不能只丢一句报错：图可能已经画好了，必须再问一次模型，
    让它把已完成的部分说清楚（否则用户以为白点了）。
    """
    from cosmx_platform.services import dialog as dialog_mod

    assert dialog_mod.MAX_TOOL_ROUNDS >= 6
    src = Path(dialog_mod.__file__).read_text(encoding="utf-8")
    assert "不要再调用工具" in src, "超限时应有一次不带工具的收尾回答"
    assert '"stopped_by": "tool_round_limit"' in src


def test_chat_can_preview_files_inline() -> None:
    """对话里提到的文件要能点开就地预览。

    模型回答时常直接写 `modules/ora_enrich/<job>/ora_results.csv`，不转成链接的话
    用户只能去「结果文件」长列表里翻同一个名字——这正是「看不到产物」的来源。
    """
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    for token in ('id="pvModal"', 'id="pvBody"', "function previewFile(",
                  "function linkPaths(", 'class="filelink"', "const FILE_RE="):
        assert token in html, f"文件预览缺少 {token}"
    # 只预览图与表格；PDF/文本一律不预览
    assert "ext==='csv'" in html and "ext==='pdf'" in html
    assert "This format is not previewed" in html
    # 助手气泡走链接化，用户自己说的话不处理（避免把用户文本当路径）
    assert "who==='me'?esc(text):linkPaths(esc(text))" in html


def test_report_renders_calibration_subsection(repo: SqliteRepo,
                                              monkeypatch: pytest.MonkeyPatch,
                                              tmp_path: Path) -> None:
    """跑过注释标定的任务：第 4 章要带「阈值标定」小节，且两种阈值的结论都要说清。"""
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("calib_rep", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    job = home / "runs" / "calib_rep" / "modules" / "annot_calib" / "job_calib"
    job.mkdir(parents=True)
    (job / "calib_summary.json").write_text(json.dumps({
        "source": "cluster_scores.csv", "n_clusters_resolved": 8,
        "current_min_margin": 0.25, "suggested_min_margin": 0.25,
        "threshold_binding": False, "min_margin_observed": 0.2957,
        "natural_gap": {"low": 0.3, "high": 0.34, "width": 0.04, "index": 3},
        "at_current": {"n_clusters_resolved": 7, "pct_cells_resolved": 100.0},
        "at_suggested": {"n_clusters_resolved": 7, "pct_cells_resolved": 100.0},
        "marker_expr": {
            "current_min_marker_expr": 1.0, "min_markers": 2,
            "at_current": {"usable_markers": 28, "n_types_assayable": 5,
                           "not_assayable": ["B", "Plasma", "T_NK"]},
            "conclusion_ceiling": 4.9, "headroom": 3.9,
            "ceiling_is_scan_limit": True, "first_lost_above": None,
            "regain_below": [{"type": "Plasma", "becomes_assayable_at": 0.5}],
        },
    }), encoding="utf-8")

    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())

    html = render_report(rec).read_text(encoding="utf-8")
    assert "阈值标定：这两个数到底改变了什么" in html
    assert "非约束" in html and "0.2957" in html
    # 「扫到上界都没掉类」不能被写成一个具体临界值
    assert "扫描区间内再往上调，没有任何谱系掉出" in html
    assert "降到 0.5 及以下 Plasma 才重新可判定" in html
    assert "job_calib" in html


# ---------------------------------------------------------------------------
# ORA 富集模块
# ---------------------------------------------------------------------------
def test_ora_module_registered() -> None:
    """模块目录登记：分类、脚本名、summary 名、以及几个决定口径的参数默认值。"""
    from cosmx_platform.services.modules import MODULES

    m = MODULES["ora_enrich"]
    assert m["category"] == "差异"
    assert m["script"] == "ora_enrich.py" and m["summary"] == "ora_summary.json"
    keys = {p["key"]: p for p in m["params"]}
    # 背景由 h5ad 的 panel 决定，不允许用户改成「全基因组」之类的数字
    assert "background" not in keys and "n_background" not in keys
    # 0 = 按 panel 自适应：1K panel 上硬卡 5 会让结果一条都报不出来
    assert keys["min_cover"]["default"] == 0
    assert keys["min_overlap"]["default"] == 3


def test_ora_args_prefer_custom_gene_list(tmp_path: Path) -> None:
    """填了基因列表就用列表，且 --genes 只出现一次（_flags 不能再转发一遍）。"""
    from cosmx_platform.services import modules as mod

    spec = mod.MODULES["ora_enrich"]
    out = str(tmp_path / "o")
    args = mod._build_args("ora_enrich", spec,
                           {"h5ad": "/r/p1/adata_p1.h5ad", "run_dir": str(tmp_path)},
                           {"genes": "CD3D,CD3E,TRAC"}, out)
    assert args.count("--genes") == 1
    assert args[args.index("--genes") + 1] == "CD3D,CD3E,TRAC"
    assert "--de" not in args
    assert args[args.index("--h5ad") + 1].endswith("adata_p1.h5ad")


def test_ora_args_fall_back_to_latest_between_csv(tmp_path: Path) -> None:
    """留空基因列表时自动接最近一次样本间差异的表（按落盘时间，不按 job 名）。"""
    from cosmx_platform.services import modules as mod

    base = tmp_path / "modules" / "de_between"
    old = base / "job_old"
    new = base / "job_new"
    old.mkdir(parents=True)
    new.mkdir(parents=True)
    (old / "de_between.csv").write_text("gene,logFC\nA,1\n", encoding="utf-8")
    import os
    import time

    (new / "de_between.csv").write_text("gene,logFC\nB,2\n", encoding="utf-8")
    # 显式拉开 mtime，避免同一秒内两次写入导致排序不确定
    os.utime(old / "de_between.csv", (time.time() - 100, time.time() - 100))

    spec = mod.MODULES["ora_enrich"]
    args = mod._build_args("ora_enrich", spec,
                           {"h5ad": "/r/p1/adata_p1.h5ad", "run_dir": str(tmp_path)},
                           {}, str(tmp_path / "o"))
    assert "--genes" not in args
    assert args[args.index("--de") + 1] == str(new / "de_between.csv")


def test_ora_args_without_any_input_says_what_to_do(tmp_path: Path) -> None:
    """既没填列表、也没跑过样本间差异：立刻报错并说清两条出路。"""
    from cosmx_platform.services import modules as mod

    with pytest.raises(ValueError) as ei:
        mod._build_args("ora_enrich", mod.MODULES["ora_enrich"],
                        {"h5ad": "/r/p1/adata_p1.h5ad", "run_dir": str(tmp_path)},
                        {}, str(tmp_path / "o"))
    msg = str(ei.value)
    assert "样本间差异" in msg and "自定义基因列表" in msg


def test_ora_script_background_is_panel_and_flags_weak_input() -> None:
    """脚本口径（真跑一遍，缺依赖就跳过）：背景=panel 基因数、覆盖不足不报 p、
    退化输入被标注成 fallback_top_effect。"""
    ad = pytest.importorskip("anndata")
    import subprocess
    import sys

    import numpy as np
    import pandas as pd

    root = Path(__file__).resolve().parents[1]
    script = root / "remote_scripts" / "ora_enrich.py"
    if not script.exists():
        pytest.skip("ora_enrich.py 不在仓库里")

    real = ["CD3D", "CD3E", "CD2", "TRAC", "LCK", "GZMB", "NKG7", "PRF1", "GNLY",
            "MS4A1", "CD79A", "COL1A1", "DCN", "EPCAM", "KRT8", "CD68", "LYZ",
            "C1QA", "HLA-DRA", "MKI67", "TOP2A"]
    genes = list(dict.fromkeys(real)) + [f"G{i}" for i in range(1000 - len(real))]
    rng = np.random.default_rng(0)
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        h5 = tmp / "adata_p1.h5ad"
        ad.AnnData(X=rng.random((20, len(genes)), dtype="float32"),
                   obs=pd.DataFrame(index=[f"c{i}" for i in range(20)]),
                   var=pd.DataFrame(index=sorted(genes))).write_h5ad(h5)
        de = tmp / "de_between.csv"
        pd.DataFrame({"gene": sorted(genes),
                      "logFC": rng.normal(0, 0.6, len(genes)),
                      "qval": rng.random(len(genes))}).to_csv(de, index=False)

        def run(tag: str, extra: list[str]) -> tuple[int, dict]:
            o = tmp / tag
            r = subprocess.run([sys.executable, str(script), "--h5ad", str(h5),
                                "--out", str(o)] + extra,
                               capture_output=True, text=True, encoding="utf-8",
                               errors="replace")
            s = o / "ora_summary.json"
            return r.returncode, (json.loads(s.read_text(encoding="utf-8"))
                                  if s.exists() else {})

        rc, s1 = run("ok", ["--de", str(de)])
        assert rc == 0, s1
        assert s1["background"]["n_panel"] == 1000
        # 1K panel 上覆盖门槛要自动降到 3，并如实记录「这是自适应的」
        assert s1["thresholds"]["min_cover"] == 3
        assert s1["thresholds"]["min_cover_auto"] is True
        # 覆盖体检要给出「多少条测得出来」，不能只给一句结论
        cov = s1["coverage"]
        assert cov["n_sets"] == s1["n_sets"]
        assert cov["n_testable"] == s1["n_tested"]
        assert 0 <= cov["testable_frac"] <= 1
        # 覆盖不足 / 命中不足的通路一律没有 p 值
        res = pd.read_csv(tmp / "ok" / "ora_results.csv")
        bad = res[res["status"] != "tested"]
        assert bad["pval"].isna().all()
        assert s1["n_undercovered"] == len(s1["undercovered"])

        # 显式给门槛时不能被自适应覆盖掉
        rc3, s3 = run("fixed", ["--de", str(de), "--min-cover", "5"])
        assert rc3 == 0
        assert s3["thresholds"]["min_cover"] == 5
        assert s3["thresholds"]["min_cover_auto"] is False

        # 阈值严到不可能有基因过线 → 必须标注是退化输入
        rc2, s2 = run("fb", ["--de", str(de), "--q", "1e-12", "--lfc", "99"])
        assert rc2 == 0
        assert s2["input"]["mode"] == "fallback_top_effect"



def test_celltypist_custom_model_registry(tmp_path: Path, monkeypatch
                                         ) -> None:
    """自定义模型的登记、去重、重叠率判定与路径约束。

    三个关键点：① .pkl 之外的文件不收；② 同一 sha256 不重复登记；
    ③ 重叠率低于门槛时必须 usable=False 并给出原因（否则会拿全转录组模型
    去套 1K panel，跑出一堆随机标签）。
    """
    from cosmx_platform.services import celltypist_models as ct

    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(ct, "models_dir", lambda: (home / "celltypist_models"))
    (home / "celltypist_models").mkdir(parents=True, exist_ok=True)

    bad = tmp_path / "notamodel.txt"
    bad.write_bytes(b"x")
    with pytest.raises(ValueError, match=r"\.pkl"):
        ct.save_upload(bad, "notamodel.txt")

    pkl = tmp_path / "my_model.pkl"
    pkl.write_bytes(b"not a real pickle")
    rec = ct.save_upload(pkl, "my_model.pkl", note="胃")
    assert rec["id"] and rec["name"] == "my_model.pkl"
    assert rec["n_features"] == 0          # 读不出属性也不该让登记失败
    assert ct.get_model(rec["id"]) is not None
    assert ct.model_path(rec["id"]).is_file()

    # 同内容重复上传 → 复用同一条记录
    again = tmp_path / "my_model_copy.pkl"
    again.write_bytes(b"not a real pickle")
    dup = ct.save_upload(again, "my_model_copy.pkl")
    assert dup["id"] == rec["id"]
    assert len(ct.list_models()) == 1

    ov = ct.overlap(rec["id"], ["CD3D", "CD3E", "CD68"])
    assert ov["usable"] is False and "重叠" in ov["reason"]

    ct.delete_model(rec["id"])
    assert ct.list_models() == []
    with pytest.raises(ValueError):
        ct.overlap(rec["id"], [])


def test_custom_model_card_is_next_to_transfer_and_survives_rebuild() -> None:
    """自定义模型卡要贴着「参考转移」参数，且重建参数面板时不能被销毁。

    它被挪进 #configPanel 内部，如果 loadSchema 直接 innerHTML=，整块会被替换掉，
    切一次语言卡片就没了。
    """
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    assert 'data-sec="${key}"' in html          # 参数卡带段名，才能定位 transfer
    assert "function placeCtModelCard(" in html
    assert 'document.querySelector(\'#configPanel .card[data-sec="transfer"]\')' in html
    # 并入「参考转移」面板内部（append），不是一个独立卡片
    assert "anchor.appendChild(card);          // 并进「参考转移」面板内部" in html
    assert 'id="ctModelCard.ct-sub"' in html or "#ctModelCard.ct-sub" in html
    assert "const ctCard=$('ctModelCard');if(ctCard)ctCard.remove();" in html
    assert "function renderCtCard(" in html and "function uploadCtModel(" in html
    # 卡片必须由 JS 生成：静态 HTML 里出现 ${T(...)} 会原样显示成乱码
    import re as _re
    static = _re.sub(r"<script[\s\S]*?</script>", "", html)
    assert "${T(" not in static


def test_transfer_stage_prefers_local_model() -> None:
    """配了 local_model 就完全绕过图谱解析，直接把路径当 --model 传下去。"""
    from cosmx_platform.services.stages import STAGES

    cfg = type("C", (), {
        "transfer": {"enabled": True, "model": "auto", "local_model": "D:/m/x.pkl"},
        "annotate": {}, "qc": {}, "adjudicate": {}, "stability": {},
    })()
    args = STAGES["transfer"].args(cfg, {"h5ad": "x.h5ad", "run_dir": "r"})
    assert any(str(a).endswith("x.pkl") for a in args)
    # 没有 local_model 时仍然走图谱解析（不返回本地路径）
    cfg2 = type("C", (), {
        "transfer": {"enabled": True, "model": "auto"},
        "annotate": {}, "qc": {}, "adjudicate": {}, "stability": {},
    })()
    args2 = STAGES["transfer"].args(cfg2, {"h5ad": "x.h5ad", "run_dir": "r",
                                          "organism": "human"})
    assert not any("x.pkl" in str(a) for a in args2)


def test_celltypist_custom_model_registry(tmp_path: Path, monkeypatch
                                         ) -> None:
    """自定义模型的登记、去重、重叠率判定与路径约束。

    三个关键点：① .pkl 之外的文件不收；② 同一 sha256 不重复登记；
    ③ 重叠率低于门槛时必须 usable=False 并给出原因（否则会拿全转录组模型
    去套 1K panel，跑出一堆随机标签）。
    """
    from cosmx_platform.services import celltypist_models as ct

    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(ct, "models_dir", lambda: (home / "celltypist_models"))
    (home / "celltypist_models").mkdir(parents=True, exist_ok=True)

    bad = tmp_path / "notamodel.txt"
    bad.write_bytes(b"x")
    with pytest.raises(ValueError, match=r"\.pkl"):
        ct.save_upload(bad, "notamodel.txt")

    pkl = tmp_path / "my_model.pkl"
    pkl.write_bytes(b"not a real pickle")
    rec = ct.save_upload(pkl, "my_model.pkl", note="胃")
    assert rec["id"] and rec["name"] == "my_model.pkl"
    assert rec["n_features"] == 0          # 读不出属性也不该让登记失败
    assert ct.get_model(rec["id"]) is not None
    assert ct.model_path(rec["id"]).is_file()

    # 同内容重复上传 → 复用同一条记录
    again = tmp_path / "my_model_copy.pkl"
    again.write_bytes(b"not a real pickle")
    dup = ct.save_upload(again, "my_model_copy.pkl")
    assert dup["id"] == rec["id"]
    assert len(ct.list_models()) == 1

    ov = ct.overlap(rec["id"], ["CD3D", "CD3E", "CD68"])
    assert ov["usable"] is False and "重叠" in ov["reason"]

    ct.delete_model(rec["id"])
    assert ct.list_models() == []
    with pytest.raises(ValueError):
        ct.overlap(rec["id"], [])




def test_report_renders_reference_check_block(repo: SqliteRepo,
                                              monkeypatch: pytest.MonkeyPatch,
                                              tmp_path: Path) -> None:
    """有同平台参考核对产物时，注释章末尾要出现核对小节，且写明不参与裁决。"""
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("ref_rep", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    run = home / "runs" / "ref_rep"
    run.mkdir(parents=True)
    (run / "reference_check.json").write_text(json.dumps({
        "profile_file": "Kidney_1k.profiles.csv", "n_types": 34, "scale": "log1p",
        "coverage": {"n_shared": 849, "n_panel": 1000, "pct": 84.9},
        "clusters": [{"leiden": "0", "n": 100, "top": "Distinct proximal tubule A",
                      "r": 0.63, "gap": 0.02, "coarse": "Epithelial",
                      "marker": "Epithelial", "agree": True}],
        "agreement": {"n": 1, "hit": 1}, "verdict": "coarse_only",
    }, ensure_ascii=False), encoding="utf-8")

    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())

    html = report_mod.render_report(rec).read_text(encoding="utf-8")
    assert "同平台参考核对" in html and "不参与裁决" in html
    assert "Distinct proximal tubule A" in html and "84.9%" in html


def test_report_renders_posterior_block(repo: SqliteRepo,
                                        monkeypatch: pytest.MonkeyPatch,
                                        tmp_path: Path) -> None:
    """有生成模型后验产物时，报告要出现「实验性、不参与裁决」的小节。"""
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("post_rep", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    run = home / "runs" / "post_rep"
    run.mkdir(parents=True)
    (run / "posterior_typing.json").write_text(json.dumps({
        "profile_file": "Kidney_1k.profiles.csv", "n_types": 34,
        "model_note": "多项分布 + 背景扣除",
        "background": {"pct_ctrl_median": 1.5},
        "coverage": {"n_shared": 849, "n_panel": 1000, "pct": 84.9},
        "posterior": {"median_max": 0.999, "pct_ge_0_8": 86.6,
                      "cluster_purity_median": 0.62},
        "clusters": [{"leiden": "0", "n": 100, "top": "Proximal tubule",
                      "posterior": 0.66, "gap": 0.55, "purity": 0.67,
                      "coarse": "Epithelial", "marker": "Epithelial", "agree": True}],
        "agreement": {"n": 1, "hit": 1},
    }, ensure_ascii=False), encoding="utf-8")

    monkeypatch.setattr(report_mod, "run_dir_path", lambda rid, _s=None: home / "runs" / rid)
    monkeypatch.setattr(report_mod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())
    monkeypatch.setattr(cfgmod, "get_settings", lambda: type(
        "S", (), {"home": home, "config_dir": tmp_path / "config", "ssh_password": ""})())

    html = report_mod.render_report(rec).read_text(encoding="utf-8")
    assert "生成模型后验" in html and "不参与裁决" in html
    assert "簇内纯度" in html and "不要拿单细胞后验阈值当判据" in html


def test_lineage_confidence_combines_three_sources() -> None:
    """三层证据的合并规则：一致才算支持，全不一致是冲突，一对一错是 mixed。

    不做多数投票——三种方法证据强度不同（marker 直接、相关性排序弱、后验受
    profile 共线性影响），票数相等不代表可信。
    """
    from cosmx_platform.services.lineage import combine, coarse

    assert coarse("Plasmacytoid dendritic cell") == "Myeloid"   # 别被 "plasma" 骗
    assert coarse("plasma cell") == "Plasma"
    assert combine("Epithelial", ["Epithelial", "Epithelial"]) == "supported"
    assert combine("Epithelial", ["T_NK", "T_NK"]) == "conflict"
    assert combine("Epithelial", ["Epithelial", "T_NK"]) == "mixed"
    assert combine("Unresolved", ["T_NK"]) == "unassigned"
    assert combine("Epithelial", []) == "unverified"


def test_posterior_reads_counts_layer_for_integrated_runs(tmp_path, monkeypatch) -> None:
    """整合任务没有 p1：生成模型要从联合对象的 layers["counts"] 取原始计数。

    联合对象的 X 是 scale 之后的（含负值），把它当 counts 会算出负期望；旧整合
    产物没有 counts 层时必须明确报错，而不是悄悄用错矩阵。
    """
    import importlib.util
    import numpy as np
    import anndata as ad
    import scipy.sparse as sp

    path = Path(__file__).resolve().parents[1] / "scripts" / "posterior_typing.py"
    spec = importlib.util.spec_from_file_location("_posterior_probe", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    run = tmp_path / "r1"
    (run / "integration").mkdir(parents=True)
    counts = sp.csr_matrix(np.array([[3, 0, 7], [0, 5, 0]], dtype=np.float32))
    a = ad.AnnData(X=counts.astype(np.float32).toarray())
    a.layers["counts"] = counts
    a.obs["leiden"] = ["0", "1"]
    a.obs["pct_ctrl"] = [1.0, 2.0]
    a.write_h5ad(run / "integration" / "adata_integrated.h5ad")

    monkeypatch.setattr("cosmx_platform.services.objects.master_h5ad",
                        lambda rd: str(Path(rd) / "integration" / "adata_integrated.h5ad"))
    X, obs, genes, source = mod.load_counts(run)
    assert "counts" in source and X.shape == (2, 3)
    assert float(X.sum()) == 15.0                    # 取的是 counts，不是 scale 后的值

    # 没有 counts 层的旧产物：必须明确报错
    b = ad.AnnData(X=np.array([[1.0, -2.0, 3.0]]))
    b.obs["leiden"] = ["0"]
    b.write_h5ad(run / "integration" / "adata_integrated.h5ad")
    with pytest.raises(SystemExit):
        mod.load_counts(run)


def test_pick_profiles_matches_tissue_and_panel(tmp_path, monkeypatch) -> None:
    """挑 profile：先按组织（文件名），再按 panel 规模取最接近的。

    挑错不参与结论（报告里会写出 profile 文件名），但挑错会让核对白跑，
    所以组织优先、规模次之。
    """
    from cosmx_platform.services import reference_evidence as rv

    d = tmp_path / "ref_profiles"
    d.mkdir()
    (d / "Kidney_1k.profiles.csv").write_text("gene,a\nA,1\n", encoding="utf-8")
    (d / "Kidney_6k.profiles.csv").write_text("gene,a\nA,1\n", encoding="utf-8")
    (d / "Lung_1k.profiles.csv").write_text("gene,a\nA,1\n", encoding="utf-8")
    monkeypatch.setattr(rv, "get_settings", lambda: type("S", (), {"config_dir": tmp_path})())

    assert rv.pick_profiles("kidney", 1000).name == "Kidney_1k.profiles.csv"
    assert rv.pick_profiles("kidney", 6000).name == "Kidney_6k.profiles.csv"
    # 组织没有对应 profile 时不做（返回 None）：不能拿别的组织的 profile 硬套。
    # Phase 0 实测 Kidney_1k 套 6K 人脑，脑簇全被判成肾小管段。
    assert rv.pick_profiles("spleen", 1000) is None
    assert rv.pick_profiles("brain", 6000) is None
    # 未登记组织（空串）时仍按规模挑最接近的
    assert rv.pick_profiles("", 1000).name.endswith("1k.profiles.csv")
    # 目录里什么都没有 → None（报告里就不出这节）
    (d / "Kidney_1k.profiles.csv").unlink()
    (d / "Kidney_6k.profiles.csv").unlink()
    (d / "Lung_1k.profiles.csv").unlink()
    assert rv.pick_profiles("kidney", 1000) is None
    assert rv.run_checks("r", tmp_path, "kidney")["B"] == "no_profile"


def test_evaluate_stage_passes_qc_summary(tmp_path) -> None:
    """评估阶段要把质控摘要传给脚本，闸门才能与质控章同一口径。

    以前评估自己按主样本原始细胞算中位 counts，质控章按质控后加权算，
    两个数字并排出现时读者无从判断哪个是结论。
    """
    from cosmx_platform.config import load_analysis_config
    from cosmx_platform.services.stages import STAGES

    rd = tmp_path / "run"
    (rd / "integration").mkdir(parents=True)
    (rd / "integration" / "qc_summary.json").write_text("{}", encoding="utf-8")
    args = STAGES["evaluate"].args(load_analysis_config(),
                                   {"run_dir": str(rd), "dataset_path": "D"})
    assert "--qc-summary" in args
    assert args[args.index("--qc-summary") + 1].endswith("qc_summary.json")

    # 没有任何质控摘要时不能凭空加参数（脚本会退回本地计算）
    rd2 = tmp_path / "run2"
    rd2.mkdir()
    args2 = STAGES["evaluate"].args(load_analysis_config(),
                                    {"run_dir": str(rd2), "dataset_path": "D"})
    assert "--qc-summary" not in args2


def test_evaluate_stage_passes_qc_summary(tmp_path) -> None:
    """评估阶段要把质控摘要传给脚本，闸门才能与质控章同一口径。

    以前评估自己按主样本原始细胞算中位 counts，质控章按质控后加权算，
    两个数字并排出现时读者无从判断哪个是结论。
    """
    from cosmx_platform.config import load_analysis_config
    from cosmx_platform.services.stages import STAGES

    rd = tmp_path / "run"
    (rd / "integration").mkdir(parents=True)
    (rd / "integration" / "qc_summary.json").write_text("{}", encoding="utf-8")
    args = STAGES["evaluate"].args(load_analysis_config(),
                                   {"run_dir": str(rd), "dataset_path": "D"})
    assert "--qc-summary" in args
    assert args[args.index("--qc-summary") + 1].endswith("qc_summary.json")

    # 没有任何质控摘要时不能凭空加参数（脚本会退回本地计算）
    rd2 = tmp_path / "run2"
    rd2.mkdir()
    args2 = STAGES["evaluate"].args(load_analysis_config(),
                                    {"run_dir": str(rd2), "dataset_path": "D"})
    assert "--qc-summary" not in args2


def test_report_i18n_structure_compare() -> None:
    """中英文结构对比：机翻只换文字，章节/图/表数量必须一致。

    这类不一致有两种成因——某版是旧模板渲染的（少新增章节），或者英文版仍残留
    中文。前者读者看到的是「英文版少了一节」，后者是「英文版里有中文」，处置
    完全不同，所以要分开判。
    """
    from cosmx_platform.services.report_i18n import compare, structure
    from cosmx_platform.services.report_i18n import stats

    zh = ('<h2>1. 数据</h2><h3>小节</h3><p class="small">说明</p>'
          '<table><tr><td>a</td></tr></table><figure><img src="data:image/png;base64,AA"></figure>')
    en = ('<h2>1. Data</h2><h3>Sub</h3><p class="small">note</p>'
          '<table><tr><td>a</td></tr></table><figure><img src="data:image/png;base64,AA"></figure>')
    assert structure(zh) == structure(en)
    assert compare(zh, en)["ok"] is True

    # 英文版少一节：报结构差异，而不是「翻译失败」
    shorter = '<h2>1. Data</h2><p class="small">note</p>'
    res = compare(zh, shorter)
    assert res["ok"] is False and "h3" in res["diffs"] or "table" in res["diffs"]

    # 结构相同但有中文残留：单独报
    leaky = en.replace("note", "说明")
    res2 = compare(zh, leaky)
    assert res2["ok"] is False and not res2["diffs"]
    assert stats(leaky)["chinese_nodes"] == 1


def test_report_i18n_structure_compare() -> None:
    """中英文结构对比：机翻只换文字，章节/图/表数量必须一致。

    这类不一致有两种成因——某版是旧模板渲染的（少新增章节），或者英文版仍残留
    中文。前者读者看到的是「英文版少了一节」，后者是「英文版里有中文」，处置
    完全不同，所以要分开判。
    """
    from cosmx_platform.services.report_i18n import compare, structure
    from cosmx_platform.services.report_i18n import stats

    zh = ('<h2>1. 数据</h2><h3>小节</h3><p class="small">说明</p>'
          '<table><tr><td>a</td></tr></table><figure><img src="data:image/png;base64,AA"></figure>')
    en = ('<h2>1. Data</h2><h3>Sub</h3><p class="small">note</p>'
          '<table><tr><td>a</td></tr></table><figure><img src="data:image/png;base64,AA"></figure>')
    assert structure(zh) == structure(en)
    assert compare(zh, en)["ok"] is True

    # 英文版少一节：报结构差异，而不是「翻译失败」
    shorter = '<h2>1. Data</h2><p class="small">note</p>'
    res = compare(zh, shorter)
    assert res["ok"] is False and "h3" in res["diffs"] or "table" in res["diffs"]

    # 结构相同但有中文残留：单独报
    leaky = en.replace("note", "说明")
    res2 = compare(zh, leaky)
    assert res2["ok"] is False and not res2["diffs"]
    assert stats(leaky)["chinese_nodes"] == 1


def test_marker_cover_line_separates_panel_and_whitelist() -> None:
    """「判不出来」的三种原因必须分开说：panel 没有、表达不足、白名单排除。

    混在一起时，读者会把「冻结白名单排除」读成「这个 panel 连内皮 marker 都没有」，
    进而怀疑数据或 panel 选择。
    """
    from cosmx_platform.services.report import _marker_cover_line

    ann = {"marker_coverage": {
        "Epithelial": {"requested": 8, "present": 8, "usable": 5, "missing": [],
                       "excluded": ""},
        "Plasma": {"requested": 6, "present": 4, "usable": 1,
                   "missing": ["SDC1", "DERL3"], "excluded": ""},
        "Endothelial": {"requested": 5, "present": 0, "usable": 0, "missing": [],
                        "excluded": "frozen_type_list"},
    }}
    line = _marker_cover_line(ann)
    assert "Epithelial 5/8" in line
    assert "Plasma" in line and "仅 1 个达可检出水平" in line and "SDC1" in line
    assert "冻结白名单" in line and "Endothelial" in line
    # 没有覆盖数据时不要编一句话
    assert _marker_cover_line({}) == ""


def test_marker_coverage_fields_from_annotate(tmp_path) -> None:
    """注释脚本要如实记录 requested / missing，否则报告无从解释 Unresolved。"""
    from pathlib import Path as _P

    src = _P(__file__).resolve().parents[2] / "code" / "cosmx_annotate.py"
    text = src.read_text(encoding="utf-8")
    assert "missing_in_panel" in text
    assert "marker_coverage" in text


def test_marker_cover_line_separates_panel_and_whitelist() -> None:
    """「判不出来」的三种原因必须分开说：panel 没有、表达不足、白名单排除。

    混在一起时，读者会把「冻结白名单排除」读成「这个 panel 连内皮 marker 都没有」，
    进而怀疑数据或 panel 选择。
    """
    from cosmx_platform.services.report import _marker_cover_line

    ann = {"marker_coverage": {
        "Epithelial": {"requested": 8, "present": 8, "usable": 5, "missing": [],
                       "excluded": ""},
        "Plasma": {"requested": 6, "present": 4, "usable": 1,
                   "missing": ["SDC1", "DERL3"], "excluded": ""},
        "Endothelial": {"requested": 5, "present": 0, "usable": 0, "missing": [],
                        "excluded": "frozen_type_list"},
    }}
    line = _marker_cover_line(ann)
    assert "Epithelial 5/8" in line
    assert "Plasma" in line and "仅 1 个达可检出水平" in line and "SDC1" in line
    assert "冻结白名单" in line and "Endothelial" in line
    # 没有覆盖数据时不要编一句话
    assert _marker_cover_line({}) == ""


def test_marker_coverage_fields_from_annotate(tmp_path) -> None:
    """注释脚本要如实记录 requested / missing，否则报告无从解释 Unresolved。"""
    from pathlib import Path as _P

    src = _P(__file__).resolve().parents[2] / "code" / "cosmx_annotate.py"
    text = src.read_text(encoding="utf-8")
    assert "missing_in_panel" in text
    assert "marker_coverage" in text


def test_module_finish_refreshes_existing_report(tmp_path, monkeypatch) -> None:
    """模块补跑后自动重出已有报告；没有报告文件的任务保持安静。"""
    from types import SimpleNamespace

    import cosmx_platform.services.report as report_mod
    from cosmx_platform.services import modules

    run = tmp_path / "r1"
    run.mkdir()
    monkeypatch.setattr(modules, "run_dir", lambda rid, st=None: run)
    monkeypatch.setattr(modules, "_repo", lambda: SimpleNamespace(
        get_run=lambda rid: {"run_id": rid}))
    called: list[str] = []
    monkeypatch.setattr(report_mod, "render_report", lambda rec: called.append(rec["run_id"]))
    # 尚无报告 → 不调渲染
    modules._refresh_report("r1")
    assert called == []
    # 已有报告 → 重出
    (run / "report_r1.html").write_text("<html></html>", encoding="utf-8")
    modules._refresh_report("r1")
    assert called == ["r1"]


def test_protein_results_show_separate_extension_runs_and_await_modules() -> None:
    """主任务结果页必须给出「该样本其他扩展分析」入口，且等模块声明到齐再渲染。"""
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    assert "await loadProtModules();   // 必须等扩展模块声明到齐再渲染结果" in html
    assert "该样本的其他扩展分析（单独运行）" in html
    assert "Other extension analyses for this sample (separate runs)" in html
    assert "protModLast[m.key]" in html and "x.j.sample||'')===(job.sample||'')" in html


def test_protein_warnings_have_english_templates() -> None:
    """英文界面不能把蛋白 QC 的中文 warnings 原样显示（含实时数字的句子按模板翻译）。"""
    html = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")
    assert "function protWarnText(" in html
    assert "Per-FOV signal is two-tier" in html
    assert "antibodies have bright tails not above the isotype" in html
    assert "Preview mode: evenly subsampled per FOV" in html
    assert "esc(protWarnText(w))" in html
    assert "cl.warnings||[]" in html


def test_tissue_lineage_overrides_apply_only_to_that_tissue() -> None:
    """组织特异 marker 覆盖：lymph_node 的 B/髓系/周细胞/上皮补 canonical marker，
    其它组织与不指定组织时行为不变（整体替换语义，不是追加）。"""
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "code"))
    import tissue_markers as tm

    ln = tm.lineages_for("human", "lymph_node")
    assert "BCL6" in ln["B"] and "CD19" in ln["B"]
    assert "CLEC4C" in ln["Myeloid"] and "APOE" in ln["Myeloid"]
    # pericyte 用特异性 marker 整体替换（不再含与平滑肌共享的 ACTA2/TAGLN）
    assert "NOTCH3" in ln["SmoothMuscle_Pericyte"]
    assert "ACTA2" not in ln["SmoothMuscle_Pericyte"]
    # Epithelial 不做覆盖：加 TFF3 会让 Epithelial 仅凭 2 个 marker 可判，
    # 在 FRC 簇（CDH1 相对富集）上误判成上皮
    assert ln["Epithelial"] == tm.lineages_for("human")["Epithelial"]
    # 别的组织和默认不沾：生发中心 marker 不进通用 B、各组织谱系集合不变
    assert "BCL6" not in tm.lineages_for("human")["B"]
    assert "BCL6" not in tm.lineages_for("human", "lung")["B"]
    assert set(tm.lineages_for("human", "lymph_node")) == set(tm.lineages_for("human"))


def test_report_shows_official_qc_reference_and_removal(
    repo: SqliteRepo, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """第 2 章展示官方分档参考 + 本次阈值/删除率；老任务缺新字段时按 qc 数值补算。"""
    from cosmx_platform import config as cfgmod
    from cosmx_platform.services import report as report_mod

    rec = repo.create_run("qc_band", ["s1"],
                          load_analysis_config().model_dump(mode="json"))
    home = tmp_path / "home"
    run = home / "runs" / "qc_band"
    (run / "p1").mkdir(parents=True)
    (run / "evaluation").mkdir(parents=True)
    (run / "p1" / "qc_summary.json").write_text(json.dumps({
        "n_cells_raw": 1000, "n_cells_kept": 900, "n_genes": 1000,
        "median_counts_raw": 52.0, "median_genes_raw": 35.0,
        "median_pct_ctrl": 1.2, "p95_pct_ctrl": 3.0,
        "thresholds": {"min_counts": 30, "min_genes": 20, "max_pct_ctrl": 5.0},
    }), encoding="utf-8")
    (run / "evaluation" / "evaluation.json").write_text(json.dumps({
        "overall_verdict": "REPORTABLE", "gates": [], "reasons": [],
    }), encoding="utf-8")
    monkeypatch.setattr(report_mod, "run_dir_path",
                        lambda rid, _s=None: home / "runs" / rid)
    stub = type("S", (), {"home": home, "config_dir": tmp_path / "config",
                          "ssh_password": ""})()
    monkeypatch.setattr(report_mod, "get_settings", lambda: stub)
    monkeypatch.setattr(cfgmod, "get_settings", lambda: stub)
    html = render_report(rec).read_text(encoding="utf-8")
    assert "官方参考" in html and "1K 档 20–50" in html
    assert "本次阈值 30，实际删除 10.0%。" in html
    assert "阈值与删除比例都在参考范围内" in html

    # 超出参考带（1K 档阈值 100、删除 20%）→ 如实写「都超出」，且不裁决阈值对错
    b = report_mod._qc_official_band({
        "n_genes": 1000, "thresholds": {"min_counts": 100},
        "n_cells_raw": 100, "n_cells_kept": 80,
    })
    assert b == {"min_counts": 100, "removal_pct": "20.0",
                 "in_band": False, "within_cap": False}
    # 很低的删除率保留两位小数（0.08% 不写成 0.1%）
    b2 = report_mod._qc_official_band({
        "panel_class": "6K", "official_qc_band": [50, 100],
        "thresholds": {"min_counts": 100}, "removal_share": 0.0008,
        "threshold_in_official_band": True, "removal_within_official_cap": True,
    })
    assert b2["removal_pct"] == "0.08" and b2["in_band"] and b2["within_cap"]
    assert report_mod._qc_official_band({}) is None

    from cosmx_platform.services import report_i18n
    cfgdir = tmp_path / "config"
    cfgdir.mkdir(parents=True, exist_ok=True)
    seed_src = Path(__file__).resolve().parents[1] / "config" / "report_i18n_seed.json"
    (cfgdir / "report_i18n_seed.json").write_text(
        seed_src.read_text(encoding="utf-8"), encoding="utf-8")
    en = report_i18n.translate_html(html)
    assert "Official reference" in en
    assert "This run used a threshold of 30 and removed 10.0% of cells." in en
    assert "Both the threshold and the removal share are within the reference range" in en
