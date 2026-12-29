"""End-to-end orchestration tests with a simulated analysis backend."""
from __future__ import annotations

from pathlib import Path

import pytest

from cosmx_platform.config import load_analysis_config
from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.services.runner import RunResult
from cosmx_platform.workers import worker as wk


class FakeRunner:
    """Records commands and returns scripted results."""

    def __init__(self, fail: set[str] | None = None,
                 not_implemented: set[str] | None = None) -> None:
        self.calls: list[tuple[str, list[str]]] = []
        self.fail = fail or set()
        self.not_impl = not_implemented or set()

    def execute(self, script: str, args: list[str], timeout: int = 7200) -> RunResult:
        self.calls.append((script, args))
        if script in self.not_impl:
            return RunResult(False, '{"status":"NOT_IMPLEMENTED"}', "", 42)
        if script in self.fail:
            return RunResult(False, "", f"boom in {script}", 1)
        return RunResult(True, "ok", "", 0)


@pytest.fixture
def repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SqliteRepo:
    r = SqliteRepo(tmp_path / "orch.db")
    cfg_dir = tmp_path / "config"
    cfg_dir.mkdir()
    import yaml as _yaml
    (cfg_dir / "base.yaml").write_text(
        _yaml.safe_dump({"analysis": {"remote_mode": False,
                                      "remote_data_root": "/remote/data",
                                      "remote_runs_root": "/remote/runs"}}),
        encoding="utf-8")
    monkeypatch.setattr(wk, "get_settings", lambda: type(
        "S", (), {"home": tmp_path, "config_dir": cfg_dir})())
    # 本地模式会先确认数据目录存在（缺了就 fail fast）；这里造一个空目录，
    # 编排测试只关心阶段调度，不关心文件内容。
    (tmp_path / "data" / "raw" / "s1").mkdir(parents=True)
    return r


def _run(repo: SqliteRepo, run_id: str = "o1", **cfg_over) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    cfg.update(cfg_over)
    repo.create_run(run_id, ["s1"], cfg)


def test_mainline_runs_all_stages(repo: SqliteRepo) -> None:
    _run(repo, confirm_mode="auto")
    runner = FakeRunner()
    wk.execute_run(repo, runner, repo.pending()[0])
    scripts = [c[0] for c in runner.calls]
    assert "cosmx_reader.py" in scripts
    assert "cosmx_p1_pipeline.py" in scripts
    assert "cosmx_evaluator.py" in scripts
    # 整合仍是支线（关着）；空间邻域自 0.3.20 起默认开启（几万细胞只要几秒）
    assert "cosmx_integration.py" not in scripts
    assert "cosmx_spatial_neighborhood.py" in scripts


def test_context_args_injected(repo: SqliteRepo) -> None:
    _run(repo, confirm_mode="auto")
    runner = FakeRunner()
    wk.execute_run(repo, runner, repo.pending()[0])
    by_script = {s: a for s, a in runner.calls}
    reader_args = by_script["cosmx_reader.py"]
    assert "--dir" in reader_args
    p1_args = by_script["cosmx_p1_pipeline.py"]
    assert "--dir" in p1_args and "--out" in p1_args


def test_interactive_pauses_after_qc(repo: SqliteRepo) -> None:
    _run(repo, confirm_mode="interactive")
    runner = FakeRunner()
    wk.execute_run(repo, runner, repo.pending()[0])
    rec = repo.get_run("o1")
    assert rec.status == "WAITING_APPROVAL"
    assert rec.current_stage == "after_qc"
    assert repo.checkpoint("o1", 1, "after_qc")["status"] == "WAITING"
    # Clustering must not have run yet.
    assert "cosmx_p1_pipeline.py" not in [c[0] for c in runner.calls]


def test_approve_resumes_from_next_stage(repo: SqliteRepo) -> None:
    _run(repo, confirm_mode="interactive")
    wk.execute_run(repo, FakeRunner(), repo.pending()[0])
    repo.update_status("o1", 1, "QUEUED", "after_qc:approved")
    runner = FakeRunner()
    wk.execute_run(repo, runner, repo.pending()[0])
    scripts = [c[0] for c in runner.calls]
    # Resumes after qc: reader/qc are skipped, clustering runs.
    assert "cosmx_reader.py" not in scripts
    assert "cosmx_p1_pipeline.py" in scripts


def test_optional_failure_does_not_block(repo: SqliteRepo) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    cfg["confirm_mode"] = "auto"
    cfg["spatial_neighborhood"]["enabled"] = True
    repo.create_run("o2", ["s1"], cfg)
    runner = FakeRunner(not_implemented={"cosmx_spatial_neighborhood.py"})
    wk.execute_run(repo, runner, repo.pending()[0])
    rec = repo.get_run("o2")
    assert rec.status == "COMPLETED"
    events = [e["stage"] for e in repo.events("o2", 1)]
    assert any("spatial_neighborhood:skipped" in e for e in events)


def test_mainline_failure_stops_run(repo: SqliteRepo) -> None:
    _run(repo, confirm_mode="auto")
    runner = FakeRunner(fail={"cosmx_p1_pipeline.py"})
    wk.execute_run(repo, runner, repo.pending()[0])
    rec = repo.get_run("o1")
    assert rec.status == "FAILED"
    assert "boom" in rec.error
    scripts = [c[0] for c in runner.calls]
    assert "cosmx_annotate.py" not in scripts


def test_stage_io_paths(repo: SqliteRepo) -> None:
    from cosmx_platform.services.stages import STAGES
    cfg = load_analysis_config()
    ctx = {"run_dir": "/r", "h5ad": "/r/p1/adata_p1.h5ad",
           "annot_dir": "/r/annot", "transfer_dir": "/r/transfer"}
    a = STAGES["annotate"].args(cfg, ctx)
    assert "--in" in a and "/r/p1/adata_p1.h5ad" in a
    assert "--out" in a and "/r/annot" in a
    # 默认 frozen_types=[] 不冻结谱系 → 不下发 --types（全部内置/组织谱系都允许）
    assert "--types" not in a
    cfg.annotate["frozen_types"] = ["Epithelial", "Myeloid"]
    a2 = STAGES["annotate"].args(cfg, ctx)
    assert a2[a2.index("--types") + 1] == "Epithelial,Myeloid"
    t = STAGES["transfer"].args(cfg, ctx)
    assert "--p1" in t and "--out" in t
    j = STAGES["adjudicate"].args(cfg, ctx)
    assert "--marker" in j
    assert "--transfer" not in j  # absent unless transfer produced a table
    ctx["transfer_ok"] = "1"
    j2 = STAGES["adjudicate"].args(cfg, ctx)
    assert "--transfer" in j2


def test_transfer_atlas_matches_sample(repo: SqliteRepo, tmp_path,
                                       monkeypatch) -> None:
    """参考图谱按样本组织匹配，不是按物种一刀切。

    旧行为：人类样本无论什么组织都退回 Human_Colorectal_Cancer，肾样本
    因此拿到 0.08 中位置信度的噪声标签。现在没有对应图谱就不传 --model
    （worker 会把该阶段判成 skipped）。
    """
    from cosmx_platform.services import atlases
    from cosmx_platform.services.stages import STAGES
    cfg = load_analysis_config()

    def _models(args: list[str]) -> list[str]:
        """--model 是逗号串（多模型共识），拆开逐张判；没有该参数 = 无匹配图谱。"""
        if "--model" not in args:
            return []
        return [m for m in args[args.index("--model") + 1].split(",") if m]

    args_m = STAGES["transfer"].args(cfg, {"organism": "mouse", "tissue": "colon"})
    assert "Adult_Mouse_Gut.pkl" in _models(args_m)

    # 肺：首选 HLCA，再补一张同组织的第二图谱做交叉核对（同等级才补）
    ms = _models(STAGES["transfer"].args(
        cfg, {"organism": "human", "tissue": "lung"}))
    assert ms[0] == "Human_Lung_Atlas.pkl" and len(ms) == 2
    assert all(atlases.resolve("lung", "human", multi="off")["level"] == 1 for _ in ms)
    assert "Cells_Lung_Airway.pkl" in ms

    # 胃没有专属图谱，但同属消化道 → 同器官系统等级，仍给一个可用图谱
    args_s = STAGES["transfer"].args(cfg, {"organism": "human", "tissue": "stomach"})
    _s = _models(args_s)
    assert _s and atlases.lookup(_s[0]) is not None

    # 肾：官方清单里没有肾脏图谱，不能硬塞结直肠癌。
    # 这里把模型目录指到空目录，隔离掉「开发机自己装了本地肾模型」这个状态，
    # 否则用例结果取决于这台机器上装了什么。
    monkeypatch.setattr(atlases, "models_dir", lambda: tmp_path / "empty_models")
    (tmp_path / "empty_models").mkdir(exist_ok=True)
    atlases.local_models.cache_clear()
    d = atlases.resolve("kidney", "human")
    assert d["level"] == 0 and d["model"] == "" and d["evidence_ok"] is False
    assert "没有 kidney" in d["reason"]
    args_k = STAGES["transfer"].args(cfg, {"organism": "human", "tissue": "kidney"})
    assert not _models(args_k)

    # 显式指定仍优先，但匹配等级如实降为 0（不能把不匹配说成匹配）
    d2 = atlases.resolve("kidney", "human", explicit="Human_Colorectal_Cancer.pkl")
    assert d2["model"] == "Human_Colorectal_Cancer.pkl"
    assert d2["level"] == 0 and d2["evidence_ok"] is False
    # 显式只写一张时不该被 multi 悄悄加一张——用户点名就用他点的那张
    assert d2["models"] == ["Human_Colorectal_Cancer.pkl"]

    # 允许降级到免疫区室图谱时才启用 Immune_All_High
    d3 = atlases.resolve("kidney", "human", on_no_match="compartment")
    assert d3["model"] == "Immune_All_High.pkl" and d3["level"] == 3
    # 泛组织免疫图谱必须登记为「区室专用」，否则它会给上皮/间质簇投票；
    # 同级还有 Immune_All_Low，多模型模式下两张一起投（粗 + 细两个视角）
    assert d3["models"] == ["Immune_All_High.pkl", "Immune_All_Low.pkl"]
    assert set(d3["compartment_only"]) == {"Immune_All_High.pkl", "Immune_All_Low.pkl"}
    args_c = STAGES["transfer"].args(
        cfg, {"organism": "human", "tissue": "kidney",
              "atlas": {**d3, "models": d3["models"]}})
    assert (args_c[args_c.index("--compartment-only") + 1]
            == "Immune_All_High.pkl,Immune_All_Low.pkl")

    # multi="off" 时只留首选；max_models 决定上限
    assert atlases.resolve("lung", "human", multi="off")["models"] == ["Human_Lung_Atlas.pkl"]
    assert len(atlases.resolve("lung", "human", max_models=3)["models"]) >= 2

    # Legacy script has no --min-overlap flag.
    assert "--min-overlap" not in args_m


def test_local_unregistered_model_becomes_candidate(tmp_path, monkeypatch) -> None:
    """本机装了、但官方清单没有的模型（如 kidney）要能被选中并换成绝对路径。

    以前这类模型一律被当成「名字不存在」丢掉，报告只能写「库里没有该组织的图谱」，
    而盘上明明有、跑起来也有结果。判据是文件在不在，不是清单里有没有。
    """
    from cosmx_platform.services import atlases

    (tmp_path / "Adult_Human_Kidney.pkl").write_bytes(b"stub")
    monkeypatch.setattr(atlases, "models_dir", lambda: tmp_path)
    monkeypatch.setattr(atlases, "published", lambda: set())      # 官方清单为空
    atlases.local_models.cache_clear()

    r = atlases.resolve(tissue="kidney", organism="human")
    assert r["model"] == "Adult_Human_Kidney.pkl"
    assert r["level"] == 1 and r["evidence_ok"] is True
    assert r["local_models"] == ["Adult_Human_Kidney.pkl"]
    # 清单外的模型必须换成绝对路径，否则 CellTypist 按名字解析会直接报错
    ref = atlases.model_ref("Adult_Human_Kidney.pkl")
    assert ref == str(tmp_path / "Adult_Human_Kidney.pkl")
    atlases.local_models.cache_clear()


def test_intake_contract_written_when_data_already_present(tmp_path: Path) -> None:
    """数据已在分析根下时跳过拷贝，但接入契约必须补写。

    实测（0.3.22 端到端）：本地模式下 ingest 直接 continue，run 目录里没有
    ingest/manifest.json，报告第 2 章的「数据接入」与「分辨率上界」两段因此
    一直是空的——而本地模式正是 Windows 单机版的主路径。
    """
    from cosmx_platform.workers.worker import _write_intake_contract

    data = tmp_path / "ds"
    data.mkdir()
    runner = FakeRunner()
    ok, why = _write_intake_contract(
        runner, {"run_dir": str(tmp_path), "dataset_path": str(data)})
    assert ok, why
    assert runner.calls, "应当调用一次探测脚本"
    script, args = runner.calls[0]
    assert script == "cosmx_intake.py"
    assert "--coverage" in args            # 覆盖率一起写，报告才不空
    assert args[args.index("--dir") + 1] == str(data)
    out = Path(args[args.index("--json") + 1])
    assert out.name == "manifest.json" and out.parent.name == "ingest"


def test_intake_contract_skips_without_paths(tmp_path: Path) -> None:
    from cosmx_platform.workers.worker import _write_intake_contract

    runner = FakeRunner()
    ok, why = _write_intake_contract(runner, {})
    assert ok is False and "缺少" in why
    assert runner.calls == []


def test_intake_contract_written_when_data_already_present(tmp_path: Path) -> None:
    """数据已在分析根下时跳过拷贝，但接入契约必须补写。

    实测（0.3.22 端到端）：本地模式下 ingest 直接 continue，run 目录里没有
    ingest/manifest.json，报告第 2 章的「数据接入」与「分辨率上界」两段因此
    一直是空的——而本地模式正是 Windows 单机版的主路径。
    """
    from cosmx_platform.workers.worker import _write_intake_contract

    data = tmp_path / "ds"
    data.mkdir()
    runner = FakeRunner()
    ok, why = _write_intake_contract(
        runner, {"run_dir": str(tmp_path), "dataset_path": str(data)})
    assert ok, why
    assert runner.calls, "应当调用一次探测脚本"
    script, args = runner.calls[0]
    assert script == "cosmx_intake.py"
    assert "--coverage" in args            # 覆盖率一起写，报告才不空
    assert args[args.index("--dir") + 1] == str(data)
    out = Path(args[args.index("--json") + 1])
    assert out.name == "manifest.json" and out.parent.name == "ingest"


def test_intake_contract_skips_without_paths(tmp_path: Path) -> None:
    from cosmx_platform.workers.worker import _write_intake_contract

    runner = FakeRunner()
    ok, why = _write_intake_contract(runner, {})
    assert ok is False and "缺少" in why
    assert runner.calls == []


def test_remote_intake_contract_uses_posix_paths() -> None:
    """远程 run_dir 是 Linux POSIX 路径：用 Windows Path 拼会变成反斜杠。"""
    from types import SimpleNamespace

    from cosmx_platform.workers import worker as W

    got: dict = {}

    class _Runner:
        def execute(self, script, args, timeout=0):
            got.update(script=script, args=args, timeout=timeout)
            return SimpleNamespace(ok=True, stdout="", stderr="")

    ctx = {"remote": True, "run_dir": "/data/runs/r1",
           "dataset_path": "/data/raw/s1"}
    ok, why = W._write_intake_contract(_Runner(), ctx)
    assert ok and not why
    j = got["args"][got["args"].index("--json") + 1]
    assert j == "/data/runs/r1/ingest/manifest.json"
    assert "\\" not in j and got["timeout"] == 1800


def test_remote_stage_args_use_remote_files() -> None:
    """远程模式下 transfer 标签与 evaluate 质控摘要要传远端 POSIX 路径。"""
    from cosmx_platform.services.stages import STAGES
    from cosmx_platform.config import load_analysis_config

    cfg = load_analysis_config()
    ctx = {"remote": True, "run_dir": "/data/runs/r1",
           "h5ad": "/data/runs/r1/p1/adata_p1.h5ad",
           "annot_dir": "/data/runs/r1/annot"}
    t = STAGES["transfer"].args(cfg, ctx)
    assert t[t.index("--labels") + 1] == "/data/runs/r1/annot/cluster_scores.csv"
    e = STAGES["evaluate"].args(cfg, ctx)
    assert e[e.index("--qc-summary") + 1] == "/data/runs/r1/p1/qc_summary.json"
    ctx["integrated"] = "1"
    e2 = STAGES["evaluate"].args(cfg, ctx)
    assert e2[e2.index("--qc-summary") + 1] == "/data/runs/r1/integration/qc_summary.json"


def test_remote_intake_contract_uses_posix_paths() -> None:
    """远程 run_dir 是 Linux POSIX 路径：用 Windows Path 拼会变成反斜杠。"""
    from types import SimpleNamespace

    from cosmx_platform.workers import worker as W

    got: dict = {}

    class _Runner:
        def execute(self, script, args, timeout=0):
            got.update(script=script, args=args, timeout=timeout)
            return SimpleNamespace(ok=True, stdout="", stderr="")

    ctx = {"remote": True, "run_dir": "/data/runs/r1",
           "dataset_path": "/data/raw/s1"}
    ok, why = W._write_intake_contract(_Runner(), ctx)
    assert ok and not why
    j = got["args"][got["args"].index("--json") + 1]
    assert j == "/data/runs/r1/ingest/manifest.json"
    assert "\\" not in j and got["timeout"] == 1800


def test_remote_stage_args_use_remote_files() -> None:
    """远程模式下 transfer 标签与 evaluate 质控摘要要传远端 POSIX 路径。"""
    from cosmx_platform.services.stages import STAGES
    from cosmx_platform.config import load_analysis_config

    cfg = load_analysis_config()
    ctx = {"remote": True, "run_dir": "/data/runs/r1",
           "h5ad": "/data/runs/r1/p1/adata_p1.h5ad",
           "annot_dir": "/data/runs/r1/annot"}
    t = STAGES["transfer"].args(cfg, ctx)
    assert t[t.index("--labels") + 1] == "/data/runs/r1/annot/cluster_scores.csv"
    e = STAGES["evaluate"].args(cfg, ctx)
    assert e[e.index("--qc-summary") + 1] == "/data/runs/r1/p1/qc_summary.json"
    ctx["integrated"] = "1"
    e2 = STAGES["evaluate"].args(cfg, ctx)
    assert e2[e2.index("--qc-summary") + 1] == "/data/runs/r1/integration/qc_summary.json"


def test_master_h5ad_remote_is_posix() -> None:
    """远程模式主对象路径必须是 POSIX（Windows 上用 Path 拼会变反斜杠）。"""
    from cosmx_platform.services.objects import master_h5ad_remote

    p1 = master_h5ad_remote("/data/runs/r1", False)
    joint = master_h5ad_remote("/data/runs/r1/", True)
    assert p1 == "/data/runs/r1/p1/adata_p1.h5ad"
    assert joint == "/data/runs/r1/integration/adata_integrated.h5ad"
    assert "\\" not in p1 and "\\" not in joint


def test_remote_stage_paths_are_posix_for_annotate_transfer_and_adjudicate() -> None:
    """远程模式下 annotate 的 --in 等路径必须是 POSIX 字符串，不能是反斜杠。"""
    from cosmx_platform.services.stages import STAGES

    cfg = load_analysis_config()
    ctx = {"remote": True, "run_dir": "/data/runs/r1",
           "h5ad": "/data/runs/r1/p1/adata_p1.h5ad",
           "annot_dir": "/data/runs/r1/annot",
           "transfer_ok": "1", "transfer_dir": "/data/runs/r1/transfer"}
    a = STAGES["annotate"].args(cfg, ctx)
    assert a[a.index("--in") + 1] == "/data/runs/r1/p1/adata_p1.h5ad"
    t = STAGES["transfer"].args(cfg, ctx)
    assert t[t.index("--p1") + 1] == "/data/runs/r1/p1/adata_p1.h5ad"


def test_modules_ctx_remote_uses_posix_master(monkeypatch) -> None:
    from types import SimpleNamespace

    from cosmx_platform.services import modules as M

    monkeypatch.setattr("cosmx_platform.workers.worker.build_context",
                        lambda rec: {"remote": True, "run_dir": "/data/runs/r1",
                                     "dataset_ids": rec.dataset_ids})
    rec = SimpleNamespace(run_id="r1", revision=1, dataset_ids=["s1"],
                          config=SimpleNamespace(integration={"enabled": False}))
    monkeypatch.setattr(M, "_repo", lambda: SimpleNamespace(events=lambda rid, rev: []))
    ctx = M._ctx(rec)
    assert ctx["h5ad"] == "/data/runs/r1/p1/adata_p1.h5ad"
    assert ctx["adj"] == "/data/runs/r1/adjudicate/adjudication.csv"

    # 整合开启且 integration 之后已有阶段事件 → 主对象是联合矩阵
    rec2 = SimpleNamespace(run_id="r2", revision=1, dataset_ids=["s1"],
                           config=SimpleNamespace(integration={"enabled": True}))
    monkeypatch.setattr(M, "_repo", lambda: SimpleNamespace(
        events=lambda rid, rev: [{"stage": "integration", "status": "RUNNING"},
                                 {"stage": "annotate", "status": "RUNNING"}]))
    ctx2 = M._ctx(rec2)
    assert ctx2["h5ad"] == "/data/runs/r1/integration/adata_integrated.h5ad"


def test_modules_ctx_remote_handles_pydantic_integration_config(monkeypatch) -> None:
    """config.integration 是 pydantic 模型（无 .get）；整合模型启用时不能退错。"""
    from types import SimpleNamespace

    from cosmx_platform.schemas.analysis import IntegrationConfig
    from cosmx_platform.services import modules as M

    monkeypatch.setattr("cosmx_platform.workers.worker.build_context",
                        lambda rec: {"remote": True, "run_dir": "/data/runs/r1"})
    rec = SimpleNamespace(run_id="r1", revision=1, dataset_ids=["s1"],
                          config=SimpleNamespace(integration=IntegrationConfig(enabled=True,
                                                                  dataset_ids=["s1", "s2"])))
    monkeypatch.setattr(M, "_repo", lambda: SimpleNamespace(
        events=lambda rid, rev: [{"stage": "annotate", "status": "RUNNING"}]))
    ctx = M._ctx(rec)
    assert ctx["h5ad"] == "/data/runs/r1/integration/adata_integrated.h5ad"


def test_remote_transfer_model_refs_are_basenames(monkeypatch) -> None:
    """远程模式不能把本地模型绝对路径传给服务器（k14_full_srv2 实测报 No models match）。"""
    from cosmx_platform.services import atlases
    from cosmx_platform.services.stages import STAGES

    # 模拟「本机已安装、官方清单之外」的模型：本地模式 model_ref 会换成绝对路径，
    # 远程模式必须还原成文件名（服务器有自己的模型目录）。
    monkeypatch.setattr(atlases, "model_ref",
                        lambda m: "C:////Users////u////.celltypist////data////models////" + m)
    cfg = load_analysis_config()
    cfg.transfer["model"] = "auto"
    atlas = {"models": ["Adult_Human_Kidney.pkl", "Adult_Kidney_HCAKidney2022.pkl"],
             "model": "Adult_Human_Kidney.pkl", "evidence_ok": True}
    remote_ctx = {"remote": True, "run_dir": "/data/runs/r1",
                  "h5ad": "/data/runs/r1/p1/adata_p1.h5ad", "atlas": atlas,
                  "tissue": "kidney", "organism": "human"}
    a = STAGES["transfer"].args(cfg, remote_ctx)
    model_arg = a[a.index("--model") + 1]
    assert model_arg == "Adult_Human_Kidney.pkl,Adult_Kidney_HCAKidney2022.pkl"
    assert ":\\" not in model_arg and "C:" not in model_arg
    local_ctx = dict(remote_ctx, remote=False, run_dir=str(Path("r1")))
    a2 = STAGES["transfer"].args(cfg, local_ctx)
    assert "C:////Users" in a2[a2.index("--model") + 1]


def test_transfer_exception_does_not_stop_mainline(repo: SqliteRepo, monkeypatch) -> None:
    """参考转移脚本抛异常只应跳过 transfer，主线继续裁决/判定并完成。"""
    _run(repo, "o_transfer_boom", confirm_mode="auto")
    monkeypatch.setattr(wk, "_prepare_transfer",
                        lambda rec, ctx, repo, runner: True)

    class BoomRunner(FakeRunner):
        def execute(self, script: str, args: list[str], timeout: int = 7200) -> RunResult:
            if script == "cosmx_labeltransfer.py":
                raise RuntimeError("simulated transfer failure")
            return super().execute(script, args, timeout)

    runner = BoomRunner()
    wk.execute_run(repo, runner, repo.pending()[0])
    rec = repo.get_run("o_transfer_boom")
    assert rec.status == "COMPLETED"
    events = repo.events("o_transfer_boom", 1)
    assert any(e["stage"] == "transfer:skipped" for e in events)
    scripts = [c[0] for c in runner.calls]
    assert "cosmx_adjudicate.py" in scripts
    assert "cosmx_evaluator.py" in scripts
    adj = next(args for script, args in runner.calls if script == "cosmx_adjudicate.py")
    assert "--transfer" not in adj


def test_transfer_disabled_uses_marker_only_adjudication(repo: SqliteRepo) -> None:
    """关闭参考转移后，裁决阶段仍运行（产出最终标签），但按 marker-only 模式。"""
    cfg = load_analysis_config().model_dump(mode="json")
    cfg["confirm_mode"] = "auto"
    cfg["transfer"]["enabled"] = False
    repo.create_run("o_transfer_off", ["s1"], cfg)
    runner = FakeRunner()
    wk.execute_run(repo, runner, repo.pending()[0])
    assert repo.get_run("o_transfer_off").status == "COMPLETED"
    scripts = {s: a for s, a in runner.calls}
    assert "cosmx_labeltransfer.py" not in scripts
    assert "--marker-only" in scripts["cosmx_adjudicate.py"]
    events = repo.events("o_transfer_off", 1)
    skipped = [e for e in events if e["stage"] == "transfer:skipped"]
    assert skipped and "关闭参考转移" in (skipped[0].get("message") or "")


def test_transfer_prepare_exception_is_skipped(repo: SqliteRepo, monkeypatch) -> None:
    """解析参考图谱本身抛异常时也只跳过 transfer，不让整条主线失败。"""
    _run(repo, "o_transfer_prep_fail", confirm_mode="auto")
    from cosmx_platform.services import atlases

    def _boom(*args, **kwargs):
        raise RuntimeError("atlas resolution failed")

    monkeypatch.setattr(atlases, "resolve_for_config", _boom)
    runner = FakeRunner()
    wk.execute_run(repo, runner, repo.pending()[0])
    assert repo.get_run("o_transfer_prep_fail").status == "COMPLETED"
    events = repo.events("o_transfer_prep_fail", 1)
    assert any(e["stage"] == "transfer:skipped" for e in events)
    assert "cosmx_adjudicate.py" in [c[0] for c in runner.calls]


def test_integration_failure_in_integrated_mode_is_fatal_with_stderr(repo, tmp_path):
    """整合模式下 integration 是主对象来源：失败必须立即终止并带上真实报错。

    旧行为：integration 作为 optional 阶段被标 skipped，后续 annotate 仍按
    整合模式下不会生成的 p1/adata_p1.h5ad 去找，真实整合错误被掩盖成「p1 缺失」。
    """
    (tmp_path / "data" / "raw" / "s2").mkdir(parents=True, exist_ok=True)
    cfg = load_analysis_config().model_dump(mode="json")
    cfg["confirm_mode"] = "auto"
    cfg["dataset_ids"] = ["s1", "s2"]
    cfg["integration"] = {**cfg.get("integration", {}), "enabled": True,
                          "dataset_ids": ["s1", "s2"], "method": "pca"}
    cfg.setdefault("transfer", {})["enabled"] = False
    cfg.setdefault("stability", {})["enabled"] = False
    cfg.setdefault("spatial_neighborhood", {})["enabled"] = False
    repo.create_run("int_fail", ["s1", "s2"], cfg)
    runner = FakeRunner(fail={"cosmx_integration.py"})
    wk.execute_run(repo, runner, repo.pending()[0])
    rec = repo.get_run("int_fail")
    assert rec.status == "FAILED"
    assert rec.current_stage == "integration"
    assert "整合阶段失败" in rec.error and "boom in cosmx_integration.py" in rec.error
    scripts = [c[0] for c in runner.calls]
    assert "cosmx_annotate.py" not in scripts and "cosmx_adjudicate.py" not in scripts


def test_optional_stage_failure_event_keeps_brief_detail(repo):
    cfg = load_analysis_config().model_dump(mode="json")
    cfg["confirm_mode"] = "auto"
    cfg.setdefault("spatial_neighborhood", {})["enabled"] = True
    repo.create_run("opt_detail", ["s1"], cfg)
    runner = FakeRunner(fail={"cosmx_spatial_neighborhood.py"})
    wk.execute_run(repo, runner, repo.pending()[0])
    rec = repo.get_run("opt_detail")
    assert rec.status == "COMPLETED"
    evs = [e for e in repo.events("opt_detail", 1)
           if "spatial_neighborhood:skipped" in str(e.get("stage"))]
    assert evs and "boom in cosmx_spatial_neighborhood.py" in str(evs[0])
