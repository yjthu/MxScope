"""整合优先的流程：顺序、互斥、主对象与报告桥接。

语义（与产品确认过）：
* 开了整合 → 逐样本 QC → 合并/校正 → 联合聚类 → 注释/转移/裁决都在联合对象上；
  没有「逐样本聚类」这一步。
* 没开整合 → 维持单样本流程，integration 不出现。
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

from cosmx_platform.config import load_analysis_config
from cosmx_platform.services.objects import master_h5ad
from cosmx_platform.services.revise import infer_anchor
from cosmx_platform.services.stages import STAGE_ORDER, plan_stages


def _cfg(**over):
    base = load_analysis_config().model_dump(mode="json")
    base.update(over)
    from cosmx_platform.schemas.analysis import AnalysisConfig
    return AnalysisConfig(**base)


def test_integration_runs_before_clustering() -> None:
    assert STAGE_ORDER.index("integration") < STAGE_ORDER.index("cluster")
    assert STAGE_ORDER.index("integration") == STAGE_ORDER.index("qc") + 1


def test_plan_excludes_cluster_when_integrated() -> None:
    single = plan_stages(_cfg())
    assert "cluster" in single and "integration" not in single

    joint = plan_stages(_cfg(integration={"enabled": True,
                                          "dataset_ids": ["s1", "s2"]}))
    assert "cluster" not in joint
    assert "integration" in joint
    assert joint.index("integration") < joint.index("annotate")


def test_stability_off_by_default_in_integrated_mode() -> None:
    cfg = _cfg(integration={"enabled": True, "dataset_ids": ["s1", "s2"]})
    assert "stability" not in plan_stages(cfg)

    cfg2 = _cfg(integration={"enabled": True, "dataset_ids": ["s1", "s2"]},
                stability={"enabled": True, "in_integrated": True})
    assert "stability" in plan_stages(cfg2)


def test_spatial_runs_for_multi_sample_integration() -> None:
    """联合对象上也能做空间邻域：脚本按 (样本, FOV) 分组建边。

    旧实现只按 fov 分组，两个样本的 FOV001 会被当成同一切片；分组键改成
    「样本 + FOV」后这个限制消失，编排层不该再把它从流程里剔掉。
    """
    cfg = _cfg(integration={"enabled": True, "dataset_ids": ["s1", "s2"]},
               spatial_neighborhood={"enabled": True})
    plan = plan_stages(cfg)
    assert "spatial_neighborhood" in plan
    assert "cluster" not in plan              # 整合模式仍然没有逐样本聚类

    # 不整合时也照常
    cfg1 = _cfg(dataset_ids=["s1"],
                spatial_neighborhood={"enabled": True})
    assert "spatial_neighborhood" in plan_stages(cfg1)

    # 没勾就不做（支线默认关闭）
    cfg2 = _cfg(dataset_ids=["s1"], spatial_neighborhood={"enabled": False})
    assert "spatial_neighborhood" not in plan_stages(cfg2)


def test_revise_anchor_moves_to_integration() -> None:
    change = [{"path": "cluster.resolution", "old": 0.8, "new": 1.2}]
    assert infer_anchor(change) == "cluster"                    # 单样本流程
    assert infer_anchor(change, integrated=True) == "integration"   # 联合流程


def test_master_object_prefers_integrated_matrix(tmp_path: Path) -> None:
    run = tmp_path / "r"
    (run / "p1").mkdir(parents=True)
    p1 = run / "p1" / "adata_p1.h5ad"
    p1.write_bytes(b"x")
    assert master_h5ad(run) == p1

    (run / "integration").mkdir()
    joint = run / "integration" / "adata_integrated.h5ad"
    joint.write_bytes(b"x")
    # 只有「整合在前」的任务才把联合矩阵当主对象：光有文件不算，还要 flow 标记
    (run / "integration" / "integration_summary.json").write_text(
        '{"enabled": true, "status": "ok"}', encoding="utf-8")
    assert master_h5ad(run) == p1
    (run / "integration" / "integration_summary.json").write_text(
        '{"enabled": true, "status": "ok", "flow": "integration_first"}',
        encoding="utf-8")
    assert master_h5ad(run) == joint


@pytest.fixture(scope="module")
def integ_mod():
    """把 code/cosmx_integration.py 当普通模块载入（只测桥接产物，不跑分析）。"""
    path = Path(__file__).resolve().parents[2] / "code" / "cosmx_integration.py"
    spec = importlib.util.spec_from_file_location("_integ_probe", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_bridge_writes_report_ready_qc(integ_mod, tmp_path: Path) -> None:
    """cluster 不跑时，报告的质控章靠 integration 写的 qc_summary 撑起来。"""
    out = tmp_path / "integration"
    out.mkdir()
    per_sample = {
        "s1": {"n_cells_raw": 100, "n_cells_kept": 80, "median_counts": 300.0,
               "median_genes": 120.0, "median_genes_raw": 120.0,
               "median_pct_ctrl": 1.5, "p95_pct_ctrl": 4.0},
        "s2": {"n_cells_raw": 200, "n_cells_kept": 150, "median_counts": 500.0,
               "median_genes": 180.0, "median_genes_raw": 180.0,
               "median_pct_ctrl": 2.5, "p95_pct_ctrl": 6.0},
    }

    class A:
        min_counts, min_genes, max_pct_ctrl = 100, 20, 5.0

    integ_mod._write_bridges(out, per_sample, {}, ["s1", "s2"], A())

    import json
    qc = json.loads((out / "qc_summary.json").read_text(encoding="utf-8"))
    assert qc["mode"] == "integrated"
    assert qc["n_cells_raw"] == 300 and qc["n_cells_kept"] == 230
    assert qc["thresholds"] == {"min_counts": 100, "min_genes": 20,
                                "max_pct_ctrl": 5.0}
    assert {r["sample"] for r in qc["per_sample"]} == {"s1", "s2"}
    prov = json.loads((out / "provenance.json").read_text(encoding="utf-8"))
    assert prov["samples"] == ["s1", "s2"]


def test_evaluate_tells_script_to_skip_stability() -> None:
    """稳定性没跑时，评估脚本不能自己再起一遍网格。

    cosmx_evaluator.py 在没有 --stability 时会自动跑 9 组网格；整合模式下那等于
    偷偷把最贵的一步做了，报告还会显示「稳定性来源：computed」。
    """
    from cosmx_platform.services.stages import STAGES

    cfg = _cfg(integration={"enabled": True, "dataset_ids": ["a", "b"]})
    args = STAGES["evaluate"].args(cfg, {"run_dir": "R", "dataset_path": "D"})
    assert "--no-stability" in args

    cfg2 = _cfg(stability={"enabled": True, "in_integrated": True})
    args2 = STAGES["evaluate"].args(cfg2, {"run_dir": "R", "dataset_path": "D"})
    assert "--no-stability" not in args2


def test_report_has_stability_skipped_note() -> None:
    from pathlib import Path

    tpl = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
           / "templates" / "report.html.j2").read_text(encoding="utf-8")
    assert "本任务未运行稳定性网格" in tpl
    assert "不等于" in tpl and "只是没有测" in tpl


def _fe_html() -> str:
    return (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
            / "static" / "app.html").read_text(encoding="utf-8")


def test_frontend_stage_order_matches_backend() -> None:
    """前端那份阶段顺序必须跟着后端走。

    它决定「从某个阶段续跑」要带哪些阶段：前端若还是旧的（整合在裁决之后），
    从「整合」续跑会漏掉聚类，跑出来的联合对象没人聚类。
    """
    import re

    html = _fe_html()
    m = re.search(r"const STAGE_ORDER_FE=\[([^\]]+)\]", html)
    assert m, "前端找不到 STAGE_ORDER_FE"
    fe = [s.strip().strip("'\"") for s in m.group(1).split(",") if s.strip()]
    assert fe == STAGE_ORDER, f"前端顺序 {fe} 与后端 {STAGE_ORDER} 不一致"


def test_module_pick_lists_integration_before_clustering() -> None:
    """勾选列表按流水线顺序排：整合在聚类之前，用户才不会以为整合是收尾动作。"""
    import re

    html = _fe_html()
    body = re.search(r"const MODULES=\[(.*?)\n\];", html, re.S)
    assert body, "前端找不到 MODULES"
    keys = re.findall(r"key:'([a-z_]+)'", body.group(1))
    assert keys.index("integration") < keys.index("cluster")


def test_spatial_allowed_under_integration() -> None:
    """整合模式下空间邻域现在可勾：后端按 (样本, FOV) 分组建边。

    以前这里被灰掉是因为联合对象里两个样本的 FOV 编号会重叠，直接建边等于
    把两张玻片叠在一起。分组键修好后不该再拦用户。
    """
    html = _fe_html()
    assert "m.key==='spatial_neighborhood'&&integ&&multi" not in html
    assert "样本之间不建边" in html


def test_report_distinguishes_integration_before_and_after() -> None:
    """老任务不能被写成「整合在聚类之前」。

    旧流程把整合当聚类之后的延伸步骤，integration_summary.json 同样写着
    enabled/status=ok；只看这个字段，报告就会给老任务安上「没有逐样本聚类」。
    判据是 summary 里的 flow 标记，或新流程才写的 provenance.json。
    """
    from cosmx_platform.services.report import _integrated_first

    tmp = Path(__file__).resolve().parents[1] / "tests" / "_tmp_intg"
    tmp.mkdir(exist_ok=True)
    (tmp / "integration").mkdir(exist_ok=True)
    # 上次运行的 provenance.json 会留在这个固定目录里，让「没有 flow」那条断言
    # 假失败一次（第二次跑同一个测试才会红）。开跑前先清干净。
    (tmp / "integration" / "provenance.json").unlink(missing_ok=True)

    import json as _json

    sm = tmp / "integration" / "integration_summary.json"
    sm.write_text(_json.dumps({"enabled": True, "status": "ok",
                               "flow": "integration_first"}), encoding="utf-8")
    assert _integrated_first(tmp) is True
    sm.write_text(_json.dumps({"enabled": True, "status": "ok"}), encoding="utf-8")
    assert _integrated_first(tmp) is False              # 老流程：没有 flow

    (tmp / "integration" / "provenance.json").write_text("{}", encoding="utf-8")
    assert _integrated_first(tmp) is True               # 新流程跑过 bridge
    sm.write_text(_json.dumps({"enabled": True, "status": "failed"}), encoding="utf-8")
    assert _integrated_first(tmp) is False

    # 目录由 pytest 的 tmp_path 管理，不用手删（手删会因 summary 仍在而 ENOTEMPTY）


def test_master_h5ad_respects_integration_mode(tmp_path) -> None:
    """事后整合的老任务不能把联合对象当主对象。

    audit_rna 就是这种任务：有 integration/adata_integrated.h5ad，但注释、裁决、
    报告全部基于主样本 p1。只看文件在不在，重跑注释就会跑在 scale 过的联合矩阵上，
    marker 表达阈值与检出率全部失真（实测：4 个谱系塌成 1 个、89% 未定类）。
    """
    import json

    from cosmx_platform.services.objects import integration_mode, master_h5ad

    run = tmp_path / "r"
    (run / "integration").mkdir(parents=True)
    (run / "p1").mkdir(parents=True)
    (run / "integration" / "adata_integrated.h5ad").write_bytes(b"stub")
    (run / "p1" / "adata_p1.h5ad").write_bytes(b"stub")
    summary = run / "integration" / "integration_summary.json"

    # 事后整合：有联合对象，但主对象仍是 p1
    summary.write_text(json.dumps({"enabled": True, "status": "ok"}), encoding="utf-8")
    assert integration_mode(run) == "late"
    assert master_h5ad(run).name == "adata_p1.h5ad"

    # 整合在前：主对象是联合矩阵
    summary.write_text(json.dumps({"enabled": True, "status": "ok",
                                   "flow": "integration_first"}), encoding="utf-8")
    assert integration_mode(run) == "first"
    assert master_h5ad(run).name == "adata_integrated.h5ad"

    # 没整合：回到 p1
    summary.unlink()
    assert integration_mode(run) == "none"
    assert master_h5ad(run).name == "adata_p1.h5ad"

    # 整合失败：也不能用联合对象
    summary.write_text(json.dumps({"enabled": True, "status": "failed"}), encoding="utf-8")
    assert integration_mode(run) == "none"
    assert master_h5ad(run).name == "adata_p1.h5ad"


def test_master_h5ad_respects_integration_mode(tmp_path) -> None:
    """事后整合的老任务不能把联合对象当主对象。

    audit_rna 就是这种任务：有 integration/adata_integrated.h5ad，但注释、裁决、
    报告全部基于主样本 p1。只看文件在不在，重跑注释就会跑在 scale 过的联合矩阵上，
    marker 表达阈值与检出率全部失真（实测：4 个谱系塌成 1 个、89% 未定类）。
    """
    import json

    from cosmx_platform.services.objects import integration_mode, master_h5ad

    run = tmp_path / "r"
    (run / "integration").mkdir(parents=True)
    (run / "p1").mkdir(parents=True)
    (run / "integration" / "adata_integrated.h5ad").write_bytes(b"stub")
    (run / "p1" / "adata_p1.h5ad").write_bytes(b"stub")
    summary = run / "integration" / "integration_summary.json"

    # 事后整合：有联合对象，但主对象仍是 p1
    summary.write_text(json.dumps({"enabled": True, "status": "ok"}), encoding="utf-8")
    assert integration_mode(run) == "late"
    assert master_h5ad(run).name == "adata_p1.h5ad"

    # 整合在前：主对象是联合矩阵
    summary.write_text(json.dumps({"enabled": True, "status": "ok",
                                   "flow": "integration_first"}), encoding="utf-8")
    assert integration_mode(run) == "first"
    assert master_h5ad(run).name == "adata_integrated.h5ad"

    # 没整合：回到 p1
    summary.unlink()
    assert integration_mode(run) == "none"
    assert master_h5ad(run).name == "adata_p1.h5ad"

    # 整合失败：也不能用联合对象
    summary.write_text(json.dumps({"enabled": True, "status": "failed"}), encoding="utf-8")
    assert integration_mode(run) == "none"
    assert master_h5ad(run).name == "adata_p1.h5ad"
