"""RNA × 蛋白联合分析的门槛与对齐判定。"""
from __future__ import annotations

import pytest

from cosmx_platform.services import joint


def test_mode_thresholds() -> None:
    """配对要同时满足覆盖率与细胞数；撞号只会落到近似。"""
    assert joint.decide_mode(0, 0) == "incompatible"
    assert joint.decide_mode(5000, 0.99) == "paired"
    # 不同样本偶然撞上的量：覆盖率低 → 近似，绝不进细胞级
    assert joint.decide_mode(2642, 0.25) == "approximate"
    # 覆盖率高但细胞太少 → 也是近似（几十个细胞算相关是噪声）
    assert joint.decide_mode(120, 0.9) == "approximate"


def test_label_map_covers_common_lineages() -> None:
    """默认映射要覆盖两套命名，且允许未映射键存在（会被显式列出）。"""
    m = joint.DEFAULT_LABEL_MAP
    assert m["T_NK"] and "T cell" in m["T_NK"]
    assert "Stromal" in m["SmoothMuscle_Pericyte"]
    assert joint.DEFAULT_LABEL_MAP.get("NotARealLabel") is None


def test_rna_sources_separates_runs_without_matrix(tmp_path, monkeypatch) -> None:
    """预置演示任务没有 h5ad 时要单独归类：不能表现成「一个 RNA 任务都没有」。"""
    from cosmx_platform.config import load_analysis_config
    from cosmx_platform.repositories.sqlite_repo import SqliteRepo

    from cosmx_platform.config import Settings

    monkeypatch.setattr(joint, "get_settings", lambda: Settings(home=tmp_path))
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("demo_without", ["d1"], cfg)
    repo.create_run("usable", ["d2"], cfg)
    usable = tmp_path / "runs" / "usable" / "p1"
    usable.mkdir(parents=True)
    (usable / "adata_p1.h5ad").write_bytes(b"x")
    (tmp_path / "runs" / "demo_without" / "annot").mkdir(parents=True)
    monkeypatch.setattr(joint, "_run_dir", lambda rid: tmp_path / "runs" / rid)

    rep = joint.rna_sources_report(repo)
    assert [r["run_id"] for r in rep["runs"]] == ["usable"]
    assert rep["runs"][0]["has_p1"] is True
    assert [r["run_id"] for r in rep["unusable"]] == ["demo_without"]
    assert rep["unusable"][0]["reason"] == "no_matrix"
    assert rep["total_runs"] == 2
    # 兼容旧调用：rna_sources() 仍只返回可用的
    assert [r["run_id"] for r in joint.rna_sources()] == ["usable"]


def _fake_joint(tmp_path: Path, monkeypatch, joint_id: str = "j1") -> None:
    """在临时根下造一次联合分析（只造磁盘产物，不跑分析）。"""
    import json

    root = tmp_path / "runs_joint"
    d = root / joint_id
    d.mkdir(parents=True)
    (d / "joint_summary.json").write_text(json.dumps({
        "mode": "paired", "n_matched": 3100, "coverage": 0.92,
        "ari": 0.51, "nmi": 0.44,
        "concordance": {"n_pairs": 3, "median_r": 0.55},
        "files": ["composition.csv", "pairs.csv"],
        "note": "近似模式提示", "note_en": "approximate note",
    }, ensure_ascii=False), encoding="utf-8")
    (d / "job.json").write_text(json.dumps({
        "joint_id": joint_id, "status": "DONE",
        "protein_job_id": "p1", "run_id": "r1",
        "created_at": "2026-01-01T00:00:00"}, ensure_ascii=False), encoding="utf-8")
    (d / "composition.csv").write_text(
        "label,pct_protein,pct_rna,diff\nTumor,40.0,38.0,-2.0\n", encoding="utf-8")
    (d / "pairs.csv").write_text(
        "antibody,gene,r_cell,r_pseudobulk,verdict\nCD8,CD8A,0.6,0.7,strong\n",
        encoding="utf-8")
    monkeypatch.setattr(joint, "runs_root", lambda: root)
    monkeypatch.setattr(joint, "default_runs_root", lambda: root)


def test_agent_tools_read_joint_results(tmp_path: Path, monkeypatch) -> None:
    """联合分析的三个工具要能拿到汇总、文件清单与表格。"""
    import json

    from cosmx_platform.services import agent_tools

    for name in ("list_joint_runs", "joint_summary", "read_joint_table"):
        assert name in agent_tools.TOOLS, f"缺少工具 {name}"

    _fake_joint(tmp_path, monkeypatch)
    s = json.loads(agent_tools.tool_joint_summary("j1"))
    assert s["mode"] == "paired" and s["ari"] == 0.51
    # 文件清单必须给：否则模型只能猜表名
    assert "pairs.csv" in s["files"]

    t = json.loads(agent_tools.tool_read_joint_table("j1", "pairs.csv"))
    assert t["n_rows"] == 1 and t["rows"][0]["verdict"] == "strong"

    lst = json.loads(agent_tools.tool_list_joint_runs())
    assert lst["n"] == 1 and lst["runs"][0]["joint_id"] == "j1"


def test_chat_accepts_joint_id_and_refs(tmp_path: Path, monkeypatch) -> None:
    """对话层要接受 joint_id，引用联合产物时能读进上下文（不依赖大模型）。"""
    import inspect

    from cosmx_platform.services import dialog

    sig = inspect.signature(dialog.chat)
    assert "joint_id" in sig.parameters

    _fake_joint(tmp_path, monkeypatch, joint_id="j2")
    block = dialog._refs_block("", [{"kind": "joint_file",
                                     "path": "j2:pairs.csv"}])
    assert "j2" in block and "pairs.csv" in block
    # CSV 头几行要进上下文，且明确提示不要凭几行下结论
    assert "CD8" in block and "read_joint_table" in block


def _fake_joint(tmp_path: Path, monkeypatch, joint_id: str = "j1") -> None:
    """在临时根下造一次联合分析（只造磁盘产物，不跑分析）。"""
    import json

    root = tmp_path / "runs_joint"
    d = root / joint_id
    d.mkdir(parents=True)
    (d / "joint_summary.json").write_text(json.dumps({
        "mode": "paired", "n_matched": 3100, "coverage": 0.92,
        "ari": 0.51, "nmi": 0.44,
        "concordance": {"n_pairs": 3, "median_r": 0.55},
        "files": ["composition.csv", "pairs.csv"],
        "note": "近似模式提示", "note_en": "approximate note",
    }, ensure_ascii=False), encoding="utf-8")
    (d / "job.json").write_text(json.dumps({
        "joint_id": joint_id, "status": "DONE",
        "protein_job_id": "p1", "run_id": "r1",
        "created_at": "2026-01-01T00:00:00"}, ensure_ascii=False), encoding="utf-8")
    (d / "composition.csv").write_text(
        "label,pct_protein,pct_rna,diff\nTumor,40.0,38.0,-2.0\n", encoding="utf-8")
    (d / "pairs.csv").write_text(
        "antibody,gene,r_cell,r_pseudobulk,verdict\nCD8,CD8A,0.6,0.7,strong\n",
        encoding="utf-8")
    monkeypatch.setattr(joint, "runs_root", lambda: root)
    monkeypatch.setattr(joint, "default_runs_root", lambda: root)


def test_agent_tools_read_joint_results(tmp_path: Path, monkeypatch) -> None:
    """联合分析的三个工具要能拿到汇总、文件清单与表格。"""
    import json

    from cosmx_platform.services import agent_tools

    for name in ("list_joint_runs", "joint_summary", "read_joint_table"):
        assert name in agent_tools.TOOLS, f"缺少工具 {name}"

    _fake_joint(tmp_path, monkeypatch)
    s = json.loads(agent_tools.tool_joint_summary("j1"))
    assert s["mode"] == "paired" and s["ari"] == 0.51
    # 文件清单必须给：否则模型只能猜表名
    assert "pairs.csv" in s["files"]

    t = json.loads(agent_tools.tool_read_joint_table("j1", "pairs.csv"))
    assert t["n_rows"] == 1 and t["rows"][0]["verdict"] == "strong"

    lst = json.loads(agent_tools.tool_list_joint_runs())
    assert lst["n"] == 1 and lst["runs"][0]["joint_id"] == "j1"


def test_chat_accepts_joint_id_and_refs(tmp_path: Path, monkeypatch) -> None:
    """对话层要接受 joint_id，引用联合产物时能读进上下文（不依赖大模型）。"""
    import inspect

    from cosmx_platform.services import dialog

    sig = inspect.signature(dialog.chat)
    assert "joint_id" in sig.parameters

    _fake_joint(tmp_path, monkeypatch, joint_id="j2")
    block = dialog._refs_block("", [{"kind": "joint_file",
                                     "path": "j2:pairs.csv"}])
    assert "j2" in block and "pairs.csv" in block
    # CSV 头几行要进上下文，且明确提示不要凭几行下结论
    assert "CD8" in block and "read_joint_table" in block


def test_delete_moves_to_trash(tmp_path: Path, monkeypatch) -> None:
    """删除不能真删、也不能崩：产物要进 .trash（rmtree 会被 safe-delete 拦截并带走进程）。"""
    _fake_joint(tmp_path, monkeypatch)
    out = joint.delete_job("j1")
    assert out["n_files"] >= 3
    root = tmp_path / "runs_joint"
    assert not (root / "j1").exists()
    trashed = list((root / ".trash").iterdir())
    assert len(trashed) == 1 and (trashed[0] / "joint_summary.json").is_file()
    # 列表里不再出现，但回收站里的文件还在
    assert joint.list_jobs() == []


def test_delete_moves_to_trash(tmp_path: Path, monkeypatch) -> None:
    """删除不能真删、也不能崩：产物要进 .trash（rmtree 会被 safe-delete 拦截并带走进程）。"""
    _fake_joint(tmp_path, monkeypatch)
    out = joint.delete_job("j1")
    assert out["n_files"] >= 3
    root = tmp_path / "runs_joint"
    assert not (root / "j1").exists()
    trashed = list((root / ".trash").iterdir())
    assert len(trashed) == 1 and (trashed[0] / "joint_summary.json").is_file()
    # 列表里不再出现，但回收站里的文件还在
    assert joint.list_jobs() == []


def test_start_stores_label(tmp_path: Path, monkeypatch) -> None:
    """任务名称（可选）：提交时收下、去掉首尾空格，列表里能读回来。"""
    root = tmp_path / "rj"
    root.mkdir(parents=True)
    monkeypatch.setattr(joint, "runs_root", lambda: root)
    monkeypatch.setattr(joint, "default_runs_root", lambda: root)
    monkeypatch.setattr(joint, "preview", lambda *a, **k: {"mode": "paired"})
    monkeypatch.setattr(joint, "_run", lambda *a, **k: None)   # 不真跑分析
    monkeypatch.setattr(joint, "_JOBS", {}, raising=False)

    job = joint.start("p1", run_id="r1", label="  候选配对 · kt14 × probe  ")
    assert job["label"] == "候选配对 · kt14 × probe"
    assert joint.get(job["joint_id"])["label"] == "候选配对 · kt14 × probe"
    # 留空时不该写进一个假的默认名
    job2 = joint.start("p1", run_id="r1")
    assert job2["label"] == ""


def test_start_stores_label(tmp_path: Path, monkeypatch) -> None:
    """任务名称（可选）：提交时收下、去掉首尾空格，列表里能读回来。"""
    root = tmp_path / "rj"
    root.mkdir(parents=True)
    monkeypatch.setattr(joint, "runs_root", lambda: root)
    monkeypatch.setattr(joint, "default_runs_root", lambda: root)
    monkeypatch.setattr(joint, "preview", lambda *a, **k: {"mode": "paired"})
    monkeypatch.setattr(joint, "_run", lambda *a, **k: None)   # 不真跑分析
    monkeypatch.setattr(joint, "_JOBS", {}, raising=False)

    job = joint.start("p1", run_id="r1", label="  候选配对 · kt14 × probe  ")
    assert job["label"] == "候选配对 · kt14 × probe"
    assert joint.get(job["joint_id"])["label"] == "候选配对 · kt14 × probe"
    # 留空时不该写进一个假的默认名
    job2 = joint.start("p1", run_id="r1")
    assert job2["label"] == ""


def test_find_protein_cells_falls_back(tmp_path: Path, monkeypatch) -> None:
    """纯模块任务没有分型时，要回退到同一样本里带 cluster 的任务。"""
    from cosmx_platform.services import protein_jobs as pj

    a = {"job_id": "a", "sample": "s1", "output_dir": str(tmp_path / "a")}
    b = {"job_id": "b", "sample": "s1", "output_dir": str(tmp_path / "b")}
    other = {"job_id": "c", "sample": "s2", "output_dir": str(tmp_path / "c")}
    (tmp_path / "a" / "qc").mkdir(parents=True)          # a 只有 qc
    (tmp_path / "b" / "cluster").mkdir(parents=True)
    (tmp_path / "b" / "cluster" / "protein_cells.csv").write_text(
        "cell_key,label\n1|1,T cell\n", encoding="utf-8")
    monkeypatch.setattr(pj, "scan_history", lambda limit=200: [other, b, a])

    p, src = joint._find_protein_cells(a)
    assert src == "b" and p.is_file()
    # 自己有分型时优先用自己的，不要串到别的任务
    p2, src2 = joint._find_protein_cells(b)
    assert src2 == "b" and p2 == p
    # 同一样本都没有 → 返回空，由调用方给出「只有构成对比」的说明
    (tmp_path / "b" / "cluster" / "protein_cells.csv").unlink()
    p3, src3 = joint._find_protein_cells(a)
    assert p3 is None and src3 == ""


def test_find_protein_cells_falls_back(tmp_path: Path, monkeypatch) -> None:
    """纯模块任务没有分型时，要回退到同一样本里带 cluster 的任务。"""
    from cosmx_platform.services import protein_jobs as pj

    a = {"job_id": "a", "sample": "s1", "output_dir": str(tmp_path / "a")}
    b = {"job_id": "b", "sample": "s1", "output_dir": str(tmp_path / "b")}
    other = {"job_id": "c", "sample": "s2", "output_dir": str(tmp_path / "c")}
    (tmp_path / "a" / "qc").mkdir(parents=True)          # a 只有 qc
    (tmp_path / "b" / "cluster").mkdir(parents=True)
    (tmp_path / "b" / "cluster" / "protein_cells.csv").write_text(
        "cell_key,label\n1|1,T cell\n", encoding="utf-8")
    monkeypatch.setattr(pj, "scan_history", lambda limit=200: [other, b, a])

    p, src = joint._find_protein_cells(a)
    assert src == "b" and p.is_file()
    # 自己有分型时优先用自己的，不要串到别的任务
    p2, src2 = joint._find_protein_cells(b)
    assert src2 == "b" and p2 == p
    # 同一样本都没有 → 返回空，由调用方给出「只有构成对比」的说明
    (tmp_path / "b" / "cluster" / "protein_cells.csv").unlink()
    p3, src3 = joint._find_protein_cells(a)
    assert p3 is None and src3 == ""
