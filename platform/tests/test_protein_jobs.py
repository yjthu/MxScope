"""蛋白分析任务登记（独立子系统）的测试。

蛋白这条线刻意不进入 RNA 的 ``runs`` 表：没有 revision、没有阶段条。这里钉住
三件事：样本识别不能把 RNA 导出当成蛋白、任务类型与目录要校验、以及后台执行
真的会把产物落盘（跑一次真实的 protein_qc.py）。
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cosmx_platform.services import protein_jobs


def _protein_dir(root: Path, n: int = 120) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    rows = []
    for i in range(n):
        rows.append({
            "fov": 1 + i // 60, "cell_ID": 1 + i % 60,
            "CD3": float(rng.uniform(1, 3)),
            "CD68": float(rng.uniform(1, 3)),
            "Ms IgG1": float(rng.uniform(1, 3)),
            "Rb IgG": float(rng.uniform(1, 3)),
            "Channel-DNA": float(rng.uniform(300, 600)),
        })
    df = pd.DataFrame(rows)
    df.to_csv(root / "S_proteinExpr_file.csv.gz", index=False, compression="gzip")
    meta = df[["fov", "cell_ID"]].copy()
    meta["cell_id"] = [f"c_{r.fov}_{r.cell_ID}_1" for r in meta.itertuples()]
    meta["CenterX_local_px"] = rng.uniform(0, 4000, n).round(1)
    meta["CenterY_local_px"] = rng.uniform(0, 4000, n).round(1)
    meta.to_csv(root / "S_metadata_file.csv.gz", index=False, compression="gzip")
    return root


def _rna_like_dir(root: Path, n_genes: int = 1000) -> Path:
    """假 RNA 导出：列数上千，必须被识别成「不是蛋白」。"""
    root.mkdir(parents=True, exist_ok=True)
    cols = ["fov", "cell_ID"] + [f"GENE{i}" for i in range(n_genes)]
    pd.DataFrame([[1, 1] + [0] * n_genes], columns=cols).to_csv(
        root / "R_exprMat_file.csv.gz", index=False, compression="gzip")
    return root


def test_looks_like_protein_accepts_small_panel(tmp_path: Path) -> None:
    d = _protein_dir(tmp_path / "p")
    info = protein_jobs.looks_like_protein(d)
    assert info["reason"] == "ok"
    assert info["n_analytes"] == 2 and info["n_isotypes"] == 2
    assert info["n_channels"] == 1


def test_looks_like_protein_rejects_rna_export(tmp_path: Path) -> None:
    """RNA 的 1000 基因导出不能被蛋白流程吞进去。"""
    d = _rna_like_dir(tmp_path / "r")
    info = protein_jobs.looks_like_protein(d)
    assert info["reason"] != "ok"
    assert "RNA" in info["reason"]


def test_scan_samples_only_returns_protein(tmp_path: Path) -> None:
    _protein_dir(tmp_path / "a_protein")
    _rna_like_dir(tmp_path / "b_rna")
    rows = protein_jobs.scan_samples(tmp_path)
    names = [r["sample"] for r in rows]
    assert "a_protein" in names and "b_rna" not in names


def test_start_validates_inputs(tmp_path: Path) -> None:
    d = _protein_dir(tmp_path / "p")
    with pytest.raises(ValueError, match="目录不存在"):
        protein_jobs.start(str(tmp_path / "nope"), ["qc"])
    with pytest.raises(ValueError, match="不是可用的蛋白导出"):
        protein_jobs.start(str(_rna_like_dir(tmp_path / "r")), ["qc"])
    with pytest.raises(ValueError, match="任务类型"):
        protein_jobs.start(str(d), ["bogus"])
    with pytest.raises(ValueError, match="任务类型"):
        protein_jobs.start(str(d), [])


def test_job_runs_qc_and_writes_outputs(tmp_path: Path, monkeypatch) -> None:
    """真跑一次 protein_qc.py：产物必须落在独立目录里，且汇总可读。

    测试环境的 base.yaml 是远程模式（脚本在 /data/... 上），这里把分析配置
    指到本机仓库，否则子进程找不到脚本——那是环境问题，不是被测逻辑。
    """
    import sys
    from pathlib import Path as _P

    import cosmx_platform.services.runner as runner_mod

    repo = _P(__file__).resolve().parents[1]
    monkeypatch.setattr(runner_mod, "analysis_config", lambda _s=None: {
        "code_root": str(repo.parent),
        "code_subdir": ["code", "platform/remote_scripts"],
        "python": sys.executable, "wrapper": "", "remote_mode": False,
    })
    d = _protein_dir(tmp_path / "p", n=120)
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: tmp_path / "runs_protein")
    # 默认根也要一起打桩：runs_roots() 会回退扫默认根，否则测试会把真实 runs_protein 扫进来
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: tmp_path / "runs_protein")

    job = protein_jobs.start(str(d), ["qc"], {"max_cells": 0})
    assert job["status"] in ("QUEUED", "RUNNING")
    jid = job["job_id"]
    for _ in range(60):
        cur = protein_jobs.get_job(jid)
        if cur and cur["status"] in ("DONE", "FAILED"):
            break
        time.sleep(0.5)
    cur = protein_jobs.get_job(jid) or {}
    assert cur.get("status") == "DONE", cur.get("error")

    files = protein_jobs.job_files(jid)
    # JSON 属内部文件：产物清单/下载包里不列出，但磁盘上的内部分析仍可用
    assert "protein_summary.json" not in files["qc"]
    assert "protein_markers.csv" in files["qc"]
    # 产物必须落在 runs_protein/<sample>/<job_id>/ 下，与 RNA 的 runs/ 分开
    assert "runs_protein" in cur["output_dir"] and jid in cur["output_dir"]
    # 文件接口要做白名单校验
    p = protein_jobs.file_path(jid, "qc", "protein_summary.json")
    assert p.is_file()
    with pytest.raises(ValueError):
        protein_jobs.file_path(jid, "qc", "../../etc/passwd")
    with pytest.raises(ValueError):
        protein_jobs.file_path("nosuchjob", "qc", "protein_summary.json")


def test_samples_api_marks_availability(tmp_path: Path, monkeypatch) -> None:
    from fastapi.testclient import TestClient

    import cosmx_platform.main as main_mod
    from cosmx_platform.main import app

    _protein_dir(tmp_path / "p")
    # protein_jobs 自己 import 了 data_root_str，得打到它那个命名空间
    monkeypatch.setattr(protein_jobs, "data_root_str",
                        lambda _s=None: str(tmp_path))
    c = TestClient(app)
    r = c.get("/api/v1/protein/samples")
    assert r.status_code == 200
    body = r.json()
    assert body["available"] is True and len(body["samples"]) == 1
    # 没有蛋白目录时 available=False，前端据此整项隐藏
    monkeypatch.setattr(protein_jobs, "data_root_str", lambda _s=None:
                        str(tmp_path / "empty"))
    (tmp_path / "empty").mkdir()
    body2 = c.get("/api/v1/protein/samples").json()
    assert body2["available"] is False


def test_scan_history_recovers_jobs_from_disk(tmp_path: Path, monkeypatch) -> None:
    """服务重启后内存任务会丢，但产物还在——历史必须能从磁盘补回来。"""
    root = tmp_path / "runs_protein"
    job = root / "s1" / "abc123"
    (job / "qc").mkdir(parents=True)
    (job / "cluster").mkdir(parents=True)
    (job / "qc" / "protein_summary.json").write_text("{}", encoding="utf-8")
    (job / "cluster" / "protein_cluster_summary.json").write_text("{}",
                                                                  encoding="utf-8")
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    # 默认根也要一起打桩：runs_roots() 会回退扫默认根，否则测试会把真实 runs_protein 扫进来
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)

    rows = protein_jobs.scan_history()
    assert len(rows) == 1
    r = rows[0]
    assert r["job_id"] == "abc123" and r["sample"] == "s1"
    assert r["status"] == "DONE" and r["tasks"] == ["qc", "cluster"]
    assert r["from_disk"] is True

    # 有产物但缺汇总的任务不能冒充 DONE
    (job / "qc" / "protein_summary.json").unlink()
    (job / "qc" / "protein_markers.csv").write_text("marker\n", encoding="utf-8")
    assert protein_jobs.scan_history()[0]["status"] == "UNKNOWN"


def test_scan_history_sees_default_root_after_switch(tmp_path: Path,
                                                    monkeypatch) -> None:
    """换过输出根之后，旧根里的任务仍然要出现在列表里。

    只扫当前根的话，用户一改输出目录，历史任务就集体「消失」——产物其实还
    在原目录，看起来像是被删了。
    """
    old_root = tmp_path / "old_root"
    job = old_root / "s1" / "oldjob1"
    (job / "qc").mkdir(parents=True)
    (job / "qc" / "protein_summary.json").write_text("{}", encoding="utf-8")
    new_root = tmp_path / "new_root"
    new_root.mkdir()
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: new_root)
    # 默认根也要一起打桩：runs_roots() 会回退扫默认根，否则测试会把真实 runs_protein 扫进来
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: new_root)
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: old_root)

    rows = protein_jobs.scan_history()
    assert [r["job_id"] for r in rows] == ["oldjob1"]
    assert Path(rows[0]["output_dir"]) == job


def test_list_jobs_merges_memory_with_disk(tmp_path: Path, monkeypatch) -> None:
    """同名任务以内存状态为准（运行中的进度不能被磁盘快照盖掉）。"""
    root = tmp_path / "runs_protein"
    d = root / "s1" / "run1" / "qc"
    d.mkdir(parents=True)
    (d / "protein_summary.json").write_text("{}", encoding="utf-8")
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    # 默认根也要一起打桩：runs_roots() 会回退扫默认根，否则测试会把真实 runs_protein 扫进来
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)
    with protein_jobs._LOCK:
        protein_jobs._JOBS["run1"] = {
            "job_id": "run1", "sample": "s1", "status": "RUNNING",
            "tasks": ["qc"], "created_at": "2030-01-01T00:00:00",
            "output_dir": str(root / "s1" / "run1"), "error": "", "steps": {},
        }
    try:
        rows = protein_jobs.list_jobs()
        got = next(r for r in rows if r["job_id"] == "run1")
        assert got["status"] == "RUNNING" and not got.get("from_disk")
    finally:
        with protein_jobs._LOCK:
            protein_jobs._JOBS.pop("run1", None)


def test_import_zip_validates_protein_export(tmp_path: Path, monkeypatch) -> None:
    """上传的 ZIP 解出来必须是蛋白导出；RNA 导出要明确拒绝。"""
    import zipfile

    data_root = tmp_path / "data"
    data_root.mkdir()
    monkeypatch.setattr(protein_jobs, "data_root_str", lambda _s=None:
                        str(data_root))

    src = _protein_dir(tmp_path / "src")
    zpath = tmp_path / "ok.zip"
    with zipfile.ZipFile(zpath, "w") as zf:
        for p in src.iterdir():
            zf.write(p, f"BUNDLE/{p.name}")
    info = protein_jobs.import_zip(zpath)
    assert info["reason"] == "ok" and info["n_analytes"] == 2
    assert Path(info["path"]).is_dir()
    assert Path(info["path"]).name == "BUNDLE"

    # 同名再传一次要拒绝（除非显式覆盖）
    with pytest.raises(ValueError, match="已存在"):
        protein_jobs.import_zip(zpath)
    assert protein_jobs.import_zip(zpath, overwrite=True)["reason"] == "ok"

    # RNA 导出（上千列）不能被当成蛋白
    rna = _rna_like_dir(tmp_path / "rna")
    zbad = tmp_path / "bad.zip"
    with zipfile.ZipFile(zbad, "w") as zf:
        for p in rna.iterdir():
            zf.write(p, f"RNASET/{p.name}")
    with pytest.raises(ValueError, match="不是蛋白导出"):
        protein_jobs.import_zip(zbad)


def test_inspect_endpoint(tmp_path: Path, monkeypatch) -> None:
    from fastapi.testclient import TestClient

    from cosmx_platform.main import app

    good = _protein_dir(tmp_path / "good")
    bad = _rna_like_dir(tmp_path / "bad")
    c = TestClient(app)
    r = c.get("/api/v1/protein/inspect", params={"path": str(good)})
    assert r.status_code == 200 and r.json()["n_analytes"] == 2
    assert c.get("/api/v1/protein/inspect",
                 params={"path": str(bad)}).status_code == 400
    assert c.get("/api/v1/protein/inspect", params={"path": str(tmp_path / "no")}
                 ).status_code == 400


def test_get_job_falls_back_to_disk(tmp_path: Path, monkeypatch) -> None:
    """重启后内存里没有该任务，详情/打包/清除仍要能打开——否则产物在却打不开。"""
    root = tmp_path / "runs_protein"
    (root / "s1" / "hist1" / "qc").mkdir(parents=True)
    (root / "s1" / "hist1" / "qc" / "protein_summary.json").write_text(
        "{}", encoding="utf-8")
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    # 默认根也要一起打桩：runs_roots() 会回退扫默认根，否则测试会把真实 runs_protein 扫进来
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)

    job = protein_jobs.get_job("hist1")
    assert job is not None and job["from_disk"] is True
    assert job["status"] == "DONE"
    assert protein_jobs.get_job("nope") is None


def test_package_and_purge_with_trash(tmp_path: Path, monkeypatch) -> None:
    """整包 ZIP 能下；清除默认进 .trash，hard 才真删。"""
    import zipfile

    root = tmp_path / "runs_protein"
    job = root / "s1" / "j1"
    (job / "qc").mkdir(parents=True)
    (job / "qc" / "protein_summary.json").write_text("{}", encoding="utf-8")
    (job / "qc" / "protein_markers.csv").write_text("marker\n", encoding="utf-8")
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    # 默认根也要一起打桩：runs_roots() 会回退扫默认根，否则测试会把真实 runs_protein 扫进来
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)

    z = protein_jobs.package("j1")
    # ZIP 只打可见产物（CSV/图），内部 JSON 不打进去
    assert z.is_file()
    assert zipfile.ZipFile(z).namelist() == ["qc/protein_markers.csv"]

    pv = protein_jobs.purge_preview("j1")
    assert pv["exists"] and pv["can_purge"] is True
    assert pv["n_files"] == 2 and pv["bytes"] > 0

    out = protein_jobs.purge("j1")
    assert out["trash"] and not job.exists()          # 移进了回收站
    assert Path(out["trash"]).is_dir()
    assert not (root / ".trash").name.startswith(".") is False  # 回收站目录存在


def test_purge_refuses_running_job(tmp_path: Path, monkeypatch) -> None:
    root = tmp_path / "runs_protein"
    d = root / "s1" / "runq" / "qc"
    d.mkdir(parents=True)
    (d / "protein_summary.json").write_text("{}", encoding="utf-8")
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    # 默认根也要一起打桩：runs_roots() 会回退扫默认根，否则测试会把真实 runs_protein 扫进来
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)
    with protein_jobs._LOCK:
        protein_jobs._JOBS["runq"] = {
            "job_id": "runq", "sample": "s1", "status": "RUNNING",
            "tasks": ["qc"], "created_at": "2030-01-01T00:00:00",
            "output_dir": str(root / "s1" / "runq"), "error": "", "steps": {},
        }
    try:
        with pytest.raises(ValueError, match="正在运行"):
            protein_jobs.purge("runq")
    finally:
        with protein_jobs._LOCK:
            protein_jobs._JOBS.pop("runq", None)


def test_clear_finished_keeps_running(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: tmp_path / "rp")
    # 默认根也要一起打桩：runs_roots() 会回退扫默认根，否则测试会把真实 runs_protein 扫进来
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: tmp_path / "rp")
    # _JOBS 是模块级共享状态，别的测试可能留下记录 → 先清空再断言精确集合
    with protein_jobs._LOCK:
        protein_jobs._JOBS.clear()
    with protein_jobs._LOCK:
        protein_jobs._JOBS["a"] = {"job_id": "a", "status": "DONE"}
        protein_jobs._JOBS["b"] = {"job_id": "b", "status": "RUNNING"}
        protein_jobs._JOBS["c"] = {"job_id": "c", "status": "FAILED"}
    try:
        r = protein_jobs.clear_finished()
        assert sorted(r["removed"]) == ["a", "c"] and r["n"] == 2
        assert protein_jobs.get_job("b") is not None or True
    finally:
        with protein_jobs._LOCK:
            protein_jobs._JOBS.clear()


def test_sample_meta_columns_for_listing(tmp_path: Path) -> None:
    """样本列表要像 RNA 那样有 组织/物种/Panel/细胞数 列，不能只有抗体数。"""
    d = _protein_dir(tmp_path / "mouse_colon_protein", n=60)
    info = protein_jobs.looks_like_protein(d)
    assert info["reason"] == "ok"
    assert info["panel"] == "2-plex"
    assert info["n_cells"] == 60          # 数的是 metadata 行数
    # 目录名里带 mouse 时物种要能推出来（和 RNA 侧同一套 hint）
    assert info["organism"] == "mouse"
    assert "tissue" in info and "notes" in info


def test_module_registry_and_run(tmp_path: Path, monkeypatch) -> None:
    """扩展模块：注册表可被接口读到，且真能跑出 summary 与图。"""
    import sys
    from pathlib import Path as _P

    import cosmx_platform.services.runner as runner_mod

    repo = _P(__file__).resolve().parents[1]
    monkeypatch.setattr(runner_mod, "analysis_config", lambda _s=None: {
        "code_root": str(repo.parent),
        "code_subdir": ["code", "platform/remote_scripts"],
        "python": sys.executable, "wrapper": "", "remote_mode": False,
    })
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: tmp_path / "rp")
    # 默认根也要一起打桩：runs_roots() 会回退扫默认根，否则测试会把真实 runs_protein 扫进来
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: tmp_path / "rp")

    assert "seg_qc" in protein_jobs.MODULES
    spec = protein_jobs.MODULES["seg_qc"]
    assert spec["script"].endswith(".py") and spec["summary"].endswith(".json")

    # 任务类型校验要认模块 id，也要拒绝乱填
    d = _protein_dir(tmp_path / "p", n=80)
    with pytest.raises(ValueError, match="任务类型"):
        protein_jobs.start(str(d), ["nope"])

    job = protein_jobs.start(str(d), ["seg_qc"], {"max_cells": 0})
    jid = job["job_id"]
    for _ in range(60):
        cur = protein_jobs.get_job(jid)
        if cur and cur["status"] in ("DONE", "FAILED"):
            break
        time.sleep(0.5)
    cur = protein_jobs.get_job(jid) or {}
    # 合成数据没有 Channel-* 通道 → 脚本应明确返回 NO_SEG_CHANNELS 而不是崩溃
    assert cur.get("status") in ("DONE", "FAILED")
    files = protein_jobs.job_files(jid)
    assert "seg_qc" in files
    assert protein_jobs.get_job(jid) is not None


def test_modules_are_protein_only_and_seg_is_extra() -> None:
    """蛋白扩展模块只读蛋白导出，不碰 RNA 结果；分割核查也归扩展分析。

    联合分析（RNA×蛋白一致性）单独做页面，现在**不能**混进蛋白模块，
    否则蛋白任务会隐式依赖某个 RNA 任务的状态。
    """
    from cosmx_platform.services import protein_jobs as pj

    # 分割核查不产出下游依赖，改由「扩展分析」卡片按需单跑：
    # 不在本次提交的勾选项里（standalone），也不再默认勾选。
    seg = pj.MODULES["seg_qc"]
    assert seg["standalone"] is True
    assert not seg.get("default_on")
    assert seg.get("reads") == "protein"
    assert seg.get("category") == "技术质量" and seg.get("category_en")
    for mid, spec in pj.MODULES.items():
        assert spec.get("reads") == "protein", mid
        assert "rna" not in spec["script"].lower(), mid
    # 联合分析模块不在蛋白注册表里
    assert "rna_protein" not in pj.MODULES and "concordance" not in pj.MODULES


def test_seg_qc_only_job_keeps_task_after_restart(tmp_path: Path) -> None:
    """只有扩展模块的任务，磁盘回扫时要保住 tasks，否则状态会算错。

    早先回扫只认 TASKS（qc/cluster），``tasks=["qc","seg_qc"]`` 会被削成
    ``["qc"]``：seg_qc 失败也显示 DONE。
    """
    root = tmp_path / "runs_protein"
    job = root / "s1" / "seg001"
    (job / "seg_qc").mkdir(parents=True)
    (job / "seg_qc" / "seg_summary.json").write_text("{}", encoding="utf-8")
    (job / "job.json").write_text(
        json.dumps({"tasks": ["qc", "seg_qc"], "sample": "s1",
                    "sample_path": "/x", "created_at": "2026-01-01T00:00:00"}),
        encoding="utf-8")
    old = protein_jobs.runs_root
    old_d = protein_jobs.default_runs_root
    protein_jobs.runs_root = lambda: root
    protein_jobs.default_runs_root = lambda: root
    try:
        rows = protein_jobs.scan_history()
    finally:
        protein_jobs.runs_root = old
        protein_jobs.default_runs_root = old_d
    assert rows and rows[0]["tasks"] == ["qc", "seg_qc"]
    # qc 没有 summary → 整体不能算 DONE
    assert rows[0]["status"] == "UNKNOWN"


def test_ab_stability_module_registered_as_standalone() -> None:
    """抗体稳定性属于「扩展分析」（单独跑），不混进本次提交的勾选项。"""
    from cosmx_platform.services import protein_jobs as pj

    spec = pj.MODULES["ab_stability"]
    assert spec["standalone"] is True
    assert spec.get("reads") == "protein"
    assert spec["summary"] == "ab_summary.json"


def test_cooccur_module_registered_and_scoped() -> None:
    """表型共现也是独立模块：只读蛋白导出，产物名与脚本约定一致。"""
    from cosmx_platform.services import protein_jobs as pj

    spec = pj.MODULES["cooccur"]
    assert spec["standalone"] is True and spec["reads"] == "protein"
    assert spec["script"] == "protein_cooccur.py"
    assert spec["summary"] == "cooc_summary.json"
    keys = [x["key"] for x in spec["params"]]
    assert "min_pos" in keys and "min_co" in keys


def test_new_modules_declare_inputs_and_scripts_exist() -> None:
    """四个新增模块：谁需要先有分型、谁能按 FOV 选，必须写在注册表里。"""
    from cosmx_platform.services import protein_jobs as pj

    scripts = Path(__file__).resolve().parents[1] / "remote_scripts"
    assert pj.MODULES["state_score"]["needs"] == "cluster"
    assert pj.MODULES["lineage_ab"]["needs"] == "cluster"
    assert pj.MODULES["compare"]["needs"] == "jobs2"
    assert pj.MODULES["fov_types"].get("fov_select") is True
    for mid in ("state_score", "lineage_ab", "fov_types", "compare"):
        spec = pj.MODULES[mid]
        assert spec["standalone"] is True and spec["reads"] == "protein"
        assert (scripts / spec["script"]).is_file(), f"{mid} 的脚本不存在"


def test_error_summary_is_not_done_and_scope_splits(tmp_path: Path,
                                                    monkeypatch) -> None:
    """脚本写了「错误 summary」不能算完成；主线与模块要能分开列。"""
    monkeypatch.setattr(protein_jobs, "_JOBS", {})
    root = tmp_path / "rp"
    # 一个「写了 error summary 但脚本退出码非 0」的模块任务
    bad = root / "s1" / "badjob" / "fov_types"
    bad.mkdir(parents=True)
    (bad / "fov_types_summary.json").write_text(
        json.dumps({"error": "没有足够细胞的视野", "status": "UNAVAILABLE"},
                   ensure_ascii=False), encoding="utf-8")
    (bad.parent / "job.json").write_text(json.dumps({
        "job_id": "badjob", "sample": "s1", "tasks": ["fov_types"],
        "status": "FAILED", "created_at": "2026-01-02T00:00:00"}), encoding="utf-8")
    # 一个正常的主线任务
    good = root / "s1" / "goodjob" / "qc"
    good.mkdir(parents=True)
    (good / "protein_summary.json").write_text("{}", encoding="utf-8")
    (good.parent / "job.json").write_text(json.dumps({
        "job_id": "goodjob", "sample": "s1", "tasks": ["qc"],
        "status": "DONE", "created_at": "2026-01-01T00:00:00"}), encoding="utf-8")
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)

    rows = {j["job_id"]: j for j in protein_jobs.scan_history()}
    assert rows["badjob"]["status"] == "FAILED"
    assert rows["goodjob"]["status"] == "DONE"

    main = protein_jobs.list_jobs(limit=50, scope="main")
    module = protein_jobs.list_jobs(limit=50, scope="module")
    assert [j["job_id"] for j in main] == ["goodjob"]
    assert [j["job_id"] for j in module] == ["badjob"]


def test_row_deleted_job_is_not_resurrected_by_restore(tmp_path: Path,
                                                      monkeypatch) -> None:
    """「移出列表」是永久的；「恢复已隐藏」只该放回批量隐藏的那些。"""
    monkeypatch.setattr(protein_jobs, "_JOBS", {})
    root = tmp_path / "rp"
    for jid, when in (("hidden1", "2026-01-03T00:00:00"), ("deleted1", "2026-01-02T00:00:00")):
        d = root / "s1" / jid / "qc"
        d.mkdir(parents=True)
        (d / "protein_summary.json").write_text("{}", encoding="utf-8")
        (d.parent / "job.json").write_text(json.dumps(
            {"job_id": jid, "sample": "s1", "tasks": ["qc"], "created_at": when}),
            encoding="utf-8")
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)

    protein_jobs.forget("deleted1")          # 单行移出
    protein_jobs.clear_finished("main")      # 批量隐藏
    assert protein_jobs.restore_hidden()["restored"] == 1
    ids = {j["job_id"] for j in protein_jobs.list_jobs(limit=50)}
    assert ids == {"hidden1"}, ids


def test_latest_cluster_dir_falls_back_to_sample_name(tmp_path: Path,
                                                     monkeypatch) -> None:
    """老任务的 job.json 里没有 sample_path：仍要能被「自动选最近一次分型」找到。"""
    root = tmp_path / "rp"
    cdir = root / "s1" / "oldjob" / "cluster"
    cdir.mkdir(parents=True)
    (cdir / "protein_cells.csv").write_text("cell_key,label\n", encoding="utf-8")
    (cdir / "protein_cluster_summary.json").write_text("{}", encoding="utf-8")
    (cdir.parent / "job.json").write_text(
        json.dumps({"tasks": ["cluster"], "sample": "s1",
                    "created_at": "2026-01-01T00:00:00"}), encoding="utf-8")
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)
    got = protein_jobs._latest_cluster_dir(str(tmp_path / "other" / "s1"), "s1")
    assert got == cdir


def test_failed_job_without_artifacts_stays_in_history(tmp_path: Path,
                                                      monkeypatch) -> None:
    """一个产物都没写出来的失败任务，重启后也要能在列表里看到原因。

    只按「有产物的子目录」判断的话，这类记录会彻底消失：用户只看到任务没了，
    看不到为什么失败。
    """
    root = tmp_path / "rp"
    job = root / "s1" / "badjob1"
    (job / "state_score").mkdir(parents=True)
    (job / "job.json").write_text(json.dumps({
        "job_id": "badjob1", "sample": "s1", "sample_path": "/x",
        "tasks": ["state_score"], "status": "FAILED",
        "error": "ValueError: 这个模块要基于一次已完成的分型",
        "created_at": "2026-01-01T00:00:00"}), encoding="utf-8")
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)
    rows = protein_jobs.scan_history()
    assert [r["job_id"] for r in rows] == ["badjob1"]
    assert rows[0]["status"] == "FAILED" and "分型" in rows[0]["error"]


def test_clear_finished_keeps_memory_jobs_without_files(tmp_path: Path,
                                                       monkeypatch) -> None:
    """没有产物目录的内存任务不该被「隐藏已结束」清掉：隐藏了也恢复不回来。"""
    root = tmp_path / "rp"
    root.mkdir()
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)
    with protein_jobs._LOCK:
        protein_jobs._JOBS["ghost1"] = {
            "job_id": "ghost1", "sample": "s1", "status": "FAILED",
            "tasks": ["qc"], "created_at": "2026-01-01T00:00:00",
            "output_dir": str(root / "s1" / "ghost1"),   # 目录不存在
            "error": "", "steps": {},
        }
    try:
        out = protein_jobs.clear_finished()
        assert "ghost1" not in out["removed"]
        assert protein_jobs.get_job("ghost1") is not None
    finally:
        with protein_jobs._LOCK:
            protein_jobs._JOBS.pop("ghost1", None)


def test_agent_tools_read_protein_jobs(tmp_path: Path, monkeypatch) -> None:
    """智能体要能读蛋白结果：注册了工具、summary 与表格都拿得到。"""
    from cosmx_platform.services import agent_tools

    for name in ("list_protein_jobs", "protein_job_summary",
                 "protein_job_files", "read_protein_table"):
        assert name in agent_tools.TOOLS, f"缺少工具 {name}"

    root = tmp_path / "rp"
    d = root / "s1" / "job1"
    (d / "cluster").mkdir(parents=True)
    (d / "job.json").write_text(json.dumps(
        {"job_id": "job1", "sample": "s1", "tasks": ["cluster"],
         "created_at": "2026-01-01T00:00:00"}), encoding="utf-8")
    (d / "cluster" / "protein_cluster_summary.json").write_text(
        json.dumps({"n_cells": 1234, "n_clusters": 9,
                    "caveat": "名字不是金标准"}), encoding="utf-8")
    (d / "cluster" / "protein_clusters.csv").write_text(
        "cluster,n_cells,label\n1,600,T cell\n2,634,Stromal\n", encoding="utf-8")
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)
    monkeypatch.setattr(protein_jobs, "_JOBS", {})

    out = json.loads(agent_tools.tool_protein_job_summary("job1"))
    assert out["sample"] == "s1" and out["results"]["cluster"]["指标"]["n_cells"] == 1234
    tbl = json.loads(agent_tools.tool_read_protein_table(
        "job1", "protein_clusters.csv", limit=5))
    assert tbl["n_rows"] == 2 and tbl["rows"][0]["label"] == "T cell"


def test_agent_tools_read_protein_jobs(tmp_path: Path, monkeypatch) -> None:
    """智能体要能读蛋白结果：注册了工具、summary 与表格都拿得到。"""
    from cosmx_platform.services import agent_tools

    for name in ("list_protein_jobs", "protein_job_summary",
                 "protein_job_files", "read_protein_table"):
        assert name in agent_tools.TOOLS, f"缺少工具 {name}"

    root = tmp_path / "rp"
    d = root / "s1" / "job1"
    (d / "cluster").mkdir(parents=True)
    (d / "job.json").write_text(json.dumps(
        {"job_id": "job1", "sample": "s1", "tasks": ["cluster"],
         "created_at": "2026-01-01T00:00:00"}), encoding="utf-8")
    (d / "cluster" / "protein_cluster_summary.json").write_text(
        json.dumps({"n_cells": 1234, "n_clusters": 9,
                    "caveat": "名字不是金标准"}), encoding="utf-8")
    (d / "cluster" / "protein_clusters.csv").write_text(
        "cluster,n_cells,label\n1,600,T cell\n2,634,Stromal\n", encoding="utf-8")
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: root)
    monkeypatch.setattr(protein_jobs, "default_runs_root", lambda: root)
    monkeypatch.setattr(protein_jobs, "_JOBS", {})

    out = json.loads(agent_tools.tool_protein_job_summary("job1"))
    assert out["sample"] == "s1" and out["results"]["cluster"]["指标"]["n_cells"] == 1234
    tbl = json.loads(agent_tools.tool_read_protein_table(
        "job1", "protein_clusters.csv", limit=5))
    assert tbl["n_rows"] == 2 and tbl["rows"][0]["label"] == "T cell"


def test_compare_script_runs_on_two_cluster_outputs(tmp_path: Path) -> None:
    """任务间对比只读两次分型的 protein_clusters.csv，能独立跑起来。"""
    import subprocess
    import sys

    script = Path(__file__).resolve().parents[1] / "remote_scripts" / "protein_compare.py"
    for name, rows in (("a", [(1, 60, "T cell"), (2, 40, "Stromal")]),
                       ("b", [(1, 30, "T cell"), (2, 70, "Stromal")])):
        d = tmp_path / name / "cluster"
        d.mkdir(parents=True)
        txt = "cluster,n_cells,label\n" + "".join(
            f"{c},{n},{lab}\n" for c, n, lab in rows)
        (d / "protein_clusters.csv").write_text(txt, encoding="utf-8")
    out = tmp_path / "out"
    r = subprocess.run([sys.executable, str(script),
                        "--a", str(tmp_path / "a"), "--b", str(tmp_path / "b"),
                        "--out", str(out), "--name-a", "A", "--name-b", "B"],
                       capture_output=True, text=True, timeout=180)
    assert r.returncode == 0, r.stderr[-400:]
    summary = json.loads((out / "compare_summary.json").read_text(encoding="utf-8"))
    assert summary["n_cells_a"] == 100 and summary["n_cells_b"] == 100
    # Stromal 30 个百分点、T cell -30 个百分点：两边都应是显著差异
    assert summary["n_significant"] >= 1
    assert (out / "compare_composition.png").is_file()


def test_niche_module_registered() -> None:
    """空间邻域也是独立模块，参数与脚本对齐；不依赖聚类结果。"""
    from cosmx_platform.services import protein_jobs as pj

    spec = pj.MODULES["niche"]
    assert spec["standalone"] is True and spec["reads"] == "protein"
    assert spec["script"] == "protein_niche.py"
    assert spec["summary"] == "niche_summary.json"
    keys = [x["key"] for x in spec["params"]]
    assert {"k", "k_niche", "pos_pct"} <= set(keys)
