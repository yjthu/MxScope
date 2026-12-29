"""蛋白导出的 FOV 样本拆分：与 RNA 同样的两段式流程与清单读取。

覆盖：
1. 带多样本 FOVindexing.csv 的蛋白目录扫描时自动拆分，子样本读取只含自己的 FOV；
2. 手工 FOV 映射表：预览 → 确认拆分（暂存、不注册）→ 确认样本注册；
3. 重复注册拦截、跨父同名允许、父目录/待注册目录不能直接跑任务。
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import yaml
from fastapi.testclient import TestClient

import cosmx_platform.config as config_mod
import cosmx_platform.main as main_mod
import cosmx_platform.services.runner as runner_mod
from cosmx_platform.main import app
from cosmx_platform.services import protein, protein_fov, protein_jobs


def _write_protein(root: Path, name: str, n_fov: int = 4, per_fov: int = 12,
                   prefix: str | None = None, fovindex: str | None = None) -> Path:
    d = root / name
    d.mkdir(parents=True, exist_ok=True)
    pref = prefix or name
    rng = np.random.default_rng(11)
    rows = []
    for fov in range(1, n_fov + 1):
        for j in range(1, per_fov + 1):
            rows.append({
                "fov": fov, "cell_ID": 1000 * fov + j,
                "CD3": float(rng.uniform(50, 120) if j % 3 == 1 else rng.uniform(1, 4)),
                "CD68": float(rng.uniform(40, 90) if j % 3 == 2 else rng.uniform(1, 4)),
                "Ms IgG1": float(rng.uniform(1, 4)),
                "Rb IgG": float(rng.uniform(1, 4)),
                "Channel-DNA": float(rng.uniform(300, 600)),
            })
    expr = pd.DataFrame(rows)
    expr.to_csv(d / f"{pref}_proteinExpr_file.csv.gz", index=False, compression="gzip")
    meta = expr[["fov", "cell_ID"]].copy()
    meta["cell_id"] = [f"c_{r.fov}_{r.cell_ID}_1" for r in meta.itertuples()]
    meta["CenterX_local_px"] = rng.uniform(0, 3000, len(meta)).round(1)
    meta["CenterY_local_px"] = rng.uniform(0, 3000, len(meta)).round(1)
    meta.to_csv(d / f"{pref}_metadata_file.csv.gz", index=False, compression="gzip")
    pd.DataFrame([
        {"Slide": 1, "FOV": fov, "X_mm": 0.1 * fov, "Y_mm": 0.0}
        for fov in range(1, n_fov + 1)
    ]).to_csv(d / f"{pref}_fov_positions_file.csv.gz", index=False, compression="gzip")
    if fovindex is not None:
        (d / "FOVindexing.csv").write_text(fovindex, encoding="utf-8")
    return d


def _settings(tmp_path: Path):
    cfg = tmp_path / "config"
    cfg.mkdir(exist_ok=True)
    (cfg / "base.yaml").write_text(yaml.safe_dump({
        "analysis": {"remote_mode": False,
                     "local_data_root": str(tmp_path / "data")},
    }), encoding="utf-8")
    return SimpleNamespace(home=tmp_path, config_dir=cfg,
                           state_dir=tmp_path / "state",
                           config_profile="", ssh_password="")


def _client(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    s = _settings(tmp_path)
    repo = Path(__file__).resolve().parents[1]
    monkeypatch.setattr(config_mod, "get_settings", lambda: s)
    monkeypatch.setattr(main_mod, "get_settings", lambda: s)
    monkeypatch.setattr(main_mod, "_require_entitlement", lambda: None)
    monkeypatch.setattr(protein_jobs, "data_root_str",
                        lambda _s=None: str(tmp_path / "data"))
    monkeypatch.setattr(protein_jobs, "runs_root", lambda: tmp_path / "runs_protein")
    monkeypatch.setattr(protein_jobs, "default_runs_root",
                        lambda: tmp_path / "runs_protein")
    monkeypatch.setattr(runner_mod, "analysis_config", lambda _s=None: {
        "code_root": str(repo.parent),
        "code_subdir": ["code", "platform/remote_scripts"],
        "python": sys.executable, "wrapper": "", "remote_mode": False,
    })
    return TestClient(app), s


def test_protein_auto_split_and_manifest_reader(tmp_path: Path, monkeypatch) -> None:
    data = tmp_path / "data"
    _write_protein(data, "pmix", n_fov=4, per_fov=10,
                   fovindex="FOV,sample_id\n1,S1\n2,S1\n3,S2\n4,S2\n")
    _write_protein(data, "pplain", n_fov=2, per_fov=8)
    client, _s = _client(tmp_path, monkeypatch)

    r = client.get("/api/v1/protein/samples", params={"path": str(data)})
    assert r.status_code == 200, r.text
    rows = {Path(x["path"]).name: x for x in r.json()["samples"]}
    assert "pmix" in rows and "pplain" in rows
    assert {"S1", "S2"} <= set(rows), rows.keys()
    assert rows["S1"]["split_child"] is True
    assert rows["S1"]["display_name"] == "S1"
    assert rows["pplain"].get("split_children") == []
    assert sorted(Path(p).name for p in rows["pmix"]["split_children"]) == ["S1", "S2"]
    assert rows["S1"]["path_key"] != rows["S2"]["path_key"]

    # 子样本目录只有过滤后的 metadata/positions/index + 清单，没有复制表达矩阵
    child = data / "S1"
    assert not (child / "pmix_proteinExpr_file.csv.gz").exists()
    man = json.loads((child / "_fov_subset.json").read_text(encoding="utf-8"))
    assert set(str(x) for x in man["fovs"]) == {"1", "2"}
    assert man["parent_sample_id"] == "pmix"

    # 读取层按清单从父目录取矩阵并只保留子样本的 FOV
    b = protein.load_bundle(child)
    assert b.n_fov == 2 and b.n_cells == 20
    assert set(b.cells["fov"].astype(str)) == {"1", "2"}
    assert b.source["split_parent"].endswith("pmix")
    assert b.source["split_fovs"] == "1,2"
    assert b.cells["x_local"].notna().all()
    info = protein_jobs.looks_like_protein(child)
    assert info["reason"] == "ok" and info["split_child"] is True
    assert info["display_name"] == "S1" and info["n_cells"] == 20

    # 父目录此时已拆分，不能直接提交分析
    with pytest.raises(ValueError, match="子样本|FOV"):
        protein_jobs.start(str(data / "pmix"), ["qc"])
    reg = client.get("/api/v1/protein/samples", params={"registry": 1}).json()["samples"]
    names = {Path(x["path"]).name for x in reg}
    assert {"S1", "S2", "pplain", "pmix"} <= names


def test_protein_manual_fov_map_two_phase_and_guards(tmp_path: Path, monkeypatch) -> None:
    data = tmp_path / "data"
    # 只有 FOV 列的索引无法自动判断样本来源 → 走手工 FOV 表两段式
    parent = _write_protein(data, "pman", n_fov=4, per_fov=8,
                            fovindex="FOV\n1\n2\n3\n4\n")
    client, _s = _client(tmp_path, monkeypatch)
    scan = client.get("/api/v1/protein/samples", params={"path": str(data)})
    assert scan.status_code == 200
    assert [Path(x["path"]).name for x in scan.json()["samples"]] == ["pman"]
    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n4,B\n"

    pv = client.post("/api/v1/protein/fov-map/preview",
                     json={"path": str(parent), "sheet": mapping})
    assert pv.status_code == 200, pv.text
    body = pv.json()
    assert body["ok"] is True and body["will_split"] is True
    assert [(x["sample_id"], x["display_name"], x["n_fov"]) for x in body["samples"]] == [
        ("A", "A", 2), ("B", "B", 2)]
    assert not (data / "A").exists() and not (data / "B").exists()

    # 确认拆分：只建目录 + 暂存，不注册
    sp = client.post("/api/v1/protein/fov-map/split",
                     json={"path": str(parent), "sheet": mapping})
    assert sp.status_code == 200, sp.text
    sb = sp.json()
    assert sb["pending"] is True and sb["mapping"] is True
    assert set(sb["created"]) == {"A", "B"} and sb["n_fov_analyzed"] == 4
    assert (data / "A" / "_fov_subset.json").is_file()
    assert (parent / "FOVindexing_manual.csv").is_file()
    assert protein_fov.has_pending_split(parent) is True
    assert set(Path(x["path"]).name for x in client.get(
        "/api/v1/protein/samples", params={"registry": 1}).json()["samples"]) == {"pman"}
    # 待注册期间列表标 pending 且不能选用父目录跑任务
    listed = client.get("/api/v1/protein/samples", params={"registry": 1}).json()["samples"]
    row = next(x for x in listed if Path(x["path"]).name == "pman")
    assert row["pending_split"] is True and row["split_children"] == []
    rj = client.post("/api/v1/protein/jobs", json={"sample": str(parent), "tasks": ["qc"]})
    assert rj.status_code == 400 and "待确认" in rj.text

    # 同一张表重复确认拆分幂等；换表被拒；待确认查看接口可用
    sp2 = client.post("/api/v1/protein/fov-map/split",
                      json={"path": str(parent), "sheet": mapping})
    assert sp2.status_code == 200 and sp2.json().get("already_split") is True
    assert client.post("/api/v1/protein/fov-map/split", json={
        "path": str(parent), "sheet": "FOV,sample_id\n1,X\n2,X\n3,Y\n4,Y\n"}).status_code == 400
    pending = client.get("/api/v1/protein/fov-map/pending", params={"path": str(parent)})
    assert pending.status_code == 200
    assert [x["sample_id"] for x in pending.json()["samples"]] == ["A", "B"]
    assert client.get("/api/v1/protein/fov-map/pending",
                      params={"path": str(data / "A")}).status_code == 400

    # 确认样本注册：子样本加入蛋白注册表并挂到父目录下
    reg = client.post("/api/v1/protein/fov-map/register", json={"path": str(parent)})
    assert reg.status_code == 200, reg.text
    rb = reg.json()
    assert rb["registered"] == 2 and set(rb["children"]) == {"A", "B"}
    assert protein_fov.has_pending_split(parent) is False
    rows = client.get("/api/v1/protein/samples", params={"registry": 1}).json()["samples"]
    by_name = {Path(x["path"]).name: x for x in rows}
    assert by_name["A"]["split_child"] is True and by_name["A"]["display_name"] == "A"
    pman = by_name["pman"]
    assert pman["pending_split"] is False
    assert sorted(Path(p).name for p in pman["split_children"]) == ["A", "B"]

    # 子样本可真正跑蛋白 QC（读取清单 + 过滤父矩阵）
    job = protein_jobs.start(str(data / "A"), ["qc"], {"max_cells": 0})
    cur = {}
    for _ in range(120):
        cur = protein_jobs.get_job(job["job_id"]) or {}
        if cur.get("status") in ("DONE", "FAILED"):
            break
        time.sleep(0.25)
    assert cur.get("status") == "DONE", cur.get("error")
    summ = json.loads((Path(cur["output_dir"]) / "qc" / "protein_summary.json")
                      .read_text(encoding="utf-8"))
    assert summ["n_cells"] == 16 and summ["n_fov"] == 2

    # 已注册后再注册 / 再拆：拒绝
    assert client.post("/api/v1/protein/fov-map/register",
                       json={"path": str(parent)}).status_code == 400
    again = client.post("/api/v1/protein/fov-map/split",
                        json={"path": str(parent), "sheet": mapping})
    assert again.status_code == 400 and "不能重复注册" in again.text
    # 拆分后的目录不能再作为父目录拆
    r_dup = client.post("/api/v1/protein/fov-map/preview",
                        json={"path": str(data / "A"), "sheet": mapping})
    assert r_dup.status_code == 400 and "不能再拆" in r_dup.text


def test_protein_fov_cross_parent_same_names_and_top_name_conflict(
        tmp_path: Path, monkeypatch) -> None:
    data = tmp_path / "data"
    a = _write_protein(data, "pa", n_fov=4, per_fov=6, fovindex="FOV\n1\n2\n3\n4\n")
    b = _write_protein(data, "pb", n_fov=4, per_fov=6, fovindex="FOV\n1\n2\n3\n4\n")
    _write_protein(data, "X", n_fov=2, per_fov=4)
    client, _s = _client(tmp_path, monkeypatch)
    scan = client.get("/api/v1/protein/samples", params={"path": str(data)})
    assert scan.status_code == 200
    names = {Path(x["path"]).name for x in scan.json()["samples"]}
    assert {"pa", "pb", "X"} <= names
    conflict_sheet = "FOV,sample_id\n1,X\n2,X\n3,Y\n4,Y\n"
    pv_conf = client.post("/api/v1/protein/fov-map/preview",
                          json={"path": str(a), "sheet": conflict_sheet})
    assert pv_conf.status_code == 400 and "不能重复注册" in pv_conf.text and "X" in pv_conf.text
    # 冲突表不写映射、不建目录
    assert not (a / "FOVindexing_manual.csv").exists()
    assert not (data / "Y").exists()

    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n4,B\n"
    # pa：正常拆 A/B
    sp_a = client.post("/api/v1/protein/fov-map/split",
                       json={"path": str(a), "sheet": mapping})
    assert sp_a.status_code == 200, sp_a.text
    assert client.post("/api/v1/protein/fov-map/register",
                       json={"path": str(a)}).status_code == 200
    # pb：相同短名 A/B 允许（内部自动 pb__A / pb__B）
    pv_b = client.post("/api/v1/protein/fov-map/preview",
                       json={"path": str(b), "sheet": mapping})
    assert pv_b.status_code == 200, pv_b.text
    got = [(x["sample_id"], x["display_name"]) for x in pv_b.json()["samples"]]
    assert got == [("pb__A", "A"), ("pb__B", "B")], got
    sp_b = client.post("/api/v1/protein/fov-map/split",
                       json={"path": str(b), "sheet": mapping})
    assert sp_b.status_code == 200, sp_b.text
    reg_b = client.post("/api/v1/protein/fov-map/register", json={"path": str(b)})
    assert reg_b.status_code == 200 and set(reg_b.json()["children"]) == {"pb__A", "pb__B"}
    rows = client.get("/api/v1/protein/samples", params={"registry": 1}).json()["samples"]
    by_name = {Path(x["path"]).name: x for x in rows}
    assert by_name["A"]["display_name"] == by_name["pb__A"]["display_name"] == "A"
    assert by_name["A"]["path_key"] != by_name["pb__A"]["path_key"]
    assert sorted(Path(p).name for p in by_name["pa"]["split_children"]) == ["A", "B"]
    assert sorted(Path(p).name for p in by_name["pb"]["split_children"]) == ["pb__A", "pb__B"]


def test_protein_zip_upload_auto_splits_multi_fov(tmp_path: Path, monkeypatch) -> None:
    """蛋白 ZIP 上传解出多 FOV 样本时，与 RNA 上传 ZIP 一样自动拆分并登记子样本。"""
    import io
    import zipfile

    data = tmp_path / "data"
    data.mkdir(parents=True, exist_ok=True)
    src = _write_protein(tmp_path / "build", "pmix_zip", n_fov=4, per_fov=6,
                         fovindex="FOV,sample_id\n1,U1\n2,U1\n3,U2\n4,U2\n")
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in src.iterdir():
            zf.write(p, f"pmix_zip/{p.name}")
    client, _s = _client(tmp_path, monkeypatch)
    r = client.post("/api/v1/protein/upload", params={"name": "uploaded_prot"},
                    content=buf.getvalue(),
                    headers={"Content-Type": "application/zip"})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["split"]["created"] == ["U1", "U2"]
    dest = data / "_protein_uploads" / "uploaded_prot"
    assert (dest / "_fov_subset.json").exists() is False
    assert (dest.parent / "U1" / "_fov_subset.json").is_file()
    assert (dest.parent / "U2" / "_fov_subset.json").is_file()
    rows = client.get("/api/v1/protein/samples", params={"registry": 1}).json()["samples"]
    by_name = {Path(x["path"]).name: x for x in rows}
    assert {"uploaded_prot", "U1", "U2"} <= set(by_name)
    assert sorted(Path(p).name for p in by_name["uploaded_prot"]["split_children"]) == ["U1", "U2"]
    # 上传后的子样本同样可读取过滤后的蛋白矩阵
    b = protein.load_bundle(dest.parent / "U1")
    assert b.n_cells == 12 and b.n_fov == 2


def test_protein_zip_upload_auto_splits_multi_fov(tmp_path: Path, monkeypatch) -> None:
    """蛋白 ZIP 上传解出多 FOV 样本时，与 RNA 上传 ZIP 一样自动拆分并登记子样本。"""
    import io
    import zipfile

    data = tmp_path / "data"
    data.mkdir(parents=True, exist_ok=True)
    src = _write_protein(tmp_path / "build", "pmix_zip", n_fov=4, per_fov=6,
                         fovindex="FOV,sample_id\n1,U1\n2,U1\n3,U2\n4,U2\n")
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in src.iterdir():
            zf.write(p, f"pmix_zip/{p.name}")
    client, _s = _client(tmp_path, monkeypatch)
    r = client.post("/api/v1/protein/upload", params={"name": "uploaded_prot"},
                    content=buf.getvalue(),
                    headers={"Content-Type": "application/zip"})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["split"]["created"] == ["U1", "U2"]
    dest = data / "_protein_uploads" / "uploaded_prot"
    assert (dest / "_fov_subset.json").exists() is False
    assert (dest.parent / "U1" / "_fov_subset.json").is_file()
    assert (dest.parent / "U2" / "_fov_subset.json").is_file()
    rows = client.get("/api/v1/protein/samples", params={"registry": 1}).json()["samples"]
    by_name = {Path(x["path"]).name: x for x in rows}
    assert {"uploaded_prot", "U1", "U2"} <= set(by_name)
    assert sorted(Path(p).name for p in by_name["uploaded_prot"]["split_children"]) == ["U1", "U2"]
    # 上传后的子样本同样可读取过滤后的蛋白矩阵
    b = protein.load_bundle(dest.parent / "U1")
    assert b.n_cells == 12 and b.n_fov == 2
