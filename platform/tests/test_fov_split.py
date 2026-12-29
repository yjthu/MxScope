"""Splitting one multi-sample CosMx folder into per-FOV-sample datasets."""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest
import yaml
from fastapi.testclient import TestClient

import cosmx_platform.main as main_mod
from cosmx_platform.main import app
from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.services import fov_split
from cosmx_platform.services.catalog import list_datasets
from cosmx_platform.services.ingest_catalog import describe_folder

CODE = Path(__file__).resolve().parents[2] / "code"
if str(CODE) not in sys.path:
    sys.path.insert(0, str(CODE))
import cosmx_reader as cr  # noqa: E402


def _write_gz_csv(path: Path, df: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8", newline="") as fh:
        df.to_csv(fh, index=False)


def make_cosmx(root: Path, name: str = "mix") -> Path:
    """Two FOVs per sample, two samples, 5 cells per FOV (reader needs 5 for slope)."""
    d = root / name
    d.mkdir(parents=True, exist_ok=True)
    meta, expr, pos = [], [], []
    fov_xy = {1: 0.0, 2: 1000.0, 3: 2000.0, 4: 3000.0}
    for fov, fx in fov_xy.items():
        pos.append({"FOV": fov, "x_global_px": fx, "y_global_px": 0.0,
                    "x_global_mm": fx * 0.00012, "y_global_mm": 0.0})
        for j in range(5):
            cid = f"c{fov}_{j}"
            lx, ly = 10.0 + 10 * j, 10.0 + 10 * j
            meta.append({"fov": fov, "cell_ID": cid,
                         "CenterX_local_px": lx, "CenterY_local_px": ly,
                         "CenterX_global_px": fx + lx, "CenterY_global_px": -ly,
                         "nCount_RNA": 10 + j, "nFeature_RNA": 2,
                         "Area": 100, "Mean.DAPI": 50.0})
            row = {"fov": fov, "cell_ID": cid, "GeneA": 1 + j, "GeneB": 2,
                   "NegativeA": 0}
            # real RNA panels have >300 genes; keep the synthetic matrix above
            # the protein-vs-RNA heuristic threshold (n_genes <= 300 = protein)
            row.update({f"G{k}": 0 for k in range(320)})
            expr.append(row)
    _write_gz_csv(d / "s1_metadata_file.csv.gz", pd.DataFrame(meta))
    _write_gz_csv(d / "s1_exprMat_file.csv.gz", pd.DataFrame(expr))
    _write_gz_csv(d / "s1_fov_positions_file.csv.gz", pd.DataFrame(pos))
    pd.DataFrame([
        {"FOV": 1, "Sample position": 1, "FFPE ID": "P1", "Genotype": "HET"},
        {"FOV": 2, "Sample position": 1, "FFPE ID": "P1", "Genotype": "HET"},
        {"FOV": 3, "Sample position": 2, "FFPE ID": "P2", "Genotype": "KO"},
        {"FOV": 4, "Sample position": 2, "FFPE ID": "P2", "Genotype": "KO"},
    ]).to_csv(d / "FOVindexing.csv", index=False)
    return d


def _settings(tmp_path: Path, data_root: Path):
    cfg = tmp_path / "config"
    cfg.mkdir(exist_ok=True)
    (cfg / "base.yaml").write_text(yaml.safe_dump({
        "analysis": {"remote_mode": False, "local_data_root": str(data_root)},
    }), encoding="utf-8")
    return SimpleNamespace(home=tmp_path, config_dir=cfg, state_dir=None,
                           config_profile="", ssh_password="")


def test_split_creates_filtered_children_and_keeps_expr_pointer(tmp_path: Path):
    root = tmp_path / "data"
    parent_dir = make_cosmx(root)
    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    rec = describe_folder(parent_dir, str(root))
    rec.pop("_files", None)
    rec.pop("_n_genes", None)
    assert rec["n_fov_samples"] == 2 and rec["has_expr"] == 1
    repo.upsert_sample(rec)

    out = fov_split.split_dataset("mix", settings=s, repo=repo)
    assert out["n_samples"] == 2 and len(out["created"]) == 2
    kids = {x["sample_id"]: x for x in out["samples"]}
    assert set(kids) == {"mix__P1-1", "mix__P2-2"}
    assert kids["mix__P1-1"]["n_fov"] == 2 and kids["mix__P1-1"]["n_cells"] == 10
    # derived dirs have filtered metadata / positions / index but NOT the big matrix
    for sid, fovs, cond in [("mix__P1-1", {"1", "2"}, "HET"), ("mix__P2-2", {"3", "4"}, "KO")]:
        d = root / sid
        assert not (d / "s1_exprMat_file.csv.gz").exists()
        man = json.loads((d / "_fov_subset.json").read_text(encoding="utf-8"))
        assert man["parent_sample_id"] == "mix" and set(man["fovs"]) == fovs
        assert man["exprmat_file"] == "s1_exprMat_file.csv.gz"
        md = pd.read_csv(d / "s1_metadata_file.csv.gz")
        assert set(md["fov"].astype(str)) == fovs and len(md) == 10
        po = pd.read_csv(d / "s1_fov_positions_file.csv.gz")
        assert set(po["FOV"].astype(str)) == fovs
        idx = pd.read_csv(d / "FOVindexing.csv")
        assert set(idx["FOV"].astype(str)) == fovs
        row = next(r for r in repo.all_samples() if r["sample_id"] == sid)
        assert row["source"] == "split"
        assert row["parent_sample_id"] == "mix"
        assert row["condition"] == cond and row["genotype"] == cond
        assert row["has_expr"] == 1 and row["n_fov_samples"] == 1
        sub = json.loads(row["fov_subset"])
        assert sub["sample_id"] in ("P1:1", "P2:2") and sub["n_fov"] == 2

    # list_datasets exposes parent -> children and child -> parent
    listed = {d["id"]: d for d in list_datasets(s)}
    assert set(listed["mix"]["split_children"]) == {"mix__P1-1", "mix__P2-2"}
    assert listed["mix__P1-1"]["parent_sample_id"] == "mix"
    assert listed["mix__P1-1"]["available"] is True

    # re-running is idempotent (no duplicate children)
    again = fov_split.split_dataset("mix", settings=s, repo=repo)
    assert again["created"] == [] and len(again["skipped"]) == 2
    assert len([r for r in repo.all_samples() if r["parent_sample_id"] == "mix"]) == 2


def test_split_rejects_single_sample_and_child(tmp_path: Path):
    root = tmp_path / "data"
    parent_dir = make_cosmx(root)
    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    rec = describe_folder(parent_dir, str(root))
    rec.pop("_files", None); rec.pop("_n_genes", None)
    repo.upsert_sample(rec)
    fov_split.split_dataset("mix", settings=s, repo=repo)
    with pytest.raises(ValueError, match="已是拆分后"):
        fov_split.split_dataset("mix__P1-1", settings=s, repo=repo)

    # single-sample folder: no split needed
    d2 = make_cosmx(root, "single")
    idx = pd.read_csv(d2 / "FOVindexing.csv")
    idx["FFPE ID"] = "P1"; idx["Sample position"] = 1; idx["Genotype"] = "HET"
    idx.to_csv(d2 / "FOVindexing.csv", index=False)
    rec2 = describe_folder(d2, str(root))
    rec2.pop("_files", None); rec2.pop("_n_genes", None)
    repo.upsert_sample(rec2)
    with pytest.raises(ValueError, match="无需拆分"):
        fov_split.split_dataset("single", settings=s, repo=repo)


def test_reader_reads_only_child_sample_cells(tmp_path: Path):
    root = tmp_path / "data"
    parent_dir = make_cosmx(root)
    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    rec = describe_folder(parent_dir, str(root))
    rec.pop("_files", None); rec.pop("_n_genes", None)
    repo.upsert_sample(rec)
    fov_split.split_dataset("mix", settings=s, repo=repo)

    adata, rep = cr.build_anndata(root / "mix__P2-2")
    assert adata.n_obs == 10
    assert set(adata.obs["fov"].astype(str)) == {"3", "4"}
    assert set(adata.obs["fov_sample_id"].astype(str)) == {"P2:2"}
    assert list(adata.var_names[:2]) == ["GeneA", "GeneB"] and len(adata.var_names) == 322
    # expression values come from the parent matrix rows for fov 3/4
    assert float(adata.X.sum()) == float(sum(1 + j for fov in (3, 4) for j in range(5))
                                         + sum(2 for _ in range(10)))
    genes, ctrls, ids = cr.read_expression_header(root / "mix__P1-1")
    assert genes[:2] == ["GeneA", "GeneB"] and ctrls == ["NegativeA"]

    # the parent directory still yields all 20 cells
    adata_all, _ = cr.build_anndata(parent_dir)
    assert adata_all.n_obs == 20


def test_register_auto_split_and_submit_block(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "data"
    make_cosmx(root)
    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    monkeypatch.setattr(main_mod, "get_settings", lambda: s)
    monkeypatch.setattr(main_mod, "_repo", repo)
    monkeypatch.setattr(fov_split, "get_settings", lambda: s)
    monkeypatch.setattr(main_mod, "_require_entitlement", lambda: None)
    import cosmx_platform.services.catalog as catalog_mod
    monkeypatch.setattr(catalog_mod, "get_settings", lambda: s)
    # make sure the global settings factory used inside other modules points at tmp
    client = TestClient(app)
    r = client.post("/api/v1/datasets/register", json={"auto_split": True, "samples": [{
        "sample_id": "mix", "data_root": str(root), "has_expr": 1, "has_metadata": 1,
        "has_positions": 1, "panel": "1K", "organism": "human", "tissue": "colon",
    }]})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["split"] and len(body["split"][0]["created"]) == 2
    ds = {d["id"]: d for d in client.get("/api/v1/datasets").json()}
    assert ds["mix"]["split_children"] and ds["mix__P1-1"]["parent_sample_id"] == "mix"

    # parent cannot be submitted as one sample while children exist
    r = client.post("/api/v1/runs", json={"run_id": "r1", "dataset_ids": ["mix"], "config": {}})
    assert r.status_code == 400 and "拆分" in r.text


def test_remote_mode_split_runs_script_through_runner(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """remote_mode: true 时拆分走服务器脚本（此处用本机进程模拟 SSH 执行），DB 仍本地登记。"""
    import subprocess
    from cosmx_platform.services import runner as runner_mod

    root = tmp_path / "data"
    make_cosmx(root)
    cfg = tmp_path / "config"
    cfg.mkdir(exist_ok=True)
    (cfg / "base.yaml").write_text(yaml.safe_dump({
        "analysis": {"remote_mode": True, "remote_data_root": root.as_posix(),
                     "remote_runs_root": "", "code_root": "/remote/code",
                     "ssh_host": "example", "ssh_user": "u", "python": sys.executable},
    }), encoding="utf-8")
    s = SimpleNamespace(home=tmp_path, config_dir=cfg, state_dir=None,
                        config_profile="", ssh_password="x")
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    rec = describe_folder(root / "mix", str(root))
    rec.pop("_files", None); rec.pop("_n_genes", None)
    rec["data_root"] = root.as_posix()
    repo.upsert_sample(rec)

    script = Path(__file__).resolve().parents[1] / "remote_scripts" / "fov_split_remote.py"
    monkeypatch.setattr(fov_split, "_ensure_remote_script", lambda s, a: str(script))

    calls = []

    class FakeRemoteRunner:
        def __init__(self, settings=None):
            self.s = settings

        def execute(self, name, args, timeout=7200):
            calls.append((name, list(args)))
            r = subprocess.run([sys.executable, str(script), *args],
                               capture_output=True, text=True, encoding="utf-8")
            return runner_mod.RunResult(r.returncode == 0, r.stdout, r.stderr, r.returncode)

    monkeypatch.setattr(runner_mod, "AnalysisRunner", FakeRemoteRunner)
    pv = fov_split.split_preview("mix", settings=s)
    assert pv["n_samples"] == 2 and pv["coverage"] == 1.0
    out = fov_split.split_dataset("mix", settings=s, repo=repo)
    assert out["n_samples"] == 2 and len(out["created"]) == 2
    assert calls and calls[0][0] == "fov_split_remote.py"
    assert "--existing" in calls[0][1]
    for sid in out["created"]:
        assert (root / sid / "_fov_subset.json").is_file()
        row = next(r for r in repo.all_samples() if r["sample_id"] == sid)
        assert row["source"] == "split" and row["parent_sample_id"] == "mix"
        assert row["data_root"] == root.as_posix()
    # auto threshold is enforced by the same script on the remote side
    with pytest.raises(ValueError, match="已经是|已是拆分后"):
        fov_split.split_dataset("mix__P1-1", settings=s, repo=repo)


def test_two_column_sample_mapping_and_blank_index(tmp_path: Path):
    """手工映射表只需 FOV + sample_id；只有 FOV 列时不能误把每个 FOV 当样本。"""
    root = tmp_path / "data"
    d = make_cosmx(root, "simple")
    pd.DataFrame({"FOV": [1, 2, 3, 4], "sample_id": ["A", "A", "B", "B"]}).to_csv(
        d / "FOVindexing.csv", index=False)
    idx = cr.read_fov_sample_index(d)
    assert list(idx["fov_sample_id"]) == ["A", "A", "B", "B"]
    probe = fov_split._core().group_index(fov_split._core().read_index(d / "FOVindexing.csv"))
    assert set(probe) == {"A", "B"}

    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    rec = describe_folder(d, str(root))
    rec.pop("_files", None); rec.pop("_n_genes", None)
    assert rec["n_fov_samples"] == 2
    repo.upsert_sample(rec)
    out = fov_split.split_dataset("simple", settings=s, repo=repo)
    assert set(out["created"]) == {"A", "B"}

    # FOV-only index: no sample identity -> unavailable, no split, no fake FOV samples
    d2 = make_cosmx(root, "onlyfov")
    pd.DataFrame({"FOV": [1, 2, 3, 4]}).to_csv(d2 / "FOVindexing.csv", index=False)
    assert cr.read_fov_sample_index(d2).empty
    assert fov_split._core().group_index(fov_split._core().read_index(d2 / "FOVindexing.csv")) == {}
    rec2 = describe_folder(d2, str(root))
    rec2.pop("_files", None); rec2.pop("_n_genes", None)
    assert rec2["n_fov_samples"] == 0 and not rec2["fov_samples"]
    repo.upsert_sample(rec2)
    with pytest.raises(ValueError, match="无需拆分"):
        fov_split.split_dataset("onlyfov", settings=s, repo=repo)


def test_partial_index_splits_labeled_plus_unassigned_group(tmp_path: Path):
    """FOV 来源清楚的照常拆；未标注来源的 FOV 合成一个 unassigned 样本，不设覆盖率门槛。"""
    root = tmp_path / "data"
    d = make_cosmx(root, "partial")
    pd.DataFrame({"FOV": [1, 2], "sample_id": ["A", "A"]}).to_csv(
        d / "FOVindexing.csv", index=False)
    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    rec = describe_folder(d, str(root))
    rec.pop("_files", None); rec.pop("_n_genes", None)
    assert rec["n_fov_samples"] == 1
    repo.upsert_sample(rec)
    pv = fov_split.split_preview("partial", settings=s)
    assert pv["n_samples"] == 2 and pv["coverage"] == 0.5
    assert {x["sample_id"] for x in pv["samples"]} == {"A", "unassigned"}

    out = fov_split.split_dataset("partial", settings=s, repo=repo)
    assert set(out["created"]) == {"A", "partial__unassigned"}
    assert out["n_cells_unassigned"] == 10 and out["n_fov_unassigned"] == 2

    ua = root / "partial__unassigned"
    md = pd.read_csv(ua / "s1_metadata_file.csv.gz")
    assert set(md["fov"].astype(str)) == {"3", "4"}
    idx = pd.read_csv(ua / "FOVindexing.csv")
    assert set(idx["sample_id"].astype(str)) == {"unassigned"}
    adata, rep = cr.build_anndata(ua)
    assert adata.n_obs == 10
    assert set(adata.obs["fov_sample_id"].astype(str)) == {"unassigned"}
    row = next(r for r in repo.all_samples() if r["sample_id"] == "partial__unassigned")
    assert row["condition"] == "" and row["genotype"] == ""
    assert json.loads(row["fov_subset"])["unassigned"] is True


def test_import_sheet_detects_fov_mapping_and_metadata(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "data"
    d = make_cosmx(root, "mapme")
    pd.DataFrame({"FOV": [1, 2, 3, 4]}).to_csv(d / "FOVindexing.csv", index=False)
    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    monkeypatch.setattr(main_mod, "get_settings", lambda: s)
    monkeypatch.setattr(main_mod, "_repo", repo)
    monkeypatch.setattr(fov_split, "get_settings", lambda: s)
    import cosmx_platform.services.catalog as catalog_mod
    monkeypatch.setattr(catalog_mod, "get_settings", lambda: s)
    rec = describe_folder(d, str(root))
    rec.pop("_files", None); rec.pop("_n_genes", None)
    repo.upsert_sample(rec)
    client = TestClient(app)

    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n4,B\n"
    assert fov_split.sheet_kind(mapping) == "fov_map"
    assert fov_split.sheet_kind("sample_id,tissue,condition\ns1,colon,ctrl\n") == "sample_sheet"
    r = client.post("/api/v1/datasets/register", json={"sheet": mapping})
    assert r.status_code == 400 and "dataset_id" in r.text
    r = client.post("/api/v1/datasets/register", json={"sheet": mapping, "dataset_id": "mapme"})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["mapping"] is True and set(body["created"]) == {"A", "B"}
    assert (d / fov_split.MAPPING_FILE).is_file()
    idx = cr.read_fov_sample_index(d)
    assert list(idx["fov_sample_id"]) == ["A", "A", "B", "B"]
    assert fov_split.sheet_dataset_id("dataset_id,FOV,sample_id\nmapme2,1,A\n") == "mapme2"


def test_partial_index_splits_labeled_plus_unassigned_group(tmp_path: Path):
    """FOV 来源清楚的照常拆；未标注来源的 FOV 合成一个 unassigned 样本，不设覆盖率门槛。"""
    root = tmp_path / "data"
    d = make_cosmx(root, "partial")
    pd.DataFrame({"FOV": [1, 2], "sample_id": ["A", "A"]}).to_csv(
        d / "FOVindexing.csv", index=False)
    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    rec = describe_folder(d, str(root))
    rec.pop("_files", None); rec.pop("_n_genes", None)
    assert rec["n_fov_samples"] == 1
    repo.upsert_sample(rec)
    pv = fov_split.split_preview("partial", settings=s)
    assert pv["n_samples"] == 2 and pv["coverage"] == 0.5
    assert {x["sample_id"] for x in pv["samples"]} == {"A", "unassigned"}

    out = fov_split.split_dataset("partial", settings=s, repo=repo)
    assert set(out["created"]) == {"A", "partial__unassigned"}
    assert out["n_cells_unassigned"] == 10 and out["n_fov_unassigned"] == 2

    ua = root / "partial__unassigned"
    md = pd.read_csv(ua / "s1_metadata_file.csv.gz")
    assert set(md["fov"].astype(str)) == {"3", "4"}
    idx = pd.read_csv(ua / "FOVindexing.csv")
    assert set(idx["sample_id"].astype(str)) == {"unassigned"}
    adata, rep = cr.build_anndata(ua)
    assert adata.n_obs == 10
    assert set(adata.obs["fov_sample_id"].astype(str)) == {"unassigned"}
    row = next(r for r in repo.all_samples() if r["sample_id"] == "partial__unassigned")
    assert row["condition"] == "" and row["genotype"] == ""
    assert json.loads(row["fov_subset"])["unassigned"] is True


def test_import_sheet_detects_fov_mapping_and_metadata(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "data"
    d = make_cosmx(root, "mapme")
    pd.DataFrame({"FOV": [1, 2, 3, 4]}).to_csv(d / "FOVindexing.csv", index=False)
    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    monkeypatch.setattr(main_mod, "get_settings", lambda: s)
    monkeypatch.setattr(main_mod, "_repo", repo)
    monkeypatch.setattr(fov_split, "get_settings", lambda: s)
    import cosmx_platform.services.catalog as catalog_mod
    monkeypatch.setattr(catalog_mod, "get_settings", lambda: s)
    rec = describe_folder(d, str(root))
    rec.pop("_files", None); rec.pop("_n_genes", None)
    repo.upsert_sample(rec)
    client = TestClient(app)

    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n4,B\n"
    assert fov_split.sheet_kind(mapping) == "fov_map"
    assert fov_split.sheet_kind("sample_id,tissue,condition\ns1,colon,ctrl\n") == "sample_sheet"
    r = client.post("/api/v1/datasets/register", json={"sheet": mapping})
    assert r.status_code == 400 and "dataset_id" in r.text
    r = client.post("/api/v1/datasets/register", json={"sheet": mapping, "dataset_id": "mapme"})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["mapping"] is True and set(body["created"]) == {"A", "B"}
    assert (d / fov_split.MAPPING_FILE).is_file()
    idx = cr.read_fov_sample_index(d)
    assert list(idx["fov_sample_id"]) == ["A", "A", "B", "B"]
    assert fov_split.sheet_dataset_id("dataset_id,FOV,sample_id\nmapme2,1,A\n") == "mapme2"


def _setup_registry_for_mapping(root: Path, name: str, tmp_path: Path,
                                monkeypatch: pytest.MonkeyPatch):
    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    monkeypatch.setattr(main_mod, "get_settings", lambda: s)
    monkeypatch.setattr(main_mod, "_repo", repo)
    monkeypatch.setattr(fov_split, "get_settings", lambda: s)
    import cosmx_platform.services.catalog as catalog_mod
    monkeypatch.setattr(catalog_mod, "get_settings", lambda: s)
    d = root / name
    # 数据里没有可用的 FOVindexing.csv（只有 FOV 列）→ 不能自动识别/拆分；
    # 用户随后上传自己的 FOV 样本信息表
    pd.DataFrame({"FOV": [1, 2, 3, 4]}).to_csv(d / "FOVindexing.csv", index=False)
    rec = describe_folder(d, str(root))
    rec.pop("_files", None); rec.pop("_n_genes", None)
    repo.upsert_sample(rec)
    return s, repo, d, TestClient(app)


def test_manual_fov_sheet_only_analyzes_uploaded_samples_and_overlap(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """上传 FOV 样本表后：只保留表中样本 ∩ 数据 FOV；数据里多出来的 FOV 不做 unassigned。"""
    root = tmp_path / "data"
    make_cosmx(root, "manual_partial")
    s, repo, d, client = _setup_registry_for_mapping(root, "manual_partial", tmp_path, monkeypatch)

    # 上传表：A=1,2；B=3；C=99（数据里没有）；数据里的 FOV 4 不在上传表里
    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n99,C\n"
    r = client.post("/api/v1/datasets/register",
                    json={"sheet": mapping, "dataset_id": "manual_partial"})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["mapping"] is True
    assert set(body["created"]) == {"A", "B"}          # C 没有交集被丢弃
    assert body["n_fov_analyzed"] == 3                  # 1,2,3
    assert "unassigned" not in [x["sample_id"] for x in body["samples"]]
    assert body["note"] and "仅分析" in body["note"]

    rows = {r["sample_id"]: r for r in repo.all_samples()}
    assert "manual_partial__unassigned" not in rows
    assert "C" not in rows
    # 子样本只含 overlap FOV，数据里其余 FOV 4 不进入任何子样本
    for sid, fovs, n_cells in [("A", {"1", "2"}, 10), ("B", {"3"}, 5)]:
        man = json.loads((root / sid / "_fov_subset.json").read_text(encoding="utf-8"))
        assert set(man["fovs"]) == fovs
        md = pd.read_csv(root / sid / "s1_metadata_file.csv.gz")
        assert set(md["fov"].astype(str)) == fovs and len(md) == n_cells
        idx_file = next((root / sid).glob("FOVindexing*.csv"))
        idx = pd.read_csv(idx_file)
        assert set(idx["FOV"].astype(str)) == fovs
        pos = pd.read_csv(root / sid / "s1_fov_positions_file.csv.gz")
        assert set(pos["FOV"].astype(str)) == fovs
    # 分析子样本 A 时只读到它自己的细胞（不含 FOV 3/4）
    adata, _ = cr.build_anndata(root / "A")
    assert adata.n_obs == 10 and set(adata.obs["fov"].astype(str)) == {"1", "2"}
    assert set(adata.obs["fov_sample_id"].astype(str)) == {"A"}

    # 预览同样反映 overlap 结果
    pv2 = fov_split.split_preview("manual_partial", settings=s)
    assert pv2["already_split"] is True
    assert set(pv2["children"]) == {"A", "B"}


def test_manual_fov_sheet_single_sample_subset_still_creates_subset(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """上传表只含 1 个样本但只覆盖数据的一部分 FOV：必须建子样本，不能退回分析整个父目录。"""
    root = tmp_path / "data"
    make_cosmx(root, "manual_one")
    s, repo, d, client = _setup_registry_for_mapping(root, "manual_one", tmp_path, monkeypatch)
    r = client.post("/api/v1/datasets/register",
                    json={"sheet": "FOV,sample_id\n1,A\n2,A\n", "dataset_id": "manual_one"})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["created"] == ["A"]
    assert body["n_fov_analyzed"] == 2 and body["n_samples"] == 1
    man = json.loads((root / "A" / "_fov_subset.json").read_text(encoding="utf-8"))
    assert set(man["fovs"]) == {"1", "2"}
    # 父目录已拆分后不能被直接提交；只能选子样本
    ds = {x["id"]: x for x in client.get("/api/v1/datasets").json()}
    assert ds["manual_one"]["split_children"] == ["A"]
    r = client.post("/api/v1/runs", json={"run_id": "should_block",
                                          "dataset_ids": ["manual_one"], "config": {}})
    assert r.status_code == 400 and "拆分" in r.text
    adata, _ = cr.build_anndata(root / "A")
    assert adata.n_obs == 10 and set(adata.obs["fov"].astype(str)) == {"1", "2"}


def test_manual_fov_sheet_no_overlap_rejected(tmp_path: Path,
                                             monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "data"
    make_cosmx(root, "manual_none")
    s, repo, d, client = _setup_registry_for_mapping(root, "manual_none", tmp_path, monkeypatch)
    r = client.post("/api/v1/datasets/register",
                    json={"sheet": "FOV,sample_id\n98,A\n99,B\n", "dataset_id": "manual_none"})
    assert r.status_code == 400 and "没有交集" in r.text
    detail = r.json()["detail"]
    assert detail["code"] == "no_fov_overlap"
    assert detail["uploaded_fovs"] == ["98", "99"]
    assert set(detail["data_fovs"]) == {"1", "2", "3", "4"}
    assert not (root / "A").exists() and not (root / "B").exists()
    # 映射文件不会留在数据目录里（否则下次扫描会误用这份无效映射）
    assert not (d / fov_split.MAPPING_FILE).exists()


def _setup_registry_for_mapping(root: Path, name: str, tmp_path: Path,
                                monkeypatch: pytest.MonkeyPatch):
    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    monkeypatch.setattr(main_mod, "get_settings", lambda: s)
    monkeypatch.setattr(main_mod, "_repo", repo)
    monkeypatch.setattr(fov_split, "get_settings", lambda: s)
    import cosmx_platform.services.catalog as catalog_mod
    monkeypatch.setattr(catalog_mod, "get_settings", lambda: s)
    d = root / name
    # 数据里没有可用的 FOVindexing.csv（只有 FOV 列）→ 不能自动识别/拆分；
    # 用户随后上传自己的 FOV 样本信息表
    pd.DataFrame({"FOV": [1, 2, 3, 4]}).to_csv(d / "FOVindexing.csv", index=False)
    rec = describe_folder(d, str(root))
    rec.pop("_files", None); rec.pop("_n_genes", None)
    repo.upsert_sample(rec)
    return s, repo, d, TestClient(app)


def test_manual_fov_sheet_only_analyzes_uploaded_samples_and_overlap(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """上传 FOV 样本表后：只保留表中样本 ∩ 数据 FOV；数据里多出来的 FOV 不做 unassigned。"""
    root = tmp_path / "data"
    make_cosmx(root, "manual_partial")
    s, repo, d, client = _setup_registry_for_mapping(root, "manual_partial", tmp_path, monkeypatch)

    # 上传表：A=1,2；B=3；C=99（数据里没有）；数据里的 FOV 4 不在上传表里
    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n99,C\n"
    r = client.post("/api/v1/datasets/register",
                    json={"sheet": mapping, "dataset_id": "manual_partial"})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["mapping"] is True
    assert set(body["created"]) == {"A", "B"}          # C 没有交集被丢弃
    assert body["n_fov_analyzed"] == 3                  # 1,2,3
    assert "unassigned" not in [x["sample_id"] for x in body["samples"]]
    assert body["note"] and "仅分析" in body["note"]

    rows = {r["sample_id"]: r for r in repo.all_samples()}
    assert "manual_partial__unassigned" not in rows
    assert "C" not in rows
    # 子样本只含 overlap FOV，数据里其余 FOV 4 不进入任何子样本
    for sid, fovs, n_cells in [("A", {"1", "2"}, 10), ("B", {"3"}, 5)]:
        man = json.loads((root / sid / "_fov_subset.json").read_text(encoding="utf-8"))
        assert set(man["fovs"]) == fovs
        md = pd.read_csv(root / sid / "s1_metadata_file.csv.gz")
        assert set(md["fov"].astype(str)) == fovs and len(md) == n_cells
        idx_file = next((root / sid).glob("FOVindexing*.csv"))
        idx = pd.read_csv(idx_file)
        assert set(idx["FOV"].astype(str)) == fovs
        pos = pd.read_csv(root / sid / "s1_fov_positions_file.csv.gz")
        assert set(pos["FOV"].astype(str)) == fovs
    # 分析子样本 A 时只读到它自己的细胞（不含 FOV 3/4）
    adata, _ = cr.build_anndata(root / "A")
    assert adata.n_obs == 10 and set(adata.obs["fov"].astype(str)) == {"1", "2"}
    assert set(adata.obs["fov_sample_id"].astype(str)) == {"A"}

    # 预览同样反映 overlap 结果
    pv2 = fov_split.split_preview("manual_partial", settings=s)
    assert pv2["already_split"] is True
    assert set(pv2["children"]) == {"A", "B"}


def test_manual_fov_sheet_single_sample_subset_still_creates_subset(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """上传表只含 1 个样本但只覆盖数据的一部分 FOV：必须建子样本，不能退回分析整个父目录。"""
    root = tmp_path / "data"
    make_cosmx(root, "manual_one")
    s, repo, d, client = _setup_registry_for_mapping(root, "manual_one", tmp_path, monkeypatch)
    r = client.post("/api/v1/datasets/register",
                    json={"sheet": "FOV,sample_id\n1,A\n2,A\n", "dataset_id": "manual_one"})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["created"] == ["A"]
    assert body["n_fov_analyzed"] == 2 and body["n_samples"] == 1
    man = json.loads((root / "A" / "_fov_subset.json").read_text(encoding="utf-8"))
    assert set(man["fovs"]) == {"1", "2"}
    # 父目录已拆分后不能被直接提交；只能选子样本
    ds = {x["id"]: x for x in client.get("/api/v1/datasets").json()}
    assert ds["manual_one"]["split_children"] == ["A"]
    r = client.post("/api/v1/runs", json={"run_id": "should_block",
                                          "dataset_ids": ["manual_one"], "config": {}})
    assert r.status_code == 400 and "拆分" in r.text
    adata, _ = cr.build_anndata(root / "A")
    assert adata.n_obs == 10 and set(adata.obs["fov"].astype(str)) == {"1", "2"}


def test_manual_fov_sheet_no_overlap_rejected(tmp_path: Path,
                                             monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "data"
    make_cosmx(root, "manual_none")
    s, repo, d, client = _setup_registry_for_mapping(root, "manual_none", tmp_path, monkeypatch)
    r = client.post("/api/v1/datasets/register",
                    json={"sheet": "FOV,sample_id\n98,A\n99,B\n", "dataset_id": "manual_none"})
    assert r.status_code == 400 and "没有交集" in r.text
    detail = r.json()["detail"]
    assert detail["code"] == "no_fov_overlap"
    assert detail["uploaded_fovs"] == ["98", "99"]
    assert set(detail["data_fovs"]) == {"1", "2", "3", "4"}
    assert not (root / "A").exists() and not (root / "B").exists()
    # 映射文件不会留在数据目录里（否则下次扫描会误用这份无效映射）
    assert not (d / fov_split.MAPPING_FILE).exists()


def test_fov_map_preview_counts_before_registration(tmp_path: Path,
                                                    monkeypatch: pytest.MonkeyPatch):
    """上传 FOV 表先预览样本数/交集 FOV 数，预览阶段不写文件、不注册样本。"""
    root = tmp_path / "data"
    make_cosmx(root, "prev_map")
    s, repo, d, client = _setup_registry_for_mapping(root, "prev_map", tmp_path, monkeypatch)
    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n99,C\n"
    r = client.post("/api/v1/datasets/fov-map/preview",
                    json={"sheet": mapping, "dataset_id": "prev_map"})
    assert r.status_code == 200, r.text
    pv = r.json()
    assert pv["is_fov_map"] is True and pv["ok"] is True
    assert pv["dataset_id"] == "prev_map"
    assert pv["n_samples"] == 2 and pv["n_fov_analyzed"] == 3
    assert {x["sample_id"]: x["n_fov"] for x in pv["samples"]} == {"A": 2, "B": 1}
    assert pv["n_fov_uploaded"] == 4 and pv["n_fov_data"] == 4
    assert pv["n_fov_uploaded_not_in_data"] == 1
    assert pv["n_fov_data_not_in_sheet"] == 1
    assert pv["n_cells_data_not_in_sheet"] == 5
    assert pv["will_split"] is True
    # 预览无副作用
    assert not (d / fov_split.MAPPING_FILE).exists()
    assert not (root / "A").exists() and not (root / "B").exists()
    assert not hasattr(fov_split, "_preview_should_not_exist")
    assert all(r0["sample_id"] != "A" and r0["sample_id"] != "B"
               for r0 in repo.all_samples())


def test_fov_map_preview_no_overlap_returns_details_without_writing(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "data"
    make_cosmx(root, "prev_none")
    s, repo, d, client = _setup_registry_for_mapping(root, "prev_none", tmp_path, monkeypatch)
    r = client.post("/api/v1/datasets/fov-map/preview",
                    json={"sheet": "FOV,sample_id\n98,A\n99,B\n", "dataset_id": "prev_none"})
    assert r.status_code == 200, r.text
    pv = r.json()
    assert pv["is_fov_map"] is True and pv["ok"] is False
    assert pv["code"] == "no_fov_overlap"
    assert pv["uploaded_fovs"] == ["98", "99"]
    assert set(pv["data_fovs"]) == {"1", "2", "3", "4"}
    assert "没有交集" in pv["message"]
    assert not (d / fov_split.MAPPING_FILE).exists()
    assert not (root / "A").exists() and not (root / "B").exists()


def test_fov_map_preview_ignores_normal_sample_sheet(tmp_path: Path,
                                                      monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "data"
    make_cosmx(root, "prev_sheet")
    s, repo, d, client = _setup_registry_for_mapping(root, "prev_sheet", tmp_path, monkeypatch)
    r = client.post("/api/v1/datasets/fov-map/preview",
                    json={"sheet": "sample_id,tissue,condition\ns1,colon,ctrl\n",
                          "dataset_id": "prev_sheet"})
    assert r.status_code == 200 and r.json() == {"is_fov_map": False}


def test_fov_map_preview_counts_before_registration(tmp_path: Path,
                                                    monkeypatch: pytest.MonkeyPatch):
    """上传 FOV 表先预览样本数/交集 FOV 数，预览阶段不写文件、不注册样本。"""
    root = tmp_path / "data"
    make_cosmx(root, "prev_map")
    s, repo, d, client = _setup_registry_for_mapping(root, "prev_map", tmp_path, monkeypatch)
    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n99,C\n"
    r = client.post("/api/v1/datasets/fov-map/preview",
                    json={"sheet": mapping, "dataset_id": "prev_map"})
    assert r.status_code == 200, r.text
    pv = r.json()
    assert pv["is_fov_map"] is True and pv["ok"] is True
    assert pv["dataset_id"] == "prev_map"
    assert pv["n_samples"] == 2 and pv["n_fov_analyzed"] == 3
    assert {x["sample_id"]: x["n_fov"] for x in pv["samples"]} == {"A": 2, "B": 1}
    assert pv["n_fov_uploaded"] == 4 and pv["n_fov_data"] == 4
    assert pv["n_fov_uploaded_not_in_data"] == 1
    assert pv["n_fov_data_not_in_sheet"] == 1
    assert pv["n_cells_data_not_in_sheet"] == 5
    assert pv["will_split"] is True
    # 预览无副作用
    assert not (d / fov_split.MAPPING_FILE).exists()
    assert not (root / "A").exists() and not (root / "B").exists()
    assert not hasattr(fov_split, "_preview_should_not_exist")
    assert all(r0["sample_id"] != "A" and r0["sample_id"] != "B"
               for r0 in repo.all_samples())


def test_fov_map_preview_no_overlap_returns_details_without_writing(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "data"
    make_cosmx(root, "prev_none")
    s, repo, d, client = _setup_registry_for_mapping(root, "prev_none", tmp_path, monkeypatch)
    r = client.post("/api/v1/datasets/fov-map/preview",
                    json={"sheet": "FOV,sample_id\n98,A\n99,B\n", "dataset_id": "prev_none"})
    assert r.status_code == 200, r.text
    pv = r.json()
    assert pv["is_fov_map"] is True and pv["ok"] is False
    assert pv["code"] == "no_fov_overlap"
    assert pv["uploaded_fovs"] == ["98", "99"]
    assert set(pv["data_fovs"]) == {"1", "2", "3", "4"}
    assert "没有交集" in pv["message"]
    assert not (d / fov_split.MAPPING_FILE).exists()
    assert not (root / "A").exists() and not (root / "B").exists()


def test_fov_map_preview_ignores_normal_sample_sheet(tmp_path: Path,
                                                      monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "data"
    make_cosmx(root, "prev_sheet")
    s, repo, d, client = _setup_registry_for_mapping(root, "prev_sheet", tmp_path, monkeypatch)
    r = client.post("/api/v1/datasets/fov-map/preview",
                    json={"sheet": "sample_id,tissue,condition\ns1,colon,ctrl\n",
                          "dataset_id": "prev_sheet"})
    assert r.status_code == 200 and r.json() == {"is_fov_map": False}


def test_reordered_headers_alias_detection_and_sanitized_sample_names(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """列顺序任意：按表头别名识别 FOV/样本列；样本名特殊字符自动清理且预览与实际注册一致。"""
    root = tmp_path / "data"
    make_cosmx(root, "alias_san")
    s, repo, d, client = _setup_registry_for_mapping(root, "alias_san", tmp_path, monkeypatch)
    mapping = ("tissue,Sample Name,视野编号\n"
               "colon,A+B (1),1\n"
               "colon,A+B (1),2\n"
               "colon,C/2,3\n")
    assert fov_split.sheet_kind(mapping) == "fov_map"
    r = client.post("/api/v1/datasets/fov-map/preview",
                    json={"sheet": mapping, "dataset_id": "alias_san"})
    assert r.status_code == 200, r.text
    pv = r.json()
    assert pv["ok"] is True and pv["will_split"] is True
    assert pv["fov_column"] == "视野编号"
    assert pv["sample_column"] == "Sample Name"
    # 自动清理：'+'、空格、括号、'/' 等 → '-'，并预测实际会注册的名称
    assert [(x["source_name"], x["sample_id"], x["n_fov"], x["sanitized"])
            for x in pv["samples"]] == [
        ("A+B (1)", "A-B-1", 2, True),
        ("C/2", "C-2", 1, True),
    ]
    assert pv["name_changes"] == [
        {"original": "A+B (1)", "registered": "A-B-1", "sanitized": True},
        {"original": "C/2", "registered": "C-2", "sanitized": True},
    ]
    assert pv["n_fov_analyzed"] == 3 and pv["n_fov_data_not_in_sheet"] == 1
    # 预览阶段不创建目录/样本
    assert not (root / "A-B-1").exists()

    r2 = client.post("/api/v1/datasets/register",
                     json={"sheet": mapping, "dataset_id": "alias_san"})
    assert r2.status_code == 200, r2.text
    body = r2.json()
    assert body["created"] == ["A-B-1", "C-2"]
    assert (root / "A-B-1" / "_fov_subset.json").is_file()
    assert (root / "C-2" / "_fov_subset.json").is_file()
    rows = {r0["sample_id"]: r0 for r0 in repo.all_samples()}
    assert "A-B-1" in rows and "C-2" in rows


def test_colliding_sanitized_names_get_unique_registered_ids(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """两个不同原名清理后重名：预览与实际注册都给出唯一名（父目录前缀/后缀）。"""
    root = tmp_path / "data"
    make_cosmx(root, "alias_dup")
    s, repo, d, client = _setup_registry_for_mapping(root, "alias_dup", tmp_path, monkeypatch)
    mapping = "FOV,sample_id\n1,A+B\n2,A+B\n3,A(B)\n4,A(B)\n"
    pv = client.post("/api/v1/datasets/fov-map/preview",
                     json={"sheet": mapping, "dataset_id": "alias_dup"}).json()
    predicted = [x["sample_id"] for x in pv["samples"]]
    assert len(set(predicted)) == 2 and predicted[0] == "A-B"
    r = client.post("/api/v1/datasets/register",
                    json={"sheet": mapping, "dataset_id": "alias_dup"})
    assert r.status_code == 200, r.text
    assert r.json()["created"] == predicted


def test_reordered_headers_alias_detection_and_sanitized_sample_names(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """列顺序任意：按表头别名识别 FOV/样本列；样本名特殊字符自动清理且预览与实际注册一致。"""
    root = tmp_path / "data"
    make_cosmx(root, "alias_san")
    s, repo, d, client = _setup_registry_for_mapping(root, "alias_san", tmp_path, monkeypatch)
    mapping = ("tissue,Sample Name,视野编号\n"
               "colon,A+B (1),1\n"
               "colon,A+B (1),2\n"
               "colon,C/2,3\n")
    assert fov_split.sheet_kind(mapping) == "fov_map"
    r = client.post("/api/v1/datasets/fov-map/preview",
                    json={"sheet": mapping, "dataset_id": "alias_san"})
    assert r.status_code == 200, r.text
    pv = r.json()
    assert pv["ok"] is True and pv["will_split"] is True
    assert pv["fov_column"] == "视野编号"
    assert pv["sample_column"] == "Sample Name"
    # 自动清理：'+'、空格、括号、'/' 等 → '-'，并预测实际会注册的名称
    assert [(x["source_name"], x["sample_id"], x["n_fov"], x["sanitized"])
            for x in pv["samples"]] == [
        ("A+B (1)", "A-B-1", 2, True),
        ("C/2", "C-2", 1, True),
    ]
    assert pv["name_changes"] == [
        {"original": "A+B (1)", "registered": "A-B-1", "sanitized": True},
        {"original": "C/2", "registered": "C-2", "sanitized": True},
    ]
    assert pv["n_fov_analyzed"] == 3 and pv["n_fov_data_not_in_sheet"] == 1
    # 预览阶段不创建目录/样本
    assert not (root / "A-B-1").exists()

    r2 = client.post("/api/v1/datasets/register",
                     json={"sheet": mapping, "dataset_id": "alias_san"})
    assert r2.status_code == 200, r2.text
    body = r2.json()
    assert body["created"] == ["A-B-1", "C-2"]
    assert (root / "A-B-1" / "_fov_subset.json").is_file()
    assert (root / "C-2" / "_fov_subset.json").is_file()
    rows = {r0["sample_id"]: r0 for r0 in repo.all_samples()}
    assert "A-B-1" in rows and "C-2" in rows


def test_colliding_sanitized_names_get_unique_registered_ids(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """两个不同原名清理后重名：预览与实际注册都给出唯一名（父目录前缀/后缀）。"""
    root = tmp_path / "data"
    make_cosmx(root, "alias_dup")
    s, repo, d, client = _setup_registry_for_mapping(root, "alias_dup", tmp_path, monkeypatch)
    mapping = "FOV,sample_id\n1,A+B\n2,A+B\n3,A(B)\n4,A(B)\n"
    pv = client.post("/api/v1/datasets/fov-map/preview",
                     json={"sheet": mapping, "dataset_id": "alias_dup"}).json()
    predicted = [x["sample_id"] for x in pv["samples"]]
    assert len(set(predicted)) == 2 and predicted[0] == "A-B"
    r = client.post("/api/v1/datasets/register",
                    json={"sheet": mapping, "dataset_id": "alias_dup"})
    assert r.status_code == 200, r.text
    assert r.json()["created"] == predicted


def test_fov_map_two_phase_split_then_confirm_registration(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """界面两段式：确认拆分（只建目录、不注册）→ 结果确认 → 确认样本注册。"""
    root = tmp_path / "data"
    make_cosmx(root, "two_phase")
    s, repo, d, client = _setup_registry_for_mapping(root, "two_phase", tmp_path, monkeypatch)
    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n99,C\n"

    r = client.post("/api/v1/datasets/fov-map/split",
                    json={"sheet": mapping, "dataset_id": "two_phase"})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["pending"] is True and body["mapping"] is True
    assert body["dataset_id"] == "two_phase" and body["parent"] == "two_phase"
    assert {x["sample_id"] for x in body["samples"]} == {"A", "B"}
    assert set(body["created"]) == {"A", "B"} and body["n_fov_analyzed"] == 3
    assert (root / "A" / "_fov_subset.json").is_file()
    assert (root / "B" / "_fov_subset.json").is_file()
    # 拆分后、确认注册前：子样本不在样本库，父样本标记待确认且不可提交
    assert not {"A", "B"} & {x["sample_id"] for x in repo.all_samples()}
    ds = {x["id"]: x for x in client.get("/api/v1/datasets").json()}
    assert ds["two_phase"]["pending_split"] is True
    assert ds["two_phase"]["split_children"] == []
    rr = client.post("/api/v1/runs", json={
        "run_id": "blocked_pending", "dataset_ids": ["two_phase"], "config": {}})
    assert rr.status_code == 400 and "尚未确认注册" in rr.text
    assert fov_split.has_pending_split("two_phase", s) is True
    # 待确认结果可只读查看（界面「继续注册」入口）；不改变任何文件或记录
    pend = client.get("/api/v1/datasets/fov-map/pending",
                      params={"dataset_id": "two_phase"})
    assert pend.status_code == 200, pend.text
    pj = pend.json()
    assert pj["pending"] is True and pj["dataset_id"] == "two_phase"
    assert [(x["sample_id"], x["display_name"]) for x in pj["samples"]] == [
        ("A", "A"), ("B", "B")]
    assert not {"A", "B"} & {x["sample_id"] for x in repo.all_samples()}
    assert client.get("/api/v1/datasets/fov-map/pending").status_code == 400
    assert client.get("/api/v1/datasets/fov-map/pending",
                      params={"dataset_id": "nope"}).status_code == 400

    # 同一张表重复确认拆分：返回同一份待注册结果，不重复建目录
    r2 = client.post("/api/v1/datasets/fov-map/split",
                     json={"sheet": mapping, "dataset_id": "two_phase"})
    assert r2.status_code == 200, r2.text
    b2 = r2.json()
    assert b2.get("already_split") is True and b2["pending"] is True
    assert {x["sample_id"] for x in b2["samples"]} == {"A", "B"}
    assert sorted(p.name for p in root.iterdir() if p.name.startswith(("A", "B"))) == ["A", "B"]
    # 待确认期间换一张表 / 走旧的 /register 都会被拒绝
    r_other = client.post("/api/v1/datasets/fov-map/split", json={
        "sheet": "FOV,sample_id\n1,Z\n2,Z\n3,Z\n4,Z\n", "dataset_id": "two_phase"})
    assert r_other.status_code == 400 and "待确认注册" in r_other.text
    r_legacy = client.post("/api/v1/datasets/register",
                           json={"sheet": mapping, "dataset_id": "two_phase"})
    assert r_legacy.status_code == 400 and "待确认注册" in r_legacy.text
    assert client.post("/api/v1/datasets/fov-map/register", json={}).status_code == 400

    # 确认样本注册：子样本入库并挂在父样本下
    reg = client.post("/api/v1/datasets/fov-map/register", json={"dataset_id": "two_phase"})
    assert reg.status_code == 200, reg.text
    rb = reg.json()
    assert rb["registered"] == 2 and set(rb["children"]) == {"A", "B"}
    rows = {x["sample_id"]: x for x in repo.all_samples()}
    for k in ("A", "B"):
        assert rows[k]["parent_sample_id"] == "two_phase" and rows[k]["source"] == "split"
    ds = {x["id"]: x for x in client.get("/api/v1/datasets").json()}
    assert ds["two_phase"]["pending_split"] is False
    assert ds["two_phase"]["split_children"] == ["A", "B"]
    assert ds["A"]["parent_sample_id"] == "two_phase" and ds["A"]["is_split_child"] is True
    assert ds["A"]["split_children"] == []
    assert fov_split.has_pending_split("two_phase", s) is False
    # 再次确认注册 / 已注册后再拆分：均拒绝
    assert client.post("/api/v1/datasets/fov-map/register",
                       json={"dataset_id": "two_phase"}).status_code == 400
    assert client.get("/api/v1/datasets/fov-map/pending",
                      params={"dataset_id": "two_phase"}).status_code == 400
    r3 = client.post("/api/v1/datasets/fov-map/split",
                     json={"sheet": mapping, "dataset_id": "two_phase"})
    assert r3.status_code == 400 and "已拆分" in r3.text


def test_fov_map_split_single_full_coverage_and_no_overlap(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "data"
    make_cosmx(root, "phase_edge")
    s, repo, d, client = _setup_registry_for_mapping(root, "phase_edge", tmp_path, monkeypatch)

    # 单样本覆盖全部 FOV：无需拆分，不产生待注册结果
    full = "FOV,sample_id\n1,A\n2,A\n3,A\n4,A\n"
    r = client.post("/api/v1/datasets/fov-map/split",
                    json={"sheet": full, "dataset_id": "phase_edge"})
    assert r.status_code == 200, r.text
    b = r.json()
    assert b["mapping"] is True and b.get("samples") == [] and not b.get("pending")
    assert fov_split.has_pending_split("phase_edge", s) is False
    assert client.post("/api/v1/datasets/fov-map/register",
                       json={"dataset_id": "phase_edge"}).status_code == 400

    # 无交集：400 结构化详情，不产生待注册结果
    r2 = client.post("/api/v1/datasets/fov-map/split",
                     json={"sheet": "FOV,sample_id\n98,X\n99,Y\n", "dataset_id": "phase_edge"})
    assert r2.status_code == 400
    detail = r2.json()["detail"]
    assert detail["code"] == "no_fov_overlap"
    assert detail["uploaded_fovs"] == ["98", "99"]
    assert set(detail["data_fovs"]) == {"1", "2", "3", "4"}
    assert fov_split.has_pending_split("phase_edge", s) is False
    assert not (root / "X").exists() and not (root / "Y").exists()


def test_registered_top_level_sample_cannot_be_registered_again(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """已注册的顶层样本与拆分候选同名：判定为重复注册，不建目录、不写映射。"""
    root = tmp_path / "data"
    make_cosmx(root, "dup_guard")
    s, repo, d, client = _setup_registry_for_mapping(root, "dup_guard", tmp_path, monkeypatch)
    # 已注册一个顶层样本 A
    repo.upsert_sample({"sample_id": "A", "data_root": str(root), "has_expr": 1,
                        "has_metadata": 1, "has_positions": 1, "n_fov_samples": 1})
    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n4,B\n"
    pv = client.post("/api/v1/datasets/fov-map/preview",
                     json={"sheet": mapping, "dataset_id": "dup_guard"})
    assert pv.status_code == 400 and "不能重复注册" in pv.text and "A" in pv.text
    r = client.post("/api/v1/datasets/fov-map/split",
                    json={"sheet": mapping, "dataset_id": "dup_guard"})
    assert r.status_code == 400 and "不能重复注册" in r.text
    assert not (d / fov_split.MAPPING_FILE).exists()
    assert not (root / "A").exists() and not (root / "B").exists()
    assert fov_split.has_pending_split("dup_guard", s) is False
    assert client.post("/api/v1/datasets/fov-map/register",
                       json={"dataset_id": "dup_guard"}).status_code == 400


def test_same_named_split_children_allowed_under_different_parents(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """不同父样本下的二级拆分子样本允许同名；内部 ID 自动带父前缀区分。"""
    root = tmp_path / "data"
    make_cosmx(root, "p1")
    make_cosmx(root, "p2")
    for name in ("p1", "p2"):
        (root / name / "FOVindexing.csv").write_text(
            "FOV\n1\n2\n3\n4\n", encoding="utf-8")
    s, repo, d1, client = _setup_registry_for_mapping(root, "p1", tmp_path, monkeypatch)
    rec2 = describe_folder(root / "p2", str(root))
    rec2.pop("_files", None)
    rec2.pop("_n_genes", None)
    repo.upsert_sample(rec2)

    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n4,B\n"
    # 父样本 p1：正常按短名注册 A / B
    pv1 = client.post("/api/v1/datasets/fov-map/preview",
                      json={"sheet": mapping, "dataset_id": "p1"})
    assert pv1.status_code == 200, pv1.text
    assert [(x["sample_id"], x["display_name"]) for x in pv1.json()["samples"]] == [
        ("A", "A"), ("B", "B")]
    r1 = client.post("/api/v1/datasets/fov-map/split",
                     json={"sheet": mapping, "dataset_id": "p1"})
    assert r1.status_code == 200, r1.text
    reg1 = client.post("/api/v1/datasets/fov-map/register", json={"dataset_id": "p1"})
    assert reg1.status_code == 200, reg1.text

    # 父样本 p2 使用完全相同的子样本名：允许（不与 p1 冲突），内部名自动带 p2__ 前缀
    pv2 = client.post("/api/v1/datasets/fov-map/preview",
                      json={"sheet": mapping, "dataset_id": "p2"})
    assert pv2.status_code == 200, pv2.text
    assert [(x["sample_id"], x["display_name"]) for x in pv2.json()["samples"]] == [
        ("p2__A", "A"), ("p2__B", "B")]
    r2 = client.post("/api/v1/datasets/fov-map/split",
                     json={"sheet": mapping, "dataset_id": "p2"})
    assert r2.status_code == 200, r2.text
    reg2 = client.post("/api/v1/datasets/fov-map/register", json={"dataset_id": "p2"})
    assert reg2.status_code == 200, reg2.text

    rows = {x["sample_id"]: x for x in repo.all_samples()}
    for sid, parent in (("A", "p1"), ("B", "p1"), ("p2__A", "p2"), ("p2__B", "p2")):
        assert rows[sid]["parent_sample_id"] == parent
        sub = json.loads(rows[sid]["fov_subset"])
        assert sub["display_name"] == sid.split("__")[-1]
    # 内部 ID 不同（分析时样本名自动区分），目录各自独立
    assert rows["A"]["sample_id"] != rows["p2__A"]["sample_id"]
    assert (root / "A" / "_fov_subset.json").is_file()
    assert (root / "p2__A" / "_fov_subset.json").is_file()
    # 目录接口：显示名相同，但挂在各自父样本下；分析用内部 ID 区分
    ds = {x["id"]: x for x in client.get("/api/v1/datasets").json()}
    assert ds["A"]["display_name"] == ds["p2__A"]["display_name"] == "A"
    assert ds["p1"]["split_children"] == ["A", "B"]
    assert ds["p2"]["split_children"] == ["p2__A", "p2__B"]
    assert ds["A"]["parent_sample_id"] == "p1" and ds["p2__A"]["parent_sample_id"] == "p2"

    # 已注册的子样本再次注册/再拆分：判定重复注册
    again = client.post("/api/v1/datasets/fov-map/split",
                        json={"sheet": mapping, "dataset_id": "p1"})
    assert again.status_code == 400 and "不能重复注册" in again.text
    assert client.post("/api/v1/datasets/fov-map/register",
                       json={"dataset_id": "p1"}).status_code == 400


def test_registered_top_level_sample_cannot_be_registered_again(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """已注册的顶层样本与拆分候选同名：判定为重复注册，不建目录、不写映射。"""
    root = tmp_path / "data"
    make_cosmx(root, "dup_guard")
    s, repo, d, client = _setup_registry_for_mapping(root, "dup_guard", tmp_path, monkeypatch)
    # 已注册一个顶层样本 A
    repo.upsert_sample({"sample_id": "A", "data_root": str(root), "has_expr": 1,
                        "has_metadata": 1, "has_positions": 1, "n_fov_samples": 1})
    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n4,B\n"
    pv = client.post("/api/v1/datasets/fov-map/preview",
                     json={"sheet": mapping, "dataset_id": "dup_guard"})
    assert pv.status_code == 400 and "不能重复注册" in pv.text and "A" in pv.text
    r = client.post("/api/v1/datasets/fov-map/split",
                    json={"sheet": mapping, "dataset_id": "dup_guard"})
    assert r.status_code == 400 and "不能重复注册" in r.text
    assert not (d / fov_split.MAPPING_FILE).exists()
    assert not (root / "A").exists() and not (root / "B").exists()
    assert fov_split.has_pending_split("dup_guard", s) is False
    assert client.post("/api/v1/datasets/fov-map/register",
                       json={"dataset_id": "dup_guard"}).status_code == 400


def test_same_named_split_children_allowed_under_different_parents(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """不同父样本下的二级拆分子样本允许同名；内部 ID 自动带父前缀区分。"""
    root = tmp_path / "data"
    make_cosmx(root, "p1")
    make_cosmx(root, "p2")
    for name in ("p1", "p2"):
        (root / name / "FOVindexing.csv").write_text(
            "FOV\n1\n2\n3\n4\n", encoding="utf-8")
    s, repo, d1, client = _setup_registry_for_mapping(root, "p1", tmp_path, monkeypatch)
    rec2 = describe_folder(root / "p2", str(root))
    rec2.pop("_files", None)
    rec2.pop("_n_genes", None)
    repo.upsert_sample(rec2)

    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n4,B\n"
    # 父样本 p1：正常按短名注册 A / B
    pv1 = client.post("/api/v1/datasets/fov-map/preview",
                      json={"sheet": mapping, "dataset_id": "p1"})
    assert pv1.status_code == 200, pv1.text
    assert [(x["sample_id"], x["display_name"]) for x in pv1.json()["samples"]] == [
        ("A", "A"), ("B", "B")]
    r1 = client.post("/api/v1/datasets/fov-map/split",
                     json={"sheet": mapping, "dataset_id": "p1"})
    assert r1.status_code == 200, r1.text
    reg1 = client.post("/api/v1/datasets/fov-map/register", json={"dataset_id": "p1"})
    assert reg1.status_code == 200, reg1.text

    # 父样本 p2 使用完全相同的子样本名：允许（不与 p1 冲突），内部名自动带 p2__ 前缀
    pv2 = client.post("/api/v1/datasets/fov-map/preview",
                      json={"sheet": mapping, "dataset_id": "p2"})
    assert pv2.status_code == 200, pv2.text
    assert [(x["sample_id"], x["display_name"]) for x in pv2.json()["samples"]] == [
        ("p2__A", "A"), ("p2__B", "B")]
    r2 = client.post("/api/v1/datasets/fov-map/split",
                     json={"sheet": mapping, "dataset_id": "p2"})
    assert r2.status_code == 200, r2.text
    reg2 = client.post("/api/v1/datasets/fov-map/register", json={"dataset_id": "p2"})
    assert reg2.status_code == 200, reg2.text

    rows = {x["sample_id"]: x for x in repo.all_samples()}
    for sid, parent in (("A", "p1"), ("B", "p1"), ("p2__A", "p2"), ("p2__B", "p2")):
        assert rows[sid]["parent_sample_id"] == parent
        sub = json.loads(rows[sid]["fov_subset"])
        assert sub["display_name"] == sid.split("__")[-1]
    # 内部 ID 不同（分析时样本名自动区分），目录各自独立
    assert rows["A"]["sample_id"] != rows["p2__A"]["sample_id"]
    assert (root / "A" / "_fov_subset.json").is_file()
    assert (root / "p2__A" / "_fov_subset.json").is_file()
    # 目录接口：显示名相同，但挂在各自父样本下；分析用内部 ID 区分
    ds = {x["id"]: x for x in client.get("/api/v1/datasets").json()}
    assert ds["A"]["display_name"] == ds["p2__A"]["display_name"] == "A"
    assert ds["p1"]["split_children"] == ["A", "B"]
    assert ds["p2"]["split_children"] == ["p2__A", "p2__B"]
    assert ds["A"]["parent_sample_id"] == "p1" and ds["p2__A"]["parent_sample_id"] == "p2"

    # 已注册的子样本再次注册/再拆分：判定重复注册
    again = client.post("/api/v1/datasets/fov-map/split",
                        json={"sheet": mapping, "dataset_id": "p1"})
    assert again.status_code == 400 and "不能重复注册" in again.text
    assert client.post("/api/v1/datasets/fov-map/register",
                       json={"dataset_id": "p1"}).status_code == 400


def test_pending_split_conflict_at_commit_and_same_name_children_submittable(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """确认注册时再次判定冲突（可恢复）；不同父下的同名子样本可一起提交分析。"""
    root = tmp_path / "data"
    make_cosmx(root, "p1")
    make_cosmx(root, "p2")
    for name in ("p1", "p2"):
        (root / name / "FOVindexing.csv").write_text(
            "FOV\n1\n2\n3\n4\n", encoding="utf-8")
    s, repo, _d, client = _setup_registry_for_mapping(root, "p1", tmp_path, monkeypatch)
    rec2 = describe_folder(root / "p2", str(root))
    rec2.pop("_files", None)
    rec2.pop("_n_genes", None)
    repo.upsert_sample(rec2)
    monkeypatch.setattr(main_mod, "_require_entitlement", lambda: None)
    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n4,B\n"

    # p1 拆分完成进入待确认后，在确认注册前又注册了一个同名顶层样本 A
    r = client.post("/api/v1/datasets/fov-map/split",
                    json={"sheet": mapping, "dataset_id": "p1"})
    assert r.status_code == 200, r.text
    repo.upsert_sample({"sample_id": "A", "data_root": str(root), "has_expr": 1,
                        "has_metadata": 1, "has_positions": 1, "n_fov_samples": 1})
    reg = client.post("/api/v1/datasets/fov-map/register", json={"dataset_id": "p1"})
    assert reg.status_code == 400 and "不能重复注册" in reg.text and "A" in reg.text
    # 冲突未解决前待确认结果保留，可修正后继续注册
    assert fov_split.has_pending_split("p1", s) is True
    assert not {"A", "B"} <= {x["sample_id"] for x in repo.all_samples()}
    repo.delete_sample("A")
    reg2 = client.post("/api/v1/datasets/fov-map/register", json={"dataset_id": "p1"})
    assert reg2.status_code == 200 and set(reg2.json()["children"]) == {"A", "B"}

    # p2 同一张表：允许同名（内部 p2__A / p2__B），显示名同为 A / B
    assert client.post("/api/v1/datasets/fov-map/split",
                       json={"sheet": mapping, "dataset_id": "p2"}).status_code == 200
    reg3 = client.post("/api/v1/datasets/fov-map/register", json={"dataset_id": "p2"})
    assert reg3.status_code == 200 and set(reg3.json()["children"]) == {"p2__A", "p2__B"}
    rows = {x["sample_id"]: x for x in repo.all_samples()}
    assert rows["A"]["sample_id"] != rows["p2__A"]["sample_id"]
    assert json.loads(rows["A"]["fov_subset"])["display_name"] == "A"
    assert json.loads(rows["p2__A"]["fov_subset"])["display_name"] == "A"

    # 两个同名子样本可一起提交（不被当成“含多个 FOV 样本的父目录”）；
    # 分析上下文里用各自唯一 dataset_id（A / p2__A）区分。
    rr = client.post("/api/v1/runs", json={
        "run_id": "same_name_children", "dataset_ids": ["A", "p2__A"], "config": {}})
    assert rr.status_code != 400 or "拆分" not in rr.text, rr.text
    from cosmx_platform.workers import worker as worker_mod
    from types import SimpleNamespace
    dirs = worker_mod._sample_dirs(repo, SimpleNamespace(dataset_ids=["A", "p2__A"]),
                                   {"data_root": str(root)})
    got = dict(dirs)
    assert got["A"] == str(root / "A") and got["p2__A"] == str(root / "p2__A")
    assert got["A"] != got["p2__A"]


def test_pending_split_conflict_at_commit_and_same_name_children_submittable(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """确认注册时再次判定冲突（可恢复）；不同父下的同名子样本可一起提交分析。"""
    root = tmp_path / "data"
    make_cosmx(root, "p1")
    make_cosmx(root, "p2")
    for name in ("p1", "p2"):
        (root / name / "FOVindexing.csv").write_text(
            "FOV\n1\n2\n3\n4\n", encoding="utf-8")
    s, repo, _d, client = _setup_registry_for_mapping(root, "p1", tmp_path, monkeypatch)
    rec2 = describe_folder(root / "p2", str(root))
    rec2.pop("_files", None)
    rec2.pop("_n_genes", None)
    repo.upsert_sample(rec2)
    monkeypatch.setattr(main_mod, "_require_entitlement", lambda: None)
    mapping = "FOV,sample_id\n1,A\n2,A\n3,B\n4,B\n"

    # p1 拆分完成进入待确认后，在确认注册前又注册了一个同名顶层样本 A
    r = client.post("/api/v1/datasets/fov-map/split",
                    json={"sheet": mapping, "dataset_id": "p1"})
    assert r.status_code == 200, r.text
    repo.upsert_sample({"sample_id": "A", "data_root": str(root), "has_expr": 1,
                        "has_metadata": 1, "has_positions": 1, "n_fov_samples": 1})
    reg = client.post("/api/v1/datasets/fov-map/register", json={"dataset_id": "p1"})
    assert reg.status_code == 400 and "不能重复注册" in reg.text and "A" in reg.text
    # 冲突未解决前待确认结果保留，可修正后继续注册
    assert fov_split.has_pending_split("p1", s) is True
    assert not {"A", "B"} <= {x["sample_id"] for x in repo.all_samples()}
    repo.delete_sample("A")
    reg2 = client.post("/api/v1/datasets/fov-map/register", json={"dataset_id": "p1"})
    assert reg2.status_code == 200 and set(reg2.json()["children"]) == {"A", "B"}

    # p2 同一张表：允许同名（内部 p2__A / p2__B），显示名同为 A / B
    assert client.post("/api/v1/datasets/fov-map/split",
                       json={"sheet": mapping, "dataset_id": "p2"}).status_code == 200
    reg3 = client.post("/api/v1/datasets/fov-map/register", json={"dataset_id": "p2"})
    assert reg3.status_code == 200 and set(reg3.json()["children"]) == {"p2__A", "p2__B"}
    rows = {x["sample_id"]: x for x in repo.all_samples()}
    assert rows["A"]["sample_id"] != rows["p2__A"]["sample_id"]
    assert json.loads(rows["A"]["fov_subset"])["display_name"] == "A"
    assert json.loads(rows["p2__A"]["fov_subset"])["display_name"] == "A"

    # 两个同名子样本可一起提交（不被当成“含多个 FOV 样本的父目录”）；
    # 分析上下文里用各自唯一 dataset_id（A / p2__A）区分。
    rr = client.post("/api/v1/runs", json={
        "run_id": "same_name_children", "dataset_ids": ["A", "p2__A"], "config": {}})
    assert rr.status_code != 400 or "拆分" not in rr.text, rr.text
    from cosmx_platform.workers import worker as worker_mod
    from types import SimpleNamespace
    dirs = worker_mod._sample_dirs(repo, SimpleNamespace(dataset_ids=["A", "p2__A"]),
                                   {"data_root": str(root)})
    got = dict(dirs)
    assert got["A"] == str(root / "A") and got["p2__A"] == str(root / "p2__A")
    assert got["A"] != got["p2__A"]


def test_manual_mapping_header_variants_and_child_intake(tmp_path: Path):
    """Manual FOV sheets with 'Sample ID' / Chinese headers split and are readable.

    Regression for two connected issues: the UI button detection only knew a
    subset of header aliases (so it stayed "Import metadata"), and the reader
    did not recognise 'Sample ID'/Chinese sample columns in the child's
    FOVindexing_manual.csv.
    """
    from cosmx_intake import detect as intake_detect

    root = tmp_path / "data"
    s = _settings(tmp_path, root)
    repo = SqliteRepo(tmp_path / "runs" / "platform.db")
    for name, sheet in [
        ("map_en", "FOV,Sample ID\n1,NRPHP-A\n2,NRPHP-A\n3,RPHP-B\n4,RPHP-B\n"),
        ("map_zh", "视野;样本名称\n1;甲样本\n2;甲样本\n3;乙样本\n4;乙样本\n"),
    ]:
        d = make_cosmx(root, name)
        pd.DataFrame({"FOV": [1, 2, 3, 4]}).to_csv(d / "FOVindexing.csv", index=False)
        rec = describe_folder(d, str(root))
        rec.pop("_files", None); rec.pop("_n_genes", None)
        repo.upsert_sample(rec)
        assert fov_split.sheet_kind(sheet) == "fov_map"
        out = fov_split.write_manual_mapping(name, sheet, settings=s, repo=repo)
        assert out.get("mapping") is True, out
        kids = sorted(x["sample_id"] for x in out["samples"])
        assert len(kids) == 2

    # English header child: names preserved and sample ids readable downstream
    d = root / "NRPHP-A"
    assert d.is_dir()
    idx = cr.read_fov_sample_index(d)
    assert list(idx["fov_sample_id"]) == ["NRPHP-A", "NRPHP-A"]
    info = intake_detect(d)
    assert info["vendor"] == "cosmx" and info["runnable"] is True
    assert info["blocking"] == [] and info["split_subset"]["parent_sample_id"] == "map_en"
    assert info["panel"]["n_genes"] == 322  # 320 synthetic G* + GeneA/GeneB
    # Parent manifest points at the real parent exprMat, not a missing file in the child
    from pathlib import Path as _P
    assert _P(info["files"]["exprMat_file"]).is_file()

    # Chinese header child: reader recognises 样本名称 so fov_sample_id is populated
    zh_children = [p for p in root.iterdir() if p.is_dir()
                   and p.name not in ("map_en", "map_zh", "NRPHP-A", "RPHP-B")]
    assert len(zh_children) == 2 and {p.name for p in zh_children} == {"甲样本", "乙样本"}
    for zh_child in zh_children:
        idx2 = cr.read_fov_sample_index(zh_child)
        assert set(idx2["fov_sample_id"].astype(str)) == {zh_child.name}
        info2 = intake_detect(zh_child)
        assert info2["runnable"] is True and info2["vendor"] == "cosmx"


def test_fov_map_validate_endpoint_checks_sheet_shape():
    """上传后立即做形式检查：列齐全、有数据行、每行 FOV/样本非空、FOV 不冲突。"""
    client = TestClient(app)

    def post(sheet: str) -> dict:
        r = client.post("/api/v1/datasets/fov-map/validate", json={"sheet": sheet})
        assert r.status_code == 200, r.text
        return r.json()

    ok = post("FOV,Sample ID\n1,A\n2,A\n3,B\n")
    assert ok["ok"] is True and ok["is_fov_map"] is True
    assert ok["fov_column"] == "FOV" and ok["sample_column"] == "Sample ID"
    assert ok["n_rows"] == 3 and ok["n_fov"] == 3 and ok["n_samples"] == 2
    assert ok["errors"] == []

    zh = post("视野;样本名称\n1;甲\n2;乙\n")
    assert zh["ok"] is True and zh["n_samples"] == 2

    composite = post("FOV,Sample Position,FFPE ID,Genotype\n1,1,P1,HET\n2,2,P2,KO\n")
    assert composite["ok"] is True and composite["n_samples"] == 2

    donor = post("FOV,Donor\n1,D1\n2,D2\n")
    assert donor["ok"] is True and donor["sample_column"] == "Donor"
    assert donor["n_samples"] == 2

    dup = post("FOV,sample_id\n1,A\n1,A\n2,B\n")
    assert dup["ok"] is True and dup["n_fov"] == 2 and dup["warnings"]

    # 缺 FOV 列：普通 metadata 表不会被当成 FOV 映射表
    plain = post("sample_id,tissue,condition\ns1,colon,ctrl\n")
    assert plain["ok"] is False and plain["is_fov_map"] is False
    assert plain["has_fov_column"] is False and plain["has_identity_column"] is True
    assert any("缺少 FOV 列" in e for e in plain["errors"])

    # 有 FOV 列但缺样本列：属于格式不符合要求
    fov_only = post("FOV\n1\n2\n")
    assert fov_only["ok"] is False and fov_only["is_fov_map"] is False
    assert fov_only["has_fov_column"] is True
    assert any("缺少样本列" in e for e in fov_only["errors"])

    assert post("FOV,sample_id\n\n").get("ok") is False
    empty = post("")
    assert empty["ok"] is False and "文件内容为空" in empty["errors"]

    bad_rows = post("FOV,sample_id\n1,A\n,A\n3,\n4,B\n")
    assert bad_rows["ok"] is False and bad_rows["is_fov_map"] is True
    joined = "；".join(bad_rows["errors"])
    assert "缺少 FOV 编号" in joined and "未填写样本来源" in joined
    assert "3" in joined and "4" in joined

    conflict = post("FOV,sample_id\n1,A\n1,B\n2,A\n")
    assert conflict["ok"] is False and conflict["is_fov_map"] is True
    assert any("同一个 FOV" in e and "A" in e and "B" in e for e in conflict["errors"])


def test_fov_map_validate_endpoint_checks_sheet_shape():
    """上传后立即做形式检查：列齐全、有数据行、每行 FOV/样本非空、FOV 不冲突。"""
    client = TestClient(app)

    def post(sheet: str) -> dict:
        r = client.post("/api/v1/datasets/fov-map/validate", json={"sheet": sheet})
        assert r.status_code == 200, r.text
        return r.json()

    ok = post("FOV,Sample ID\n1,A\n2,A\n3,B\n")
    assert ok["ok"] is True and ok["is_fov_map"] is True
    assert ok["fov_column"] == "FOV" and ok["sample_column"] == "Sample ID"
    assert ok["n_rows"] == 3 and ok["n_fov"] == 3 and ok["n_samples"] == 2
    assert ok["errors"] == []

    zh = post("视野;样本名称\n1;甲\n2;乙\n")
    assert zh["ok"] is True and zh["n_samples"] == 2

    composite = post("FOV,Sample Position,FFPE ID,Genotype\n1,1,P1,HET\n2,2,P2,KO\n")
    assert composite["ok"] is True and composite["n_samples"] == 2

    dup = post("FOV,sample_id\n1,A\n1,A\n2,B\n")
    assert dup["ok"] is True and dup["n_fov"] == 2 and dup["warnings"]

    # 缺 FOV 列：普通 metadata 表不会被当成 FOV 映射表
    plain = post("sample_id,tissue,condition\ns1,colon,ctrl\n")
    assert plain["ok"] is False and plain["is_fov_map"] is False
    assert plain["has_fov_column"] is False and plain["has_identity_column"] is True
    assert any("缺少 FOV 列" in e for e in plain["errors"])

    # 有 FOV 列但缺样本列：属于格式不符合要求
    fov_only = post("FOV\n1\n2\n")
    assert fov_only["ok"] is False and fov_only["is_fov_map"] is False
    assert fov_only["has_fov_column"] is True
    assert any("缺少样本列" in e for e in fov_only["errors"])

    assert post("FOV,sample_id\n\n").get("ok") is False
    empty = post("")
    assert empty["ok"] is False and "文件内容为空" in empty["errors"]

    bad_rows = post("FOV,sample_id\n1,A\n,A\n3,\n4,B\n")
    assert bad_rows["ok"] is False and bad_rows["is_fov_map"] is True
    joined = "；".join(bad_rows["errors"])
    assert "缺少 FOV 编号" in joined and "未填写样本来源" in joined
    assert "3" in joined and "4" in joined

    conflict = post("FOV,sample_id\n1,A\n1,B\n2,A\n")
    assert conflict["ok"] is False and conflict["is_fov_map"] is True
    assert any("同一个 FOV" in e and "A" in e and "B" in e for e in conflict["errors"])
