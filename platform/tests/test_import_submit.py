"""Regression tests for the workbench submit path and sample import.

Covers the 1.0.0 bug where submitting any run from the parameter form failed
with ``stability.min_counts_grid must be a list`` (the form posts comma strings)
and silently dropped base defaults not shown in the form, plus sample-import
defects found in the same review.
"""
from __future__ import annotations

import io
import re
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml
from fastapi.testclient import TestClient

import cosmx_platform.main as main_mod
from cosmx_platform.config import load_analysis_config
from cosmx_platform.main import app
from cosmx_platform.repositories.sqlite_repo import SqliteRepo
from cosmx_platform.services import catalog
from cosmx_platform.services.ingest_catalog import (import_zip, parse_sample_sheet,
                                                     scan_folder)
from cosmx_platform.services.param_spec import normalize_config
from cosmx_platform.services.revise import create_revision, preview_revision


@pytest.fixture
def repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SqliteRepo:
    r = SqliteRepo(tmp_path / "submit.db")
    monkeypatch.setattr(main_mod, "_repo", r)
    return r


def _form_config() -> dict:
    """Replicate the workbench's collectConfig() from param_schema defaults."""
    schema_path = Path(__file__).resolve().parents[1] / "config" / "param_schema.yaml"
    schema = yaml.safe_load(schema_path.read_text(encoding="utf-8"))
    cfg: dict = {}
    for sec, info in schema.items():
        for p in info.get("params") or []:
            v = p.get("default", "")
            t = p.get("type")
            if t == "bool":
                v = bool(v)
            elif t in ("int", "float"):
                v = float(v) if t == "float" else int(v)
            elif t == "select":
                opts = p.get("options") or []
                first = opts[0] if opts else v
                if isinstance(first, dict):
                    first = first.get("value", v)
                v = v if v != "" else first
            if sec == "run":
                cfg[p["key"]] = v          # collectConfig flattens run.* to top level
            else:
                cfg.setdefault(sec, {})[p["key"]] = v
    return cfg


def test_normalize_config_coerces_form_strings() -> None:
    cfg = normalize_config({
        "purpose": "composition",
        "stability": {"enabled": "true", "min_counts_grid": "50, 100, 130",
                      "resolution_grid": "0.5,0.8,1.1", "n_pcs_grid": "30"},
        "spatial_neighborhood": {"radius_um": "30,50,100"},
        "annotate": {"expect_lineages": "T_NK,B", "markers": ""},
        "qc": {"min_counts": "120"},
    })
    st = cfg["stability"]
    assert st["enabled"] is True
    assert st["min_counts_grid"] == [50, 100, 130]
    assert all(isinstance(x, int) for x in st["min_counts_grid"])
    assert st["resolution_grid"] == [0.5, 0.8, 1.1]
    assert st["n_pcs_grid"] == [30]
    assert cfg["spatial_neighborhood"]["radius_um"] == [30, 50, 100]
    assert cfg["annotate"]["expect_lineages"] == ["T_NK", "B"]
    assert cfg["annotate"]["markers"] == ""      # plain string stays untouched
    assert cfg["qc"]["min_counts"] == 120


def test_normalize_config_keeps_integer_script_args_as_int() -> None:
    """Int CLI options must not be turned into floats by config normalization.

    Regression: ``low_threshold`` and ``spatial_smooth`` were validated as
    ``num`` and coerced to ``110.0`` / ``0.0``; the analysis scripts declare
    them with argparse ``type=int`` and every QC/annotate stage failed with
    ``invalid int value: '110.0'``.
    """
    cfg = normalize_config({
        "qc": {"low_threshold": "110"},
        "annotate": {"spatial_smooth": "0"},
    })
    assert cfg["qc"]["low_threshold"] == 110
    assert isinstance(cfg["qc"]["low_threshold"], int)
    assert cfg["annotate"]["spatial_smooth"] == 0
    assert isinstance(cfg["annotate"]["spatial_smooth"], int)


def test_stage_flags_format_integral_floats_without_decimal() -> None:
    from cosmx_platform.services.stages import _flags

    assert _flags({"low_threshold": 110.0, "spatial_smooth": 0.0,
                   "resolution": 0.8}) == [
        "--low-threshold", "110", "--spatial-smooth", "0",
        "--resolution", "0.8",
    ]


def test_workbench_form_submit_is_accepted_and_keeps_defaults(repo: SqliteRepo) -> None:
    """A form-shaped payload (all strings) must not fail validation, and base
    defaults not shown in the form must survive."""
    cfg = _form_config()
    # The old form defaults were strings "50,90,130" / "0.6,0.8,1.0"; use those
    # explicitly to exercise the numeric-list coercion path.
    cfg["stability"]["min_counts_grid"] = "50,90,130"
    cfg["stability"]["resolution_grid"] = "0.6,0.8,1.0"
    c = TestClient(app)
    r = c.post("/api/v1/runs", json={"run_id": "form_run", "dataset_ids": ["mouse_colon"],
                                     "config": cfg})
    assert r.status_code == 200, r.text
    saved = repo.get_run("form_run").config.model_dump(mode="json")
    assert saved["stability"]["min_counts_grid"] == [50, 90, 130]
    assert saved["stability"]["resolution_grid"] == [0.6, 0.8, 1.0]
    # defaults that the form does not expose (regression for silent loss)
    assert saved["stability"]["rule"] == "v2"
    assert saved["adjudicate"]["method"] == "dual"
    assert saved["annotate"]["marker_set"] == "default"
    assert saved["transfer"]["on_no_match"] == "skip"
    assert "min_overlap" not in saved["transfer"]
    assert "aggregation" not in saved["transfer"]
    assert saved["spatial_neighborhood"]["niche_method"] == "leiden_on_knn"
    assert saved["spatial_neighborhood"]["radius_um"] == [30, 50, 100]
    # form's own top-level fields are kept
    assert saved["purpose"] == "composition"
    assert saved["confirm_mode"] == "interactive"


def test_new_task_can_be_submitted_while_another_is_running(repo: SqliteRepo) -> None:
    """后台有任务在跑时，用新样本提交新任务不能被拦住（进入排队即可）。"""
    cfg = _form_config()
    c = TestClient(app)
    r1 = c.post("/api/v1/runs", json={"run_id": "busy_run", "dataset_ids": ["s1"], "config": cfg})
    assert r1.status_code == 200, r1.text
    repo.update_status("busy_run", 1, "RUNNING", "cluster")
    r2 = c.post("/api/v1/runs", json={"run_id": "second_run", "dataset_ids": ["s2"], "config": cfg})
    assert r2.status_code == 200, r2.text
    body = r2.json()
    assert body["status"] == "QUEUED"
    rec = repo.get_run("second_run")
    assert rec is not None and rec.dataset_ids == ["s2"]


def test_dir_writable_probe_does_not_delete_probe_file(tmp_path: Path,
                                                       monkeypatch: pytest.MonkeyPatch) -> None:
    """写权限探针只写不删：删除探针在受管环境/安全软件下可能异常终止进程。"""
    orig_unlink = Path.unlink

    def guarded_unlink(self: Path, *args, **kwargs):
        if self.name == ".write_probe":
            raise AssertionError("write probe must not call unlink()")
        return orig_unlink(self, *args, **kwargs)

    monkeypatch.setattr(Path, "unlink", guarded_unlink)
    out = tmp_path / "out"
    assert main_mod._dir_writable(out) is True
    assert (out / ".write_probe").is_file()


def test_workbench_form_blank_grids_use_derived_defaults(repo: SqliteRepo) -> None:
    cfg = _form_config()
    assert cfg["stability"]["min_counts_grid"] == ""
    c = TestClient(app)
    r = c.post("/api/v1/runs", json={"run_id": "form_blank", "dataset_ids": ["mouse_colon"],
                                     "config": cfg})
    assert r.status_code == 200, r.text
    st = repo.get_run("form_blank").config.model_dump(mode="json")["stability"]
    assert st["min_counts_grid"] == [] and st["resolution_grid"] == []
    assert st["n_pcs_grid"] == [30]


def test_invalid_form_grid_returns_clear_400(repo: SqliteRepo) -> None:
    cfg = _form_config()
    cfg["stability"]["min_counts_grid"] = "50,abc"
    r = TestClient(app).post("/api/v1/runs", json={
        "run_id": "form_bad", "dataset_ids": ["mouse_colon"], "config": cfg})
    assert r.status_code == 400
    assert "min_counts_grid" in r.json()["detail"] and "数值" in r.json()["detail"]
    assert repo.get_run("form_bad") is None


def test_revision_accepts_form_string_grids(repo: SqliteRepo) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    repo.create_run("rev_form", ["s1"], cfg)
    repo.update_status("rev_form", 1, "COMPLETED", "report")
    form = {"stability": {"min_counts_grid": "50,100,130", "resolution_grid": "0.5,0.8,1.1"}}
    pv = preview_revision(repo, "rev_form", form)
    assert pv["rerun_from"] == "stability"
    changed = {c["path"] for c in pv["changes"]}
    assert "stability.min_counts_grid" in changed
    assert "stability.resolution_grid" in changed
    out = create_revision(repo, "rev_form", form, rerun_from="stability")
    assert out["rerun_from"] == "stability"
    new = repo.get_run("rev_form", 2)
    assert new.config.model_dump(mode="json")["stability"]["min_counts_grid"] == [50, 100, 130]
    assert new.config.model_dump(mode="json")["stability"]["resolution_grid"] == [0.5, 0.8, 1.1]


def test_integration_validation_is_reachable(repo: SqliteRepo) -> None:
    """The validation block used to sit after an unconditional raise."""
    repo.upsert_sample({"sample_id": "h1", "organism": "human", "chip_id": "c1",
                        "has_expr": 1, "has_metadata": 1, "has_positions": 1})
    repo.upsert_sample({"sample_id": "m1", "organism": "mouse", "chip_id": "c2",
                        "has_expr": 1, "has_metadata": 1, "has_positions": 1})
    cfg = load_analysis_config().model_dump(mode="json")
    cfg["integration"] = {**cfg.get("integration", {}), "enabled": True,
                          "dataset_ids": ["h1", "m1"], "batch_key": "chip_id"}
    r = TestClient(app).post("/api/v1/runs", json={
        "run_id": "mix_species", "dataset_ids": ["h1", "m1"], "config": cfg})
    assert r.status_code == 400
    assert "cross-species" in r.json()["detail"]
    assert repo.get_run("mix_species") is None


def test_register_sample_sheet_copies_file_flags(repo: SqliteRepo, tmp_path: Path,
                                                  monkeypatch: pytest.MonkeyPatch) -> None:
    """A CSV sample sheet only carries metadata; file flags must come from disk,
    otherwise the sample stays "missing files" and can never be submitted."""
    root = tmp_path / "raw"
    s1 = root / "s1"
    s1.mkdir(parents=True)
    genes = [f"G{i}" for i in range(400)]
    (s1 / "exprMat_file.csv").write_text(
        "fov,cell_ID," + ",".join(genes) + "\n1,1," + ",".join(["0"] * len(genes)) + "\n",
        encoding="utf-8")
    (s1 / "metadata_file.csv").write_text("fov,cell_ID\n1,1\n", encoding="utf-8")
    (s1 / "fov_positions_file.csv").write_text("fov,X_mm,Y_mm\n1,0,0\n", encoding="utf-8")
    home = tmp_path / "home"
    (home / "config").mkdir(parents=True)
    (home / "config" / "base.yaml").write_text(
        "analysis: {remote_mode: false, local_data_root: '" + root.as_posix() + "'}\n",
        encoding="utf-8")
    stub = SimpleNamespace(home=home, config_dir=home / "config", ssh_password="")
    monkeypatch.setattr(main_mod, "get_settings", lambda: stub)

    out = main_mod.register_samples({"sheet": "sample_id,chip_id,tissue\ns1,chipA,kidney"})
    assert out["registered"] == 1
    row = {r["sample_id"]: r for r in repo.all_samples()}["s1"]
    assert row["has_expr"] == 1 and row["has_metadata"] == 1 and row["has_positions"] == 1
    assert row["data_root"] == str(root)
    assert row["tissue"] == "kidney" and row["chip_id"] == "chipA"


def test_sample_without_positions_is_not_available(repo: SqliteRepo, tmp_path: Path,
                                                    monkeypatch: pytest.MonkeyPatch) -> None:
    (repo.db_path.parent / "base.yaml").write_text(
        "analysis: {remote_mode: false}\n", encoding="utf-8")
    root = repo.db_path.parent / "data" / "raw"
    for sid in ("ok", "no_pos"):
        (root / sid).mkdir(parents=True)
    repo.upsert_sample({"sample_id": "ok", "has_expr": 1, "has_metadata": 1,
                        "has_positions": 1})
    repo.upsert_sample({"sample_id": "no_pos", "has_expr": 1, "has_metadata": 1,
                        "has_positions": 0})
    monkeypatch.setattr(catalog, "SqliteRepo", lambda _p: repo)
    monkeypatch.setattr(catalog, "get_settings",
                        lambda: SimpleNamespace(home=repo.db_path.parent,
                                                config_dir=repo.db_path.parent))
    rows = {d["id"]: d for d in catalog.list_datasets()}
    assert rows["ok"]["available"] is True
    assert rows["no_pos"]["available"] is False
    assert "fov_positions" in rows["no_pos"]["missing"]


def test_remote_scan_script_compiles() -> None:
    """The python snippet sent to the compute host must be syntactically valid
    (it previously had a mis-indented ``with`` body and failed every remote scan)."""
    src = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform" /
           "services" / "ingest_catalog.py").read_text(encoding="utf-8")
    m = re.search(r'scan_py = """(.*?)"""', src, re.S)
    assert m, "remote scan snippet not found"
    compile(m.group(1).replace("\\\\", "\\"), "<scan_py>", "exec")


def test_parse_sheet_still_parses_aliases() -> None:
    rows = parse_sample_sheet("folder,chip_id,tissue,organism\ns1,RunA,kidney,human\n")
    assert rows == [{"sample_id": "s1", "chip_id": "RunA", "tissue": "kidney",
                     "organism": "human"}]


def _zip_bytes(files: dict[str, str]) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for name, content in files.items():
            zf.writestr(name, content)
    return buf.getvalue()


def _rna_files() -> dict[str, str]:
    genes = [f"G{i}" for i in range(400)]
    return {
        "exprMat_file.csv": "fov,cell_ID," + ",".join(genes) + "\n1,1," + ",".join(["0"] * 400) + "\n",
        "metadata_file.csv": "fov,cell_ID\n1,1\n",
        "fov_positions_file.csv": "fov,X_mm,Y_mm\n1,0,0\n",
    }


def test_parse_sheet_handles_bom_and_semicolon() -> None:
    rows = parse_sample_sheet("\ufeffsample_id;tissue;condition\ns1;colon;treated\n")
    assert rows == [{"sample_id": "s1", "tissue": "colon", "condition": "treated"}]
    rows2 = parse_sample_sheet("sample_id\tchip_id\ns2\tRunB\n")
    assert rows2 == [{"sample_id": "s2", "chip_id": "RunB"}]


def test_import_zip_strips_wrapper_folders(tmp_path: Path) -> None:
    files = {f"wrapper/runA/flatFiles/sampleX/{k}": v for k, v in _rna_files().items()}
    files["wrapper/README.txt"] = "not part of the sample"
    zpath = tmp_path / "nested.zip"
    zpath.write_bytes(_zip_bytes(files))
    root = tmp_path / "raw"
    out = import_zip(zpath, root=str(root), name="nested_sample")
    assert out["sample"]["sample_id"] == "nested_sample"
    assert out["sample"]["kind"] == "rna"
    assert out["sample"]["has_expr"] == 1
    assert out["sample"]["has_metadata"] == 1
    assert out["sample"]["has_positions"] == 1
    dest = root / "nested_sample"
    assert (dest / "exprMat_file.csv").is_file()
    assert not (dest / "wrapper").exists()
    assert not (dest / "README.txt").exists()


def test_import_zip_flat_root_files(tmp_path: Path) -> None:
    zpath = tmp_path / "flat.zip"
    zpath.write_bytes(_zip_bytes(_rna_files()))
    out = import_zip(zpath, root=str(tmp_path / "raw"), name="flat_sample")
    assert out["n_files"] == 3
    assert out["sample"]["sample_id"] == "flat_sample"
    assert out["sample"]["has_positions"] == 1
    assert (tmp_path / "raw" / "flat_sample" / "metadata_file.csv").is_file()


def test_import_zip_rejects_protein_export(tmp_path: Path) -> None:
    cols = ["fov", "cell_ID"] + [f"P{i}" for i in range(40)]
    files = {"proteinexpr.csv": ",".join(cols) + "\n"}
    zpath = tmp_path / "prot.zip"
    zpath.write_bytes(_zip_bytes(files))
    with pytest.raises(ValueError, match="空间蛋白"):
        import_zip(zpath, root=str(tmp_path / "raw"), name="prot_sample")


def test_import_zip_rejects_multiple_samples(tmp_path: Path) -> None:
    files = _rna_files()
    both = {**{f"A/{k}": v for k, v in files.items()},
            **{f"B/{k}": v for k, v in files.items()}}
    zpath = tmp_path / "multi.zip"
    zpath.write_bytes(_zip_bytes(both))
    with pytest.raises(ValueError, match="多个样本目录"):
        import_zip(zpath, root=str(tmp_path / "raw"), name="multi")


def test_import_zip_rejects_path_traversal(tmp_path: Path) -> None:
    files = {**{f"sample/{k}": v for k, v in _rna_files().items()},
             "sample/../../evil.txt": "x"}
    zpath = tmp_path / "evil.zip"
    zpath.write_bytes(_zip_bytes(files))
    with pytest.raises(ValueError, match="非法路径"):
        import_zip(zpath, root=str(tmp_path / "raw"), name="evil")
    assert not (tmp_path / "evil.txt").exists()


def test_upload_endpoint_registers_zip_sample(repo: SqliteRepo, tmp_path: Path,
                                              monkeypatch: pytest.MonkeyPatch) -> None:
    home = tmp_path / "home"
    (home / "config").mkdir(parents=True)
    (home / "config" / "base.yaml").write_text(
        "analysis: {remote_mode: false, local_data_root: '" + (tmp_path / "raw").as_posix() + "'}\n",
        encoding="utf-8")
    stub = SimpleNamespace(home=home, config_dir=home / "config", ssh_password="")
    monkeypatch.setattr(main_mod, "get_settings", lambda: stub)
    z = _zip_bytes({k: v for k, v in _rna_files().items()})
    r = TestClient(app).post("/api/v1/datasets/upload?name=up1&root=" + (tmp_path / "raw").as_posix(),
                             content=z, headers={"Content-Type": "application/zip"})
    assert r.status_code == 200, r.text
    body = r.json()
    assert body["ok"] is True and body["registered"] is True
    row = {x["sample_id"]: x for x in repo.all_samples()}["up1"]
    assert row["has_expr"] == 1 and row["has_metadata"] == 1 and row["has_positions"] == 1
    assert row["source"] == "upload"


def test_metadata_sheet_updates_existing_without_clearing_files(
        repo: SqliteRepo, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    home = tmp_path / "home"
    (home / "config").mkdir(parents=True)
    (home / "config" / "base.yaml").write_text(
        "analysis: {remote_mode: false, local_data_root: '" + (tmp_path / "raw").as_posix() + "'}\n",
        encoding="utf-8")
    stub = SimpleNamespace(home=home, config_dir=home / "config", ssh_password="")
    monkeypatch.setattr(main_mod, "get_settings", lambda: stub)
    repo.upsert_sample({"sample_id": "s1", "data_root": "D:/elsewhere", "chip_id": "old",
                        "has_expr": 1, "has_metadata": 1, "has_positions": 1,
                        "source": "scan"})
    out = main_mod.register_samples({"sheet": "sample_id,chip_id,condition\ns1,chipX,treated\n"})
    assert out["registered"] == 1
    row = {r["sample_id"]: r for r in repo.all_samples()}["s1"]
    assert row["chip_id"] == "chipX" and row["condition"] == "treated"
    assert row["data_root"] == "D:/elsewhere"
    assert row["has_expr"] == 1 and row["has_positions"] == 1


def test_run_and_dataset_ids_cannot_escape_directories(repo: SqliteRepo) -> None:
    cfg = load_analysis_config().model_dump(mode="json")
    c = TestClient(app)
    for rid, did, needle in [("../escape", "s1", "任务名称"),
                             ("good_run", "../escape", "样本 ID")]:
        r = c.post("/api/v1/runs", json={"run_id": rid, "dataset_ids": [did], "config": cfg})
        assert r.status_code == 400 and needle in r.json()["detail"]
    assert repo.get_run("good_run") is None
    from cosmx_platform.config import run_dir
    with pytest.raises(ValueError):
        run_dir("../escape")


def test_path_settings_reject_relative_output_root() -> None:
    r = TestClient(app).put("/api/v1/settings/paths",
                            json={"local_runs_root": "relative/runs"})
    assert r.status_code == 400 and "绝对路径" in r.json()["detail"]


def test_scan_folder_uses_sample_parent_as_data_root(tmp_path: Path) -> None:
    root = tmp_path / "raw"
    sample = root / "runA" / "flatFiles" / "s1"
    sample.mkdir(parents=True)
    genes = [f"G{i}" for i in range(400)]
    (sample / "exprMat_file.csv").write_text(
        "fov,cell_ID," + ",".join(genes) + "\n1,1," + ",".join(["0"] * 400) + "\n",
        encoding="utf-8")
    (sample / "metadata_file.csv").write_text("fov,cell_ID\n1,1\n", encoding="utf-8")
    (sample / "fov_positions_file.csv").write_text("fov,X_mm,Y_mm\n1,0,0\n", encoding="utf-8")
    home = tmp_path / "home"
    (home / "config").mkdir(parents=True)
    (home / "config" / "base.yaml").write_text(
        "analysis: {remote_mode: false, local_data_root: '" + root.as_posix() + "'}\n",
        encoding="utf-8")
    stub = SimpleNamespace(home=home, config_dir=home / "config", ssh_password="")
    # Paths copied from Explorer may carry surrounding quotes; accept them too.
    out = scan_folder(' "' + root.as_posix() + '" ', settings=stub)
    assert out["n_found"] == 1
    rec = out["samples"][0]
    assert rec["sample_id"] == "s1"
    assert rec["data_root"] == str(sample.parent)
    assert rec["has_expr"] == 1 and rec["has_metadata"] == 1 and rec["has_positions"] == 1
