"""修订前快照：重跑会覆盖同名文件，上一版的小文件要留一份。"""
from __future__ import annotations

import json
from pathlib import Path

from cosmx_platform.services.snapshot import snapshot_before_revision


def _make_run(base: Path) -> Path:
    run = base / "runs" / "demo"
    (run / "p1").mkdir(parents=True)
    (run / "annot").mkdir(parents=True)
    (run / "p1" / "adata_p1.h5ad").write_bytes(b"x" * 1024)
    (run / "p1" / "umap_overview.png").write_bytes(b"img")
    (run / "annot" / "final_composition.csv").write_text("a,b\n1,2\n", encoding="utf-8")
    (run / "report_r1.html").write_text("<html>x</html>", encoding="utf-8")
    (run / "config_r1.json").write_text("{}", encoding="utf-8")
    return run


def test_snapshot_copies_small_files_and_skips_binaries(tmp_path: Path) -> None:
    run = _make_run(tmp_path)
    info = snapshot_before_revision(run, 1)
    assert info["error"] == "" and info["skipped"] is False
    assert info["copied"] >= 3
    snap = run / "_prev_r1"
    assert (snap / "p1" / "umap_overview.png").is_file()
    assert (snap / "annot" / "final_composition.csv").is_file()
    assert (snap / "config_r1.json").is_file()
    # 大二进制与报告不复制：前者体积大，后者按版本命名不会丢
    assert not (snap / "p1" / "adata_p1.h5ad").exists()
    assert not (snap / "report_r1.html").exists()
    meta = json.loads((snap / "SNAPSHOT.json").read_text(encoding="utf-8"))
    assert meta["parent_revision"] == 1 and meta["copied"] == info["copied"]


def test_snapshot_is_idempotent(tmp_path: Path) -> None:
    run = _make_run(tmp_path)
    snapshot_before_revision(run, 1)
    again = snapshot_before_revision(run, 1)
    assert again["skipped"] is True
    assert again["error"] == ""


def test_snapshot_does_not_nest(tmp_path: Path) -> None:
    run = _make_run(tmp_path)
    snapshot_before_revision(run, 1)
    snapshot_before_revision(run, 2)
    snap2 = run / "_prev_r2"
    assert snap2.is_dir()
    assert not (snap2 / "_prev_r1").exists(), "快照里不能再套一份旧快照"
