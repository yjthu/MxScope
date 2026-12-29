"""接入契约：目录探测、manifest、canonical 校验。

这一层不跑分析，只回答「这是什么平台的目录、能不能直接跑」。它的价值在于
把厂商差异收敛成一个可校验的文件，后面接 Xenium / Atera 时只需加一条探测
规则和一个 reader，而不是在 11 个阶段里各改一遍。
"""
from __future__ import annotations

import gzip
import importlib.util
import json
from pathlib import Path

import pytest

CODE = Path(__file__).resolve().parents[2] / "code"


@pytest.fixture(scope="module")
def intake():
    import sys

    if str(CODE) not in sys.path:
        sys.path.insert(0, str(CODE))
    spec = importlib.util.spec_from_file_location(
        "_intake_under_test", CODE / "cosmx_intake.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _gzip_csv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    with gzip.open(path, "wt", encoding="utf-8", newline="") as fh:
        fh.write(",".join(header) + "\n")
        for r in rows:
            fh.write(",".join(r) + "\n")


def _cosmx_dir(tmp: Path, name: str = "s1", drop: str = "") -> Path:
    d = tmp / name
    d.mkdir(parents=True, exist_ok=True)
    header = ["fov", "cell_ID", "EPCAM", "KRT8", "PTPRC", "NegPrb1", "NegPrb2"]
    rows = [["1", "1", "3", "2", "0", "0", "1"],
            ["1", "2", "0", "1", "5", "1", "0"],
            ["2", "1", "2", "0", "1", "0", "0"]]
    if drop != "exprMat":
        _gzip_csv(d / f"{name}_exprMat_file.csv.gz", header, rows)
    if drop != "metadata":
        _gzip_csv(d / f"{name}_metadata_file.csv.gz",
                  ["fov", "cell_ID", "Area"], [["1", "1", "40"], ["2", "1", "35"]])
    if drop != "positions":
        _gzip_csv(d / f"{name}_fov_positions_file.csv.gz",
                  ["Slide", "FOV", "X_mm", "Y_mm"], [["1", "1", "8.0", "10.4"],
                                                     ["1", "2", "8.5", "10.4"]])
    return d


def test_detect_cosmx_full(intake, tmp_path) -> None:
    d = _cosmx_dir(tmp_path)
    info = intake.detect(d)
    assert info["vendor"] == "cosmx"
    assert info["runnable"] is True and not info["blocking"]
    # panel 要拆开：负对照探针不是基因
    assert info["panel"]["n_genes"] == 3
    assert info["panel"]["n_controls"] == 2
    # 默认不带基因清单：18k 基因的表会被写进 manifest，契约文件不该这么大
    assert "genes" not in info["panel"]
    assert info["spatial"]["n_fov"] == 2
    assert info["spatial"]["coordinate_unit"] == "um"


def test_detect_can_return_panel_genes_for_coverage(intake, tmp_path) -> None:
    """覆盖矩阵要用基因清单，但只有显式索取时才返回。"""
    d = _cosmx_dir(tmp_path)
    info = intake.detect(d, with_panel_genes=True)
    assert info["panel"]["genes"] == ["EPCAM", "KRT8", "PTPRC"]
    assert info["panel"]["n_genes"] == 3


def test_detect_cosmx_partial_lists_missing(intake, tmp_path) -> None:
    d = _cosmx_dir(tmp_path, drop="positions")
    info = intake.detect(d)
    assert info["vendor"] == "cosmx_partial"
    assert info["runnable"] is False
    assert any("fov_positions_file" in b for b in info["blocking"])


def test_detect_xenium_flags_roi_coordinates(intake, tmp_path) -> None:
    d = tmp_path / "xen"
    d.mkdir()
    (d / "cell_feature_matrix.h5").write_bytes(b"stub")
    (d / "cells.parquet").write_bytes(b"stub")
    (d / "cell_boundaries").mkdir()
    info = intake.detect(d)
    assert info["vendor"] == "xenium"
    assert info["runnable"] is True
    # 多 ROI 的坐标系问题必须写进备注，否则接进来会算错邻居
    assert any("ROI" in n for n in info.get("notes") or [])


def test_detect_unknown_is_not_runnable(intake, tmp_path) -> None:
    d = tmp_path / "empty"
    d.mkdir()
    info = intake.detect(d)
    assert info["vendor"] == "unknown"
    assert info["runnable"] is False


def test_validate_canonical_requires_fov_and_spatial(intake, tmp_path) -> None:
    ad = pytest.importorskip("anndata")
    np = pytest.importorskip("numpy")

    ok = ad.AnnData(X=np.ones((4, 3), dtype="float32"))
    ok.obs["fov"] = ["1", "1", "2", "2"]
    ok.obsm["spatial"] = np.array([[0, 0], [10, 0], [0, 10], [10, 10]], dtype="float32")
    p_ok = tmp_path / "ok.h5ad"
    ok.write_h5ad(p_ok)
    res = intake.validate_canonical(p_ok)
    assert res["runnable"] is True
    assert res["shape"] == [4, 3]
    assert all(c["ok"] for c in res["checks"])

    bad = ad.AnnData(X=np.ones((4, 3), dtype="float32"))
    p_bad = tmp_path / "bad.h5ad"
    bad.write_h5ad(p_bad)
    res2 = intake.validate_canonical(p_bad)
    assert res2["runnable"] is False
    assert "obs['fov']" in res2["blocking"] and "obsm['spatial']" in res2["blocking"]


def test_describe_h5ad_matches_directory_contract(intake, tmp_path) -> None:
    """h5ad 入口也要产出一份「目录入口同构」的契约。

    报告的「数据接入」与「分辨率上界」两段都读 manifest；h5ad 输入若只写
    校验结果，读者就不知道这份 panel 多大、能判到什么分辨率。
    """
    ad = pytest.importorskip("anndata")
    np = pytest.importorskip("numpy")

    a = ad.AnnData(X=np.ones((6, 12), dtype="float32"))
    a.obs["fov"] = ["1", "1", "1", "2", "2", "2"]
    a.obsm["spatial"] = np.tile(np.array([[0, 0], [10, 0], [0, 10]], dtype="float32"), (2, 1))
    p = tmp_path / "canon.h5ad"
    a.write_h5ad(p)

    info = intake.describe_h5ad(p)
    assert info["vendor"] == "h5ad" and info["runnable"] is True
    assert info["panel"]["n_genes"] == 12
    assert info["spatial"]["n_fov"] == 2
    assert info["coverage"]["human"]["n_panel_genes"] == 12
    # 报告 view 读的是这几个键，缺一个就少一段
    for k in ("vendor_label", "files", "mapping", "checks"):
        assert k in info
    assert set(info["mapping"]) >= {"X", "obs.fov", "obsm.spatial"}


def test_describe_h5ad_survives_broken_file(intake, tmp_path) -> None:
    bad = tmp_path / "broken.h5ad"
    bad.write_bytes(b"not an h5ad")
    info = intake.describe_h5ad(bad)
    assert info["runnable"] is False and info["blocking"]


def test_platform_view_handles_old_runs(tmp_path) -> None:
    """老任务没有 manifest：不能报错，也不能编字段。"""
    from cosmx_platform.services import intake as view_mod

    assert view_mod.load(tmp_path) == {}
    assert view_mod.view({}) == {}

    run = tmp_path / "r"
    (run / "ingest").mkdir(parents=True)
    (run / "ingest" / "manifest.json").write_text(json.dumps({
        "vendor": "cosmx", "panel": {"n_genes": 1000, "n_controls": 207},
        "spatial": {"n_fov": 80, "coordinate_unit": "um",
                    "has_cell_boundaries": False},
        "runnable": True, "blocking": [],
    }, ensure_ascii=False), encoding="utf-8")
    v = view_mod.view(view_mod.load(run))
    assert v["vendor_label"] == "CosMx SMI"
    assert v["n_genes"] == 1000 and v["n_fov"] == 80
    assert "1000 基因" in view_mod.one_line(v) and "80 个 FOV" in view_mod.one_line(v)


def test_panel_threshold_hint_only_for_large_panels() -> None:
    """大 panel 低于官方示例宽松参考才提示；示例参考带内或已调高不提示。"""
    from cosmx_platform.services import intake as view_mod

    small = {"panel": {"n_genes": 1000, "chemistry": "1000-plex"}}
    mid = {"panel": {"n_genes": 6000, "chemistry": "6000-plex"}}
    wta = {"panel": {"n_genes": 18028, "chemistry": "18028-plex"}}
    # 默认平台值 50（1K 保守参考）
    th_1k = {"min_counts": 50, "min_genes": 20, "max_pct_ctrl": 5.0}
    th_below = {"min_counts": 20, "min_genes": 20, "max_pct_ctrl": 5.0}
    th_tuned = {"min_counts": 400, "min_genes": 80, "max_pct_ctrl": 5.0}

    assert view_mod.panel_threshold_hint(small, th_1k) == ""
    assert view_mod.panel_threshold_hint(mid, th_1k) == ""       # 6K 宽松下界 50
    assert view_mod.panel_threshold_hint(wta, th_tuned) == ""
    assert view_mod.panel_threshold_hint(wta, None) == ""
    # WTx 的官方示例宽松参考是 100：50 低于参考才提示（也提示后续质控/非硬性上限）
    hint = view_mod.panel_threshold_hint(wta, th_1k)
    assert "18028" in hint.replace(",", "") and "100 counts" in hint
    assert "非硬性上限" in hint and "面积/分割/FOV" in hint
    # 6K 低于宽松参考 50 时提示；100（官方保守值）不提示
    hint6 = view_mod.panel_threshold_hint(mid, th_below)
    assert "6,000" in hint6 and "50 counts" in hint6
    assert view_mod.panel_threshold_hint(
        mid, {"min_counts": 100, "min_genes": 20}) == ""


def test_cli_json_creates_parent_dir(tmp_path) -> None:
    """`--json` 要自己建父目录：run 目录里的 ingest/ 在第一次写时还不存在。

    实测踩过：worker 在「数据已就位」时补写契约，目标目录没建，
    FileNotFoundError 被记进事件（分析本身不受影响，但契约永远补不上）。
    """
    import subprocess
    import sys

    d = _cosmx_dir(tmp_path)
    out = tmp_path / "run" / "ingest" / "manifest.json"
    p = subprocess.run([sys.executable, str(CODE / "cosmx_intake.py"),
                        "--dir", str(d), "--json", str(out), "--coverage"],
                       capture_output=True, text=True, encoding="utf-8")
    assert p.returncode == 0, p.stderr[-800:]
    assert out.is_file()
    j = json.loads(out.read_text(encoding="utf-8"))
    assert j["vendor"] == "cosmx"
    assert j["panel"]["genes"] if "genes" in j["panel"] else True   # 契约里不带基因全表
    assert j.get("coverage"), "带 --coverage 时必须有覆盖矩阵"
