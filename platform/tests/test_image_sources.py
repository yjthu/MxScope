"""「图像来源」要把任务自己的目录与同级目录都列出来。

真实导出经常是 csv 在一个目录、原图在同级的 <run>/RawMorphologyImages 里；
只按全局数据根扫一层，用户会以为「我的样本没被识别」，两个依赖图像的模块
（分割结果可视化 / MOSAIK 重分割）就只能放弃。
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))


def test_run_sources_add_sibling_image_dir(tmp_path, monkeypatch) -> None:
    from cosmx_platform.services import images

    root = tmp_path / "raw"
    (root / "csv_only").mkdir(parents=True)
    img_dir = root / "images_only" / "run" / "RawMorphologyImages"
    img_dir.mkdir(parents=True)
    (img_dir / "x_F001_Z004.TIF").write_bytes(b"fake")
    mask_dir = root / "images_only" / "run" / "CellLabels"
    mask_dir.mkdir(parents=True)
    (mask_dir / "CellLabels_F001.tif").write_bytes(b"fake")

    # 不碰真实数据库与扫描：替换 run 查询、数据集扫描、图像集列表
    class _Rec:
        dataset_ids = ["csv_only"]

    monkeypatch.setattr(images, "_scan_datasets", lambda s: [])
    monkeypatch.setattr(images, "list_sets", lambda s=None: [])
    monkeypatch.setattr(
        "cosmx_platform.repositories.sqlite_repo.SqliteRepo.get_run",
        lambda self, run_id: _Rec() if run_id == "r1" else None)
    monkeypatch.setattr(
        "cosmx_platform.workers.worker.build_context",
        lambda rec: {"dataset_path": str(root / "csv_only"), "remote": False})

    out = images.list_sources(run_id="r1")
    paths = [Path(x["path"]).name for x in out]
    assert "images_only" in paths, paths
    entry = next(x for x in out if Path(x["path"]).name == "images_only")
    assert entry["n_images"] == 2          # 原图 + 标签都算「图」
    assert entry["n_masks"] == 1


def test_probe_dir_reports_missing_and_counts(tmp_path, monkeypatch) -> None:
    """选完目录就给出结论：不存在 / 没有 tif / 有几张图。"""
    from cosmx_platform.services import images

    monkeypatch.setattr(images, "is_remote", lambda s=None: False)
    miss = images.probe_dir(str(tmp_path / "nope"))
    assert miss["exists"] is False and miss["error"] == "目录不存在"

    empty = tmp_path / "empty"
    empty.mkdir()
    got = images.probe_dir(str(empty))
    assert got["exists"] is True and got["n_images"] == 0

    good = tmp_path / "imgs"
    (good / "run" / "RawMorphologyImages").mkdir(parents=True)
    (good / "run" / "RawMorphologyImages" / "x_F001_Z004.TIF").write_bytes(b"x")
    (good / "run" / "CellLabels").mkdir(parents=True)
    (good / "run" / "CellLabels" / "CellLabels_F001.tif").write_bytes(b"x")
    (good / "run" / "CompartmentLabels").mkdir(parents=True)
    (good / "run" / "CompartmentLabels" / "CompartmentLabels_F001.tif").write_bytes(b"x")
    hit = images.probe_dir(str(good))
    assert hit["n_images"] == 2 and hit["n_masks"] == 1   # 分区图不计数


def test_probe_dir_reports_missing_and_counts(tmp_path, monkeypatch) -> None:
    """选完目录就给出结论：不存在 / 没有 tif / 有几张图。"""
    from cosmx_platform.services import images

    monkeypatch.setattr(images, "is_remote", lambda s=None: False)
    miss = images.probe_dir(str(tmp_path / "nope"))
    assert miss["exists"] is False and miss["error"] == "目录不存在"

    empty = tmp_path / "empty"
    empty.mkdir()
    got = images.probe_dir(str(empty))
    assert got["exists"] is True and got["n_images"] == 0

    good = tmp_path / "imgs"
    (good / "run" / "RawMorphologyImages").mkdir(parents=True)
    (good / "run" / "RawMorphologyImages" / "x_F001_Z004.TIF").write_bytes(b"x")
    (good / "run" / "CellLabels").mkdir(parents=True)
    (good / "run" / "CellLabels" / "CellLabels_F001.tif").write_bytes(b"x")
    (good / "run" / "CompartmentLabels").mkdir(parents=True)
    (good / "run" / "CompartmentLabels" / "CompartmentLabels_F001.tif").write_bytes(b"x")
    hit = images.probe_dir(str(good))
    assert hit["n_images"] == 2 and hit["n_masks"] == 1   # 分区图不计数
