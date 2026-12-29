"""蛋白 panel 读取与质控的口径测试。

蛋白这条线独立于 RNA 主线，但口径一旦写错很难从产物上看出来（比如把同型
对照当成一个 marker 算进构成、或把低于背景的抗体判成「可用」），所以这里
用合成的小样本把三个关键判断钉住：

1. 列分类：抗体 / 同型对照 / 成像通道必须分开；
2. 读取：细胞键按 (fov, cell_ID) 组合，坐标能并进来；
3. 质控：有信号的抗体判 strong、贴背景的判 undetected；逐 FOV 两段分布
   要能报出来。
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cosmx_platform.services import protein


def test_classify_markers_splits_three_kinds() -> None:
    """同型对照与成像通道不能被当成 marker——否则会算进构成统计。"""
    got = protein.classify_markers([
        "CD3", "CD45", "Ms IgG1", "Rb IgG", "Channel-DNA", "Channel-Membrane",
        "Channel-PanCK", "mouse IgG2a", "IgG",
    ])
    assert got["analytes"] == ["CD3", "CD45"]
    assert set(got["isotypes"]) == {"Ms IgG1", "Rb IgG", "mouse IgG2a", "IgG"}
    assert set(got["channels"]) == {"Channel-DNA", "Channel-Membrane",
                                    "Channel-PanCK"}


def _write_bundle(root: Path, n_cells: int = 40, fovs: int = 2,
                  cd3_signal: float = 60.0) -> Path:
    """造一份最小蛋白导出：有信号的 CD3 + 纯背景的 CD19。"""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    rows = []
    per = n_cells // fovs
    for f in range(1, fovs + 1):
        for c in range(1, per + 1):
            rows.append({
                "fov": f, "cell_ID": c,
                "CD3": float(cd3_signal) if c <= 3 else float(rng.uniform(1, 3)),
                # 失败的抗体：整体压在同型对照下面（低于背景），不是同一个分布
                "CD19": float(rng.uniform(0.8, 1.2)),
                "Ms IgG1": float(rng.uniform(1, 5)),
                "Rb IgG": float(rng.uniform(1, 5)),
                "Channel-DNA": float(rng.uniform(400, 600)),
            })
    expr = pd.DataFrame(rows)
    expr.to_csv(root / "S1_proteinExpr_file.csv.gz", index=False,
                compression="gzip")

    meta = expr[["fov", "cell_ID"]].copy()
    meta["cell_id"] = [f"c_{r.fov}_{r.cell_ID}_{r.cell_ID}" for r in meta.itertuples()]
    meta["CenterX_local_px"] = rng.uniform(0, 4000, len(meta)).round(2)
    meta["CenterY_local_px"] = rng.uniform(0, 4000, len(meta)).round(2)
    meta["Area"] = rng.uniform(50, 400, len(meta)).round(1)
    meta.to_csv(root / "S1_metadata_file.csv.gz", index=False,
                compression="gzip")

    pd.DataFrame({"Slide": [1] * fovs,
                  "FOV": list(range(1, fovs + 1)),
                  "X_mm": rng.uniform(0, 6, fovs).round(6),
                  "Y_mm": rng.uniform(0, 6, fovs).round(6)}).to_csv(
        root / "S1_fov_positions_file.csv.gz", index=False, compression="gzip")
    return root


def test_load_bundle_reads_matrix_cells_and_markers(tmp_path: Path) -> None:
    """读进来要有矩阵、细胞坐标、以及三类列的分法。"""
    root = _write_bundle(tmp_path)
    b = protein.load_bundle(root)

    assert b.n_cells == 40
    assert b.n_fov == 2
    assert b.analytes == ["CD3", "CD19"]
    assert set(b.isotypes) == {"Ms IgG1", "Rb IgG"}
    assert b.channels == ["Channel-DNA"]
    # 细胞键按 (fov, cell_ID) 组合：两个 FOV 的 cell_ID 都从 1 开始，不能撞号
    assert b.matrix.index.is_unique
    assert b.matrix.shape == (40, 5)
    assert {"x_local", "y_local"} <= set(b.cells.columns)
    assert b.cells["x_local"].notna().all()


def test_subsample_keeps_fov_column(tmp_path: Path) -> None:
    """按 FOV 抽稀后必须仍然有 fov 列。

    踩过的坑：pandas 3 的 ``groupby(fov).apply(...)`` 会丢掉落分组列，抽完
    之后 cells 里没有 fov，逐 FOV 统计与空间图全部静默失效（不报错）。
    """
    root = _write_bundle(tmp_path / "sample", n_cells=200, fovs=4)
    full = protein.load_bundle(root)
    assert full.n_fov == 4

    sub = protein.load_bundle(root, max_cells=40)
    assert "fov" in sub.cells.columns, "抽稀后 fov 列丢了"
    assert sub.n_cells == 40
    # 均匀抽：每个视野都还在
    assert sub.n_fov == 4
    assert sub.matrix.shape[0] == len(sub.cells)


def test_subsample_keeps_fov_column(tmp_path: Path) -> None:
    """按 FOV 抽稀后必须仍然有 fov 列。

    踩过的坑：pandas 3 的 ``groupby(fov).apply(...)`` 会丢掉落分组列，抽完
    之后 cells 里没有 fov，逐 FOV 统计与空间图全部静默失效（不报错）。
    """
    root = _write_bundle(tmp_path / "sample", n_cells=200, fovs=4)
    full = protein.load_bundle(root)
    assert full.n_fov == 4

    sub = protein.load_bundle(root, max_cells=40)
    assert "fov" in sub.cells.columns, "抽稀后 fov 列丢了"
    assert sub.n_cells == 40
    # 均匀抽：每个视野都还在
    assert sub.n_fov == 4
    assert sub.matrix.shape[0] == len(sub.cells)


def test_load_bundle_without_expression_raises(tmp_path: Path) -> None:
    """没有表达矩阵时要报「这是 RNA 导出/缺文件」，而不是返回空对象。"""
    with pytest.raises(FileNotFoundError):
        protein.load_bundle(tmp_path)


def test_qc_separates_real_signal_from_background(tmp_path: Path) -> None:
    """有亮尾的抗体判 strong；完全贴在背景上的判 undetected（不下死结论）。"""
    root = _write_bundle(tmp_path)
    s = protein.qc(protein.load_bundle(root))

    tiers = {m["marker"]: m["tier"] for m in s["markers"]}
    assert tiers["CD3"] == "strong"
    assert tiers["CD19"] == "undetected"
    assert s["n_usable"] == 1 and s["n_below_background"] == 1
    # 低于背景的抗体必须同时给出「可能是真阴性」的说明，不能直接判死
    assert any("阳性对照" in w for w in s["warnings"])
    # 同型对照的参考值要能追溯
    assert s["background"]["isotype_reference"] > s["background"]["isotype_median"]
    assert s["n_analytes"] == 2 and s["n_isotypes"] == 2 and s["n_channels"] == 1


def test_qc_detects_two_population_fov_signal(tmp_path: Path) -> None:
    """一半视野亮、一半视野暗时必须报两段，而不是只说「有 1 个低视野」。"""
    rng = np.random.default_rng(1)
    rows = []
    for f in range(1, 21):
        bright = f <= 10
        for c in range(1, 11):
            rows.append({
                "fov": f, "cell_ID": c,
                "CD3": float(rng.uniform(40, 60)) if bright else float(rng.uniform(1, 3)),
                "CD19": float(rng.uniform(1, 3)),
                "Ms IgG1": float(rng.uniform(1, 3)),
                "Rb IgG": float(rng.uniform(1, 3)),
            })
    pd.DataFrame(rows).to_csv(tmp_path / "P_proteinExpr_file.csv.gz",
                              index=False, compression="gzip")
    s = protein.qc(protein.load_bundle(tmp_path))

    two = s["fov"]["decay"].get("two_population")
    assert two is not None, "两段分布没有被检出"
    assert two["n_low"] == 10 and two["n_high"] == 10
    assert two["ratio"] > 5
    assert any("两段" in w for w in s["warnings"])


def test_write_outputs_creates_expected_files(tmp_path: Path) -> None:
    """产物文件名是前端与报告取数的契约，改了就会静默空表。"""
    root = _write_bundle(tmp_path / "sample")
    out = tmp_path / "out"
    s = protein.qc(protein.load_bundle(root))
    files = protein.write_outputs(protein.load_bundle(root), s, out)

    assert files["summary"].name == "protein_summary.json"
    assert files["markers"].name == "protein_markers.csv"
    assert files["fov"].name == "protein_fov.csv"
    df = pd.read_csv(files["markers"])
    assert list(df.columns) == ["marker", "median_raw", "p95_raw", "snr",
                               "frac_detected", "tier", "below_background"]
