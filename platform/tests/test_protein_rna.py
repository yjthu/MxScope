"""RNA × 蛋白一致性算子的口径测试。

核心断言只有一句：**在合成配对数据上，算子算出的相关系数必须等于预设真值**。
这是「联合分析」唯一能被验证的部分——真实数据里没有 ground truth，谁对谁错
无从判断。顺带钉住三件容易出错的事：对齐覆盖率的分母、缺配对的降级、
以及「不一致」不该被说成「谁错了」。
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cosmx_platform.services import protein, protein_rna


def _protein_dir(root: Path, n: int = 300, with_iso: bool = True) -> Path:
    rng = np.random.default_rng(0)
    root.mkdir(parents=True, exist_ok=True)
    rows = []
    for i in range(n):
        row = {
            "fov": 1 + i // 100,
            "cell_ID": 1 + i % 100,
            # 两个抗体：一个有连续梯度（可植入相关），一个是噪声
            "CD3": float(rng.lognormal(2.4, 0.7)),
            "CD68": float(rng.lognormal(2.2, 0.6)),
        }
        if with_iso:
            row["Ms IgG1"] = float(rng.uniform(1, 5))
            row["Rb IgG"] = float(rng.uniform(1, 5))
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(root / "S_proteinExpr_file.csv.gz", index=False, compression="gzip")
    meta = df[["fov", "cell_ID"]].copy()
    meta["CenterX_local_px"] = rng.uniform(0, 4000, n).round(2)
    meta["CenterY_local_px"] = rng.uniform(0, 4000, n).round(2)
    meta["cell_id"] = [f"c_{r.fov}_{r.cell_ID}_1" for r in meta.itertuples()]
    meta.to_csv(root / "S_metadata_file.csv.gz", index=False, compression="gzip")
    return root


def _rna_dir(root: Path, protein_dir: Path, n: int = 300) -> Path:
    """按蛋白的细胞键造 RNA：CD3D 与 CD3 强相关，DECOY 无关。"""
    root.mkdir(parents=True, exist_ok=True)
    p = pd.read_csv(protein_dir / "S_proteinExpr_file.csv.gz")
    rng = np.random.default_rng(1)
    rank = pd.Series(p["CD3"]).rank(pct=True).to_numpy()
    latent = (rank - rank.mean()) / rank.std()
    target = 0.8
    gene = target * latent + np.sqrt(1 - target ** 2) * rng.standard_normal(n)
    expr = pd.DataFrame({
        "fov": p["fov"], "cell_ID": p["cell_ID"],
        "CD3D": np.round(np.exp(gene * 0.8 + 1.5)).astype(int),
        "DECOY": np.round(np.exp(rng.standard_normal(n) * 0.8 + 1.5)).astype(int),
        # CD68 与 CD68 蛋白无关（模拟「蛋白在、转录不在」）
        "CD68": np.round(np.exp(rng.standard_normal(n) * 0.8 + 1.5)).astype(int),
    })
    expr.to_csv(root / "R_exprMat_file.csv.gz", index=False, compression="gzip")
    meta = expr[["fov", "cell_ID"]].copy()
    meta["celltype"] = np.where(p["CD3"].to_numpy() > np.median(p["CD3"].to_numpy()),
                                "Myeloid", "Epithelial")
    meta["cell_id"] = [f"c_{f}_{c}_1" for f, c in zip(meta["fov"], meta["cell_ID"])]
    meta.to_csv(root / "R_metadata_file.csv.gz", index=False, compression="gzip")
    return root


def test_verdict_buckets() -> None:
    assert protein_rna._verdict(0.72) == "strong"
    assert protein_rna._verdict(0.38) == "moderate"
    assert protein_rna._verdict(0.2) == "weak"
    assert protein_rna._verdict(0.05) == "none"
    assert protein_rna._verdict(-0.3) == "opposite"
    assert protein_rna._verdict(float("nan")) == "unavailable"


def test_load_rna_flat_and_align(tmp_path: Path) -> None:
    """两个写入法（数字 cell_ID / 字符串 cell_id）都要能配上。"""
    pdir = _protein_dir(tmp_path / "p")
    rdir = _rna_dir(tmp_path / "r", pdir)
    bundle = protein.load_bundle(pdir)
    mat, cells = protein_rna.load_rna_flat(rdir)
    assert mat.shape[0] == 300 and "CD3D" in mat.columns
    assert "celltype" in cells.columns

    paired = protein_rna.align(bundle, mat, cells)
    assert paired.n_cells == 300
    assert paired.stats["coverage"] == 1.0
    assert paired.labels is not None and paired.labels.notna().all()


def test_align_reports_low_coverage_not_silent(tmp_path: Path) -> None:
    """只导出一部分细胞时，覆盖率分母要取较小的一侧，并给出比例。"""
    pdir = _protein_dir(tmp_path / "p", n=300)
    rdir = _rna_dir(tmp_path / "r", pdir, n=300)
    bundle = protein.load_bundle(pdir)
    mat, cells = protein_rna.load_rna_flat(rdir)
    sub = mat.iloc[:120]
    paired = protein_rna.align(bundle, sub, None)
    assert paired.n_cells == 120
    # 蛋白侧 300、RNA 侧 120 → 占蛋白 0.4，但覆盖率是 1（较小一侧被全覆盖）
    assert paired.stats["frac_of_protein"] == pytest.approx(0.4)
    assert paired.stats["coverage"] == 1.0
    assert "warning" not in paired.stats


def test_align_rejects_disjoint_cells(tmp_path: Path) -> None:
    """细胞号完全对不上时必须报错——两份不同 run 的数据不能凑成一份。"""
    pdir = _protein_dir(tmp_path / "p", n=60)
    bundle = protein.load_bundle(pdir)
    other = pd.DataFrame(
        {"CD3D": np.arange(60, dtype=float)},
        index=pd.Index([f"9|{i}" for i in range(60)]))
    with pytest.raises(ValueError, match="对不上"):
        protein_rna.align(bundle, other)


def test_concordance_recovers_planted_correlation(tmp_path: Path) -> None:
    """核心断言：植入 r=0.8 必须被算出来；诱饵要接近 0，反向要判 opposite。"""
    pdir = _protein_dir(tmp_path / "p")
    rdir = _rna_dir(tmp_path / "r", pdir)
    bundle = protein.load_bundle(pdir)
    mat, cells = protein_rna.load_rna_flat(rdir)
    paired = protein_rna.align(bundle, mat, cells)

    out = protein_rna.concordance(
        paired, [("CD3", "CD3D"), ("CD3", "DECOY"), ("CD68", "CD68")])
    got = {(r["antibody"], r["gene"]): r for r in out["pairs"]}

    assert got[("CD3", "CD3D")]["r_cell"] == pytest.approx(0.8, abs=0.05)
    assert got[("CD3", "CD3D")]["verdict"] == "strong"
    assert abs(got[("CD3", "DECOY")]["r_cell"]) < 0.15
    assert got[("CD3", "DECOY")]["verdict"] in ("none", "weak")
    # CD68 基因与 CD68 蛋白无关 → 不能因为名字一样就判「一致」
    assert got[("CD68", "CD68")]["verdict"] in ("none", "weak", "weak")
    assert out["n_evaluated"] == 3

    # pseudobulk 级也要给出（两种细胞类型 → 不足以算，如实标掉）
    assert "r_pseudobulk" not in got[("CD3", "CD3D")] or \
        got[("CD3", "CD3D")].get("n_groups", 0) >= 3


def test_concordance_marks_missing_and_insufficient(tmp_path: Path) -> None:
    """缺列 / 细胞太少时降级成 missing / insufficient，不能给一个假的 r。"""
    pdir = _protein_dir(tmp_path / "p", n=40)
    rdir = _rna_dir(tmp_path / "r", pdir, n=40)
    bundle = protein.load_bundle(pdir)
    mat, cells = protein_rna.load_rna_flat(rdir)
    paired = protein_rna.align(bundle, mat, cells)

    out = protein_rna.concordance(
        paired, [("NOSUCH", "CD3D"), ("CD3", "NOSUCH"), ("CD3", "CD3D")],
        min_cells=1000)
    got = {(r["antibody"], r["gene"]): r for r in out["pairs"]}
    assert got[("NOSUCH", "CD3D")]["verdict"] == "missing"
    assert got[("CD3", "NOSUCH")]["verdict"] == "missing"
    assert got[("CD3", "CD3D")]["verdict"] == "insufficient"
    assert out["n_evaluated"] == 0
    assert "不判断谁对谁错" in out["caveat"]
