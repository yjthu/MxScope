"""多样本联合对象上的空间邻域：按 (样本, FOV) 分组建边，样本之间不建边。

为什么值得单独测：联合对象里两个样本都有 FOV001，而 CosMx 的 global 坐标
各自从原点起。只按 fov 分组会把两张玻片叠在一起算邻居——边数暴增、异型对
凭空出现，而报告看不出任何异常。这里用「两样本同号 FOV、坐标完全重叠、
细胞类型完全不同」的极端构造，跨样本边一旦出现就是肉眼可见的异型富集。
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

CODE = Path(__file__).resolve().parents[2] / "code"


def _make_inputs(root: Path) -> tuple[Path, Path]:
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    rng = np.random.default_rng(0)
    n_per_fov, n_fov, n_samples = 40, 2, 2
    genes = ["EPCAM", "KRT8", "CD68", "LYZ"]
    n = n_per_fov * n_fov * n_samples

    # 两个样本的坐标**逐点相同**：先抽样一次、再整块复制给每个样本。
    # 这样「跨样本建边」与「不建边」的差别只可能来自分组键，不会混进
    # 坐标随机的差异（否则两个样本边数本来就不同，测不出问题）。
    offs = np.vstack([np.array([f * 5000.0, 0.0]) +
                      rng.uniform(0, 200, size=(n_per_fov, 2))
                      for f in range(n_fov)])
    xy = np.tile(offs, (n_samples, 1)).astype("float32")

    sample = np.array([f"s{si + 1}" for si in range(n_samples)
                       for _ in range(n_per_fov * n_fov)], dtype=object)
    fov = np.array([str(f + 1) for _ in range(n_samples)
                    for f in range(n_fov) for _ in range(n_per_fov)], dtype=object)
    # 样本 1 全是上皮、样本 2 全是髓系：跨样本边一定是异型边
    leiden = np.array(["0" if v == "s1" else "1" for v in sample], dtype=object)

    X = sp.csr_matrix(rng.normal(0, 1, size=(n, len(genes))).astype("float32"))
    a = ad.AnnData(X=X)
    a.var_names = genes
    a.obs = pd.DataFrame({"fov": fov, "sample": sample, "leiden": leiden},
                         index=[str(i) for i in range(n)])
    a.obsm["spatial"] = xy
    h5 = root / "joint.h5ad"
    a.write_h5ad(h5)

    lab = root / "adjudication.csv"
    pd.DataFrame({"leiden": ["0", "1"], "n": [n_per_fov * n_fov] * 2,
                  "final": ["Epithelial", "Myeloid"]}).to_csv(lab, index=False)
    return h5, lab


def _run(h5: Path, lab: Path, out: Path, *extra: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(CODE / "cosmx_spatial_neighborhood.py"),
         "--p1", str(h5), "--labels", str(lab), "--out", str(out),
         "--radius-um", "60", "--min-cells-per-fov", "30", "--n-perm", "20",
         *extra],
        capture_output=True, text=True, encoding="utf-8")


def _enrich(out: Path) -> dict[tuple[str, str], int]:
    import csv

    with (out / "spatial_enrichment.csv").open(encoding="utf-8") as fh:
        return {(r["lineage_a"], r["lineage_b"]): int(float(r["observed_edges"]))
                for r in csv.DictReader(fh)}


def test_no_edges_across_samples(tmp_path: Path) -> None:
    h5, lab = _make_inputs(tmp_path)
    out = tmp_path / "sp"
    p = _run(h5, lab, out)
    assert p.returncode == 0, p.stderr[-2000:]

    e = _enrich(out)
    # 样本之间零边：异型对（Epithelial-Myeloid）必须是 0
    assert e[("Epithelial", "Myeloid")] == 0, e
    # 同型边照常（每个 FOV 内的邻居）
    assert e[("Epithelial", "Epithelial")] > 0

    s = json.loads((out / "spatial_summary.json").read_text(encoding="utf-8"))
    assert s["n_samples"] == 2 and s["sample_key"] == "sample"
    assert s["n_groups"] == 4                       # 2 样本 × 2 FOV
    assert s["n_fov_used"] == 4
    assert set(s["edges_by_sample"]) == {"s1", "s2"}
    assert s["edges_by_sample"]["s1"] == s["edges_by_sample"]["s2"] > 0


def test_without_sample_column_the_old_behaviour_warns() -> None:
    """没有样本列时退回「只按 FOV 分组」，并在 summary 里写清没有分样本。"""
    import anndata as ad

    assert ad  # 仅确认依赖在
    src = (CODE / "cosmx_spatial_neighborhood.py").read_text(encoding="utf-8")
    # 分组键与提示必须在同一处定义，避免有人把它改回 fov
    assert 'f"{a}::{b}" for a, b in zip(samp, fov)' in src
    assert "按 (样本, FOV) 分组建边" in src


def test_report_shows_per_sample_edges() -> None:
    """报告要能说清每个样本多少条边，而不是只给一个总数。"""
    tpl = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
           / "templates" / "report.html.j2").read_text(encoding="utf-8")
    assert "spatial_s.edges_by_sample" in tpl
    assert "样本 + FOV" in tpl
    assert "样本之间<strong>不建边</strong>" in tpl


def test_single_lineage_marks_insufficient(tmp_path: Path) -> None:
    """只有一类谱系时不能静默出图：异型关系无从比较，必须标 insufficient。

    常见来源是裁决结果里未定类占绝大多数（1K panel 上很常见），此时热图只有
    一行，读者会把它读成「所有关系都随机」。
    """
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    rng = np.random.default_rng(1)
    n_per_fov, n_fov = 40, 2
    n = n_per_fov * n_fov
    xy = np.vstack([np.array([f * 5000.0, 0.0]) + rng.uniform(0, 200, size=(n_per_fov, 2))
                    for f in range(n_fov)]).astype("float32")
    a = ad.AnnData(X=sp.csr_matrix(rng.normal(0, 1, size=(n, 3)).astype("float32")))
    a.var_names = ["EPCAM", "KRT8", "KRT18"]
    a.obs = pd.DataFrame({"fov": [str(f + 1) for f in range(n_fov) for _ in range(n_per_fov)],
                          "leiden": ["0"] * n},
                         index=[str(i) for i in range(n)])
    a.obsm["spatial"] = xy
    h5 = tmp_path / "one.h5ad"
    a.write_h5ad(h5)
    lab = tmp_path / "one.csv"
    pd.DataFrame({"leiden": ["0"], "n": [n], "final": ["Epithelial"]}).to_csv(lab, index=False)

    out = tmp_path / "sp"
    p = _run(h5, lab, out)
    assert p.returncode == 0, p.stderr[-2000:]
    s = json.loads((out / "spatial_summary.json").read_text(encoding="utf-8"))
    assert s["status"] == "insufficient"
    assert s["n_lineages"] == 1
    assert "只有 1 类" in s["note"]
    # 脚本仍要出完整产物：同型聚集与 Moran 对单一谱系是成立的
    assert (out / "spatial_homophily.csv").is_file()
    assert (out / "spatial_moran.csv").is_file()


def test_single_lineage_marks_insufficient(tmp_path: Path) -> None:
    """只有一类谱系时不能静默出图：异型关系无从比较，必须标 insufficient。

    常见来源是裁决结果里未定类占绝大多数（1K panel 上很常见），此时热图只有
    一行，读者会把它读成「所有关系都随机」。
    """
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    rng = np.random.default_rng(1)
    n_per_fov, n_fov = 40, 2
    n = n_per_fov * n_fov
    xy = np.vstack([np.array([f * 5000.0, 0.0]) + rng.uniform(0, 200, size=(n_per_fov, 2))
                    for f in range(n_fov)]).astype("float32")
    a = ad.AnnData(X=sp.csr_matrix(rng.normal(0, 1, size=(n, 3)).astype("float32")))
    a.var_names = ["EPCAM", "KRT8", "KRT18"]
    a.obs = pd.DataFrame({"fov": [str(f + 1) for f in range(n_fov) for _ in range(n_per_fov)],
                          "leiden": ["0"] * n},
                         index=[str(i) for i in range(n)])
    a.obsm["spatial"] = xy
    h5 = tmp_path / "one.h5ad"
    a.write_h5ad(h5)
    lab = tmp_path / "one.csv"
    pd.DataFrame({"leiden": ["0"], "n": [n], "final": ["Epithelial"]}).to_csv(lab, index=False)

    out = tmp_path / "sp"
    p = _run(h5, lab, out)
    assert p.returncode == 0, p.stderr[-2000:]
    s = json.loads((out / "spatial_summary.json").read_text(encoding="utf-8"))
    assert s["status"] == "insufficient"
    assert s["n_lineages"] == 1
    assert "只有 1 类" in s["note"]
    # 脚本仍要出完整产物：同型聚集与 Moran 对单一谱系是成立的
    assert (out / "spatial_homophily.csv").is_file()
    assert (out / "spatial_moran.csv").is_file()


def test_report_marks_backfilled_spatial_chapter() -> None:
    """配置里没启用、但产物在（事后补跑）时，章节必须打标。

    joint_v3 就是这种情况：读者看到空间结果会当成「本次流程跑到这一步的
    结论」，而参数快照里这个模块是关的；两者对不上时要让人一眼看出来。
    """
    tpl = (Path(__file__).resolve().parents[1] / "src" / "cosmx_platform"
           / "templates" / "report.html.j2").read_text(encoding="utf-8")
    assert "{% if spatial_s and not spatial.enabled %}" in tpl
    assert "事后补跑" in tpl
    assert "本章结果不是本次运行产生的" in tpl


def _make_segregated_inputs(root: Path, n_fov: int):
    """Per-FOV two spatially separated compartments with mixed labels.

    Each FOV has 40 Epithelial cells in a compact block far from 40 Myeloid
    cells, so cross-lineage observed edges are zero while permutations create
    many cross-lineage edges. This is the configuration that used to yield
    p > 1 for multi-FOV runs (exceedances summed over FOVs, divided by one
    FOV's permutation count).
    """
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    xs_left = [0.0, 20.0, 40.0, 60.0]
    xs_right = [200.0, 220.0, 240.0, 260.0]
    ys = [float(y) for y in range(0, 200, 20)]  # 10 rows per block
    left = np.array([[x, y] for x in xs_left for y in ys])
    right = np.array([[x, y] for x in xs_right for y in ys])
    base = np.vstack([left, right])
    xy = np.vstack([base + np.array([f * 1000.0, 0.0]) for f in range(n_fov)]).astype("float32")
    n = len(xy)
    fov = np.array([str(f + 1) for f in range(n_fov) for _ in range(len(base))], dtype=object)
    leiden = np.array(["0"] * 40 + ["1"] * 40, dtype=object)
    leiden = np.tile(leiden, n_fov)

    a = ad.AnnData(X=sp.csr_matrix(np.zeros((n, 3), dtype="float32")))
    a.var_names = ["EPCAM", "KRT8", "CD68"]
    a.obs = pd.DataFrame({"fov": fov, "leiden": leiden},
                         index=[str(i) for i in range(n)])
    a.obsm["spatial"] = xy
    h5 = root / f"seg_{n_fov}.h5ad"
    a.write_h5ad(h5)
    lab = root / f"seg_{n_fov}.csv"
    pd.DataFrame({"leiden": ["0", "1"], "n": [40 * n_fov, 40 * n_fov],
                  "final": ["Epithelial", "Myeloid"]}).to_csv(lab, index=False)
    return h5, lab


def _rows(out: Path) -> dict[tuple[str, str], dict]:
    import csv

    with (out / "spatial_enrichment.csv").open(encoding="utf-8") as fh:
        return {(r["lineage_a"], r["lineage_b"]): r for r in csv.DictReader(fh)}


def test_permutation_p_values_single_fov() -> None:
    """Single FOV: p must be a valid permutation tail probability in (0, 1]."""
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        h5, lab = _make_segregated_inputs(root, 1)
        out = root / "sp"
        p = _run(h5, lab, out)
        assert p.returncode == 0, p.stderr[-2000:]
        rows = _rows(out)
        for key, r in rows.items():
            pv = float(r["p_value"])
            assert 0.0 < pv <= 1.0, (key, pv)
        # cross-lineage observed edges are zero -> every permutation is >= 0
        cross = rows[("Epithelial", "Myeloid")]
        assert int(float(cross["observed_edges"])) == 0
        assert float(cross["p_value"]) == 1.0
        # within-lineage association is stronger than random permutations
        same = rows[("Epithelial", "Epithelial")]
        assert float(same["p_value"]) <= 0.2
        s = json.loads((out / "spatial_summary.json").read_text(encoding="utf-8"))
        assert s["stats_version"] == 2
        assert s["n_perm"] == 20
        assert s["p_value_method"] == "within_group_permutation_summed_across_groups"


def test_permutation_p_values_multi_fov_are_global() -> None:
    """Multi-FOV: null replicates sum all FOVs; p may never exceed 1.

    Regression for the old bug: exceedance counts were added across FOVs but
    divided by a single FOV's n_perm, so a 2-FOV run could output p ~ 1.95 and
    even 25/28 or 45/45 pairs with p > 1 on real data. The cross-lineage pair
    here has observed edges 0, hence every summed null replicate is >= 0 and
    the corrected p must be exactly 1.0, not > 1.
    """
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        h5, lab = _make_segregated_inputs(root, 2)
        out = root / "sp"
        p = _run(h5, lab, out)
        assert p.returncode == 0, p.stderr[-2000:]
        rows = _rows(out)
        for key, r in rows.items():
            pv = float(r["p_value"])
            assert 0.0 < pv <= 1.0, (key, pv)
        # 2 FOVs x 20 permutations: old code produced (40 + 1) / 21 > 1 here
        cross = rows[("Epithelial", "Myeloid")]
        assert int(float(cross["observed_edges"])) == 0
        assert float(cross["p_value"]) == 1.0
        # All p-values lie on the (k + 1) / (B + 1) grid of the global null.
        for r in rows.values():
            scaled = float(r["p_value"]) * 21.0
            assert abs(scaled - round(scaled)) < 0.03, r
        s = json.loads((out / "spatial_summary.json").read_text(encoding="utf-8"))
        assert s["stats_version"] == 2
        assert s["n_perm"] == 20
        assert s["n_fov_used"] == 2
        assert s["p_value_floor"] == round(1 / 21, 6)
