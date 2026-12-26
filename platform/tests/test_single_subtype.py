"""单侧亚型判定：某父谱系只有一种亚型可测时，别把整步丢掉。

真实背景（1K 肾脏 panel，audit_rna）：10 个肾脏亚型里只有 ccRCC_tumor 凑得出
2 个 marker。旧的「至少 2 个亚型才细分」规则会让 ccRCC 一起被丢掉——而「哪簇
上皮是肿瘤」正是这份片子要回答的问题。这条测试钉住三点：能命名、关闭开关后
完全回到旧行为、产物字段可供报告引用。
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

CODE = Path(__file__).resolve().parents[2] / "code"


def _make_h5ad(path: Path) -> Path:
    """三个簇：0 = 上皮 + 肿瘤 marker，1 = 上皮，2 = 髓系。"""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    genes = ["EPCAM", "KRT8", "CDH1", "LYZ", "CD68", "CD74",
             "NDUFA4L2", "VEGFA", "HIF1A", "ACTB", "GAPDH"]
    n_per = 40
    n = n_per * 3
    X = np.full((n, len(genes)), 5.0, dtype="float32")   # 已 log 归一化的底噪
    gi = {g: i for i, g in enumerate(genes)}
    # 上皮两簇
    for r in (0, 1):
        sl = slice(r * n_per, (r + 1) * n_per)
        X[sl, gi["EPCAM"]] = 90.0
        X[sl, gi["KRT8"]] = 70.0
        X[sl, gi["CDH1"]] = 60.0
    # 簇 0 额外带肿瘤 marker（ccRCC）
    X[0:n_per, gi["NDUFA4L2"]] = 120.0
    X[0:n_per, gi["VEGFA"]] = 100.0
    X[0:n_per, gi["HIF1A"]] = 80.0
    # 髓系簇
    sl2 = slice(2 * n_per, 3 * n_per)
    X[sl2, gi["LYZ"]] = 110.0
    X[sl2, gi["CD68"]] = 90.0
    X[sl2, gi["CD74"]] = 80.0

    a = ad.AnnData(X=sp.csr_matrix(X))
    a.var_names = genes
    a.obs = pd.DataFrame({"leiden": [str(i // n_per) for i in range(n)],
                          "cell_ID": [str(i) for i in range(n)]},
                         index=[str(i) for i in range(n)])
    # 注释阶段的图要 UMAP：给一个假的两维嵌入（三簇分得开即可）
    a.obsm["X_umap"] = np.array(
        [[i // n_per * 6.0 + (i % 10) * 0.1, (i // 10) % 4 * 0.7 + 2.0 * (i // n_per)]
         for i in range(n)], dtype="float32")
    a.write_h5ad(path)
    return path


def _run(out: Path, *extra: str) -> subprocess.CompletedProcess:
    args = [sys.executable, str(CODE / "cosmx_annotate.py"),
            "--in", str(out.parent / "in.h5ad"), "--out", str(out),
            "--tissue", "kidney", "--species", "human",
            "--types", "Epithelial,Myeloid", "--min-margin", "0.25",
            *extra]
    return subprocess.run(args, capture_output=True, text=True, encoding="utf-8")


def test_single_measurable_subtype_is_named(tmp_path: Path) -> None:
    h5 = _make_h5ad(tmp_path / "in.h5ad")
    out = tmp_path / "annot"
    p = _run(out, "--single-subtype-z", "0.5")
    assert p.returncode == 0, p.stderr[-2000:]
    j = json.loads((out / "annotation_summary.json").read_text(encoding="utf-8"))
    single = j["subtype"].get("single_candidate") or {}
    assert "Epithelial" in single
    node = single["Epithelial"]
    assert node["subtype"] == "ccRCC_tumor"
    # 带肿瘤 marker 的簇被命名，另一簇上皮保持「父谱系_unspecified」
    counts = j["subtype"]["counts"]
    assert counts.get("ccRCC_tumor") == 40
    assert counts.get("Epithelial_unspecified") == 40
    assert node["assigned"] == ["0"]


def test_disabling_the_rule_restores_old_behaviour(tmp_path: Path) -> None:
    """阈值设很大 = 关闭：亚型一个都不命名，与旧版逐位一致。"""
    h5 = _make_h5ad(tmp_path / "in.h5ad")
    out = tmp_path / "annot_off"
    p = _run(out, "--single-subtype-z", "99")
    assert p.returncode == 0, p.stderr[-2000:]
    j = json.loads((out / "annotation_summary.json").read_text(encoding="utf-8"))
    counts = j["subtype"]["counts"]
    assert "ccRCC_tumor" not in counts
    assert counts.get("Epithelial_unspecified") == 80
    # 谱系结论不受影响：亚型判定只在父谱系内部做细分
    assert j["counts"].get("Epithelial") == 80


def test_margin_sweep_reports_sensitivity(tmp_path: Path) -> None:
    """阈值敏感度按**细胞数**加权，不能数簇。

    数簇会把「23% 的细胞换了结论」写成「1 个簇变了」，量级差两个数量级；
    真实数据（1K 肾脏）里 0.20→0.25 之间上皮占比从 48% 掉到 24.8%。
    """
    h5 = _make_h5ad(tmp_path / "in.h5ad")
    out = tmp_path / "annot_sweep"
    p = _run(out, "--single-subtype-z", "0.5", "--margin-sweep", "0.15,0.25,5")
    assert p.returncode == 0, p.stderr[-2000:]
    j = json.loads((out / "annotation_summary.json").read_text(encoding="utf-8"))
    sw = j.get("margin_sweep") or {}
    assert sw.get("margins") == ["0.15", "0.25", "5"]
    assert sw.get("current") == 0.25
    # 三个簇各 40 个细胞：占比只能是 33.3/66.7/0 这类，不可能是 1/3 这种簇计数
    pct = sw["pct_by_type"]
    total = sum(next(iter(v.values())) for v in pct.values())
    assert abs(total - 100.0) < 0.5, pct
    # 5.0 的阈值在本数据上必然把所有簇判成未定类（簇级 z 分数到不了 5）
    assert pct["Unresolved"]["5"] == 100.0
    assert (out / "margin_sweep.csv").is_file()


def test_margin_sweep_can_be_switched_off(tmp_path: Path) -> None:
    h5 = _make_h5ad(tmp_path / "in.h5ad")
    out = tmp_path / "annot_nosweep"
    p = _run(out, "--margin-sweep", "")
    assert p.returncode == 0, p.stderr[-2000:]
    j = json.loads((out / "annotation_summary.json").read_text(encoding="utf-8"))
    assert (j.get("margin_sweep") or {}) == {}
    assert not (out / "margin_sweep.csv").exists()
