"""参考转移：细类 → 粗谱系映射与粗谱系口径的 share。

回归的是 Phase 0 复现出来的两个「整步为空」的原因：
1. 脑图谱的 `Oligo_4` / `Endo CLDN5 SLC7A5` / `Micro-PVM_2` 与乳腺图谱的
   `LummHR-SCGB` 全部落到 Other，投票 0 票；
2. 上百个细类把单簇概率摊薄到每类几个百分点，按细类 share 永远过不了门槛。
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

CODE = Path(__file__).resolve().parents[2] / "code"


@pytest.fixture(scope="module")
def lt():
    if str(CODE) not in sys.path:
        sys.path.insert(0, str(CODE))
    spec = importlib.util.spec_from_file_location(
        "_labeltransfer_under_test", CODE / "cosmx_labeltransfer.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("label,expected", [
    # 脑图谱（Adult_Human_MTG / PrefrontalCortex）
    ("Oligo_4", "Oligodendrocyte"),
    ("Oligo MOG OPALIN", "Oligodendrocyte"),
    ("OPC_2", "OPC"),
    ("OPC PDGFRA PCDH15", "OPC"),
    ("Astro_3", "Astrocyte"),
    ("Astro GFAP AQP1", "Astrocyte"),
    ("Micro-PVM_2", "Myeloid"),
    ("Micro P2RY12 APBB1IP", "Myeloid"),
    ("Macro F13A1 COLEC12", "Myeloid"),
    ("Endo CLDN5 SLC7A5", "Endothelial"),
    ("L2/3 IT_10", "Neuron"),
    ("L4 IT_2", "Neuron"),
    ("InN SST ADAMTSL1", "Neuron"),
    ("Sst_10", "Neuron"),
    ("Pvalb_3", "Neuron"),
    ("SMC ACTA2 CYP1B1", "SmoothMuscle_Pericyte"),
    ("PC P2RY14 GRM8", "SmoothMuscle_Pericyte"),
    ("VLMC COL1A2 SLC13A3", "Fibroblast"),
    # 乳腺图谱（Cells_Adult_Breast）
    ("LummHR-SCGB", "Epithelial"),
    ("Lumsec-prol", "Epithelial"),
    ("Lymph-valve1", "Endothelial"),
    ("Vas-capillary", "Endothelial"),
    ("Fibro-matrix", "Fibroblast"),
    ("pericytes", "SmoothMuscle_Pericyte"),
    ("plasma_IgA", "Plasma"),
    ("CD8-Tem", "T_NK"),
    ("NK-ILCs", "T_NK"),
    ("b_naive", "B"),
    ("bmem_switched", "B"),
    ("cDC2", "Myeloid"),
    ("mDC", "Myeloid"),
    # Tonsil 图谱（Cells_Human_Tonsil，117 细类）的缩写：NBC/MBC/GCBC、DZ/LZ、
    # T-Eff-Mem/T-Trans-Mem/Tfh/Tfr、PB/PC、Slan-like/aDC；以及两个必须不误伤：
    ("NBC", "B"),
    ("Early GC-commited NBC", "B"),
    ("NBC IFN-activated", "B"),
    ("Proliferative NBC", "B"),
    ("MRC", "B"),
    ("Early MBC", "B"),
    ("csMBC FCRL4/5+", "B"),
    ("DZ early Sphase", "B"),
    ("LZ_DZ transition", "B"),
    ("GC-commited NBC", "B"),
    ("PC committed Light Zone GCBC", "B"),
    ("preGC", "B"),
    ("PB", "Plasma"),
    ("Transitional PB", "Plasma"),
    ("Mature IgA+ PC", "Plasma"),
    ("IgM+ early PC precursor", "Plasma"),
    ("Short lived IgM+ PC", "Plasma"),
    ("T-Eff-Mem", "T_NK"),
    ("T-Trans-Mem", "T_NK"),
    ("T-helper", "T_NK"),
    ("Tfh-LZ-GC", "T_NK"),
    ("Tfr", "T_NK"),
    ("DN", "T_NK"),
    ("Naive", "T_NK"),
    ("preT", "T_NK"),
    ("SCM CD8 T", "T_NK"),
    ("CD16-CD56+ NK", "T_NK"),
    ("MAIT/CD161+TRDV2+ gd T-cells", "T_NK"),
    ("NKp44+ ILC3", "T_NK"),
    ("C1Q Slan-like", "Myeloid"),
    ("aDC2", "Myeloid"),
    ("DC1 mature", "Myeloid"),
    ("IFN1+ PDC", "Myeloid"),
    ("M1 Macrophages", "Myeloid"),
    ("FRC", "Fibroblast"),
    ("FDC", "Fibroblast"),
    ("CD14+CD55+ FDC", "Fibroblast"),
    ("FDCSP epithelium", "Epithelial"),
    ("Crypt", "Epithelial"),
    ("Basal cells", "Epithelial"),
    # 不误伤：浆细胞样 DC 是髓系；裸 PC 沿用脑图谱的 pericyte 约定
    ("Plasmacytoid dendritic cell", "Myeloid"),
    ("PC P2RY14 GRM8", "SmoothMuscle_Pericyte"),
    # 含糊/非谱系落 Other
    ("Cycling", "Other"),
    ("Outer surface", "Other"),
    # 平台自己的谱系名必须映射回自身，否则一致率比的是两个名字
    ("Epithelial", "Epithelial"),
    ("SmoothMuscle_Pericyte", "SmoothMuscle_Pericyte"),
    ("T_NK", "T_NK"),
    ("Cardiomyocyte", "Cardiomyocyte"),
    ("Oligodendrocyte", "Oligodendrocyte"),
    ("Neuron", "Neuron"),
    # 认不出/非谱系：必须落 Other，不能靠子串误伤（unknown 里有 nk）
    ("Unknown", "Other"),
    ("unknown", "Other"),
    ("Unresolved", "Other"),
    ("Proliferating", "Other"),
    ("RB HBA1 HBB", "Other"),
])
def test_coarse_mapping(lt, label, expected) -> None:
    assert lt.coarse(label) == expected


def test_aggregate_is_coarse_majority_vote(lt) -> None:
    """逐细胞投票后按粗谱系数票：两个细类 30%+20% 合成 50% 粗谱系票。"""
    labs = np.array(["Lumsec-major"] * 30 + ["Lumsec-prol"] * 20
                    + ["Fibro-matrix"] * 45 + ["CD8-Tem"] * 5)
    row = lt.aggregate(labs)
    assert row["coarse"] == "Epithelial"
    assert row["label"] == "Lumsec-major"
    assert row["share"] == pytest.approx(0.50)
    assert row["label_share"] == pytest.approx(0.30)
    assert row["second_share"] == pytest.approx(0.45)
    assert row["second_label"] == "Fibro-matrix"


def test_vote_requires_strict_majority(lt) -> None:
    """两张图谱投不同粗谱系时不硬挑一个（按 share 挑会偏向过度自信的模型）。"""
    per_model = {
        "a": {"rows": {"6": {"coarse": "Oligodendrocyte", "share": 0.66,
                             "label": "Oligo_4"}}},
        "b": {"rows": {"6": {"coarse": "Endothelial", "share": 0.37,
                             "label": "Endo CLDN5 SLC7A5"}}},
    }
    v = lt.vote(per_model, "6", "Endothelial", set())
    assert v["consensus"] == ""
    assert v["n_ballots"] == 2
    # 两张一致 → 共识
    per_model["a"]["rows"]["6"]["coarse"] = "Endothelial"
    v2 = lt.vote(per_model, "6", "Endothelial", set())
    assert v2["consensus"] == "Endothelial"
    assert v2["agreement"] == 1.0
    # 单模型 → 自身即共识
    v3 = lt.vote({"b": per_model["b"]}, "6", "Endothelial", set())
    assert v3["consensus"] == "Endothelial"


def test_run_one_loads_installed_model_without_download(lt, monkeypatch, tmp_path) -> None:
    """本机 models 目录已有 pkl：直接加载不走 download_models（远程会报 No models match）。"""
    import types

    # 用假的 models 对象替换模块级 celltypist.models，无需真实模型/CellTypist 推理
    fake_models = types.SimpleNamespace(
        models_path=str(tmp_path),
        download_models=lambda **kw: (_ for _ in ()).throw(AssertionError("不应调用 download_models")),
        Model=types.SimpleNamespace(load=lambda model=None: (_ for _ in ()).throw(RuntimeError("stop-after-load" + str(model)))),
    )
    (tmp_path / "Adult_Human_Kidney.pkl").write_bytes(b"fake")
    monkeypatch.setattr(lt, "models", fake_models)
    # 确认走的是「已安装文件直接加载」路径：抛出的错误里带文件路径而非 download 断言
    try:
        lt.run_one(None, "Adult_Human_Kidney.pkl", [], [])
        assert False, "应抛错"
    except RuntimeError as exc:
        assert "stop-after-load" in str(exc) and "Adult_Human_Kidney.pkl" in str(exc)


def test_dead_transfer_knobs_are_gone() -> None:
    """`transfer.min_overlap` and `transfer.aggregation` were never read.

    base.yaml carried them since 0.2.2 and param validation accepted patches
    for them, while the actual transfer script uses its own overlap skip and
    per-cell coarse-label voting. Keep the config surface equal to what the
    pipeline actually honours so docs/UI cannot promise dead knobs.
    """
    import yaml
    from cosmx_platform.services.param_spec import SECTION_KEYS, validate_param

    base = yaml.safe_load(
        (Path(__file__).resolve().parents[1] / "config" / "base.yaml")
        .read_text(encoding="utf-8"))
    tr = base["transfer"]
    assert "min_overlap" not in tr
    assert "aggregation" not in tr
    assert "min_overlap" not in SECTION_KEYS["transfer"]
    assert "aggregation" not in SECTION_KEYS["transfer"]
    for path in ("transfer.min_overlap", "transfer.aggregation"):
        with pytest.raises(ValueError):
            validate_param(path, 50 if path.endswith("min_overlap") else "cluster_sum_prob")
