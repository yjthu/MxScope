#!/usr/bin/env python3
"""合成一份「RNA + 蛋白」配对样本，用来验证联合分析算子。

为什么需要合成

公开数据里几乎找不到「同片同 run 共检测」的样本（RNA 与蛋白多分两次跑，
分割不同、cell_ID 对不上）。要做联合分析，就只能造一份 **细胞级对齐** 的
配对数据来验证算法本身。

怎么造才不是玩具

1. **蛋白侧用真实数据**：直接读一份真实 CosMx 蛋白导出（强度分布、背景、
   逐 FOV 差异都是真的），不做任何改造；
2. **RNA 侧按抗体映射造基因**，并**预设相关系数**：有强相关（CD3→CD3D、
   CD68→CD68、EpCAM→EPCAM…）、有弱相关、有**故意无关**的诱饵基因、还有
   **故意反相关**的一对，这样「一致性算子」既要能找到真信号，也要能识别
   假信号与反向信号；
3. **细胞键与坐标完全复用蛋白那份**，所以 cell_ID 天然一一对应（= 严格
   对齐 L1），不需要任何配准近似；
4. 同时记录两个相关系数：``target_r``（我们要求的）与 ``achieved_r``（生成
   后在数据里**实测**的）。验证时以 achieved 为准，避免把「抽样噪声导致没
   达到目标」误判成算子算错。

产物（--out 指定的目录下）

    rna/<name>_exprMat_file.csv.gz         RNA 表达（含映射基因 + 诱饵基因）
    rna/<name>_metadata_file.csv.gz       细胞键、坐标、合成细胞类型
    rna/<name>_fov_positions_file.csv.gz  FOV 位置
    pair_truth.json                      映射表 + target/achieved 相关系数

**所有产物都标 synthetic=true**：它们能验证代码，不能当作生物学结论。
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

from cosmx_platform.services import protein  # noqa: E402

# 抗体 → 对应基因 + 目标相关强度。挑的是公认的对应关系：
# 一个抗体给 1–2 个基因，模拟「同一蛋白由多个转录本支撑」的不完美关系。
MAPPING: dict[str, tuple[list[str], float]] = {
    "CD3": (["CD3D", "CD3E"], 0.70),
    "CD8": (["CD8A"], 0.65),
    "CD4": (["CD4"], 0.60),
    "CD20": (["MS4A1"], 0.62),
    "CD68": (["CD68", "CSF1R"], 0.60),
    "CD14": (["CD14", "LYZ"], 0.55),
    "CD11c": (["ITGAX"], 0.40),
    "CD45": (["PTPRC"], 0.58),
    "HLA-DR": (["HLA-DRA"], 0.45),
    "EpCAM": (["EPCAM", "KRT8"], 0.55),
    "SMA": (["ACTA2", "TAGLN"], 0.50),
    "Vimentin": (["VIM"], 0.52),
    "Fibronectin": (["FN1"], 0.45),
    "CD34": (["CD34"], 0.42),
    "PD-L1": (["CD274"], 0.30),
    "FOXP3": (["FOXP3"], 0.35),
    "Ki-67": (["MKI67"], 0.38),
    "CD31": (["PECAM1"], 0.45),
}
# 反相关对照：蛋白越高、RNA 越低。现实里对应「蛋白稳定但转录被抑制」，
# 也正好用来检验算子会不会把负相关当成「一致」。
ANTI = ("Vimentin", "ACTB_NEG", -0.30)
DECOYS = 24   # 与任何抗体都无关的诱饵基因


def _force_corr(rng: np.random.Generator, latent: np.ndarray,
                target: float) -> np.ndarray:
    """把标准正态噪声与潜变量混合成「相关系数约等于 target」的新变量。"""
    t = float(np.clip(target, -0.95, 0.95))
    noise = rng.standard_normal(len(latent))
    return t * latent + np.sqrt(max(1.0 - t * t, 1e-9)) * noise


def build(protein_dir: Path, out: Path, max_cells: int, seed: int) -> Path:
    rng = np.random.default_rng(seed)
    bundle = protein.load_bundle(protein_dir)
    n = len(bundle.cells)
    keep = np.arange(n)
    if max_cells and n > max_cells:
        # 按 FOV 均匀抽，避免整片视野集中在少数 FOV
        idx = (pd.Series(range(n)).groupby(bundle.cells["fov"].to_numpy(),
                                           group_keys=False)
               .apply(lambda g: g.sample(max(1, int(round(
                   max_cells * len(g) / n))), random_state=seed))
               .to_numpy())
        keep = np.sort(idx)
    cells = bundle.cells.iloc[keep].reset_index(drop=True)
    pm = bundle.matrix.iloc[keep]

    name = "SYN_pair_A"
    rna_dir = out / "rna"
    rna_dir.mkdir(parents=True, exist_ok=True)

    genes: dict[str, np.ndarray] = {}
    truth_pairs: list[dict] = []
    used_ab = [a for a in MAPPING if a in pm.columns]

    # 潜变量：该抗体的强度秩（Spearman 是秩相关，所以用秩最容易精确命中目标）
    for ab in used_ab:
        rank = pd.Series(pm[ab].to_numpy(float)).rank(pct=True).to_numpy()
        latent = (rank - rank.mean()) / max(rank.std(), 1e-9)
        ab_genes, target = MAPPING[ab]
        for g in ab_genes:
            latent_g = _force_corr(rng, latent, target)
            expr = np.exp(latent_g * 0.8 + 1.6)   # 单调变换，秩不变
            genes[g] = np.maximum(expr, 0)
            truth_pairs.append({"antibody": ab, "gene": g, "target_r": target})

    # 反相关对照
    ab_anti, gene_anti, r_anti = ANTI
    if ab_anti in pm.columns:
        rank = pd.Series(pm[ab_anti].to_numpy(float)).rank(pct=True).to_numpy()
        latent = (rank - rank.mean()) / max(rank.std(), 1e-9)
        genes[gene_anti] = np.maximum(np.exp(_force_corr(rng, latent, r_anti) * 0.8 + 1.6), 0)
        truth_pairs.append({"antibody": ab_anti, "gene": gene_anti,
                            "target_r": r_anti})

    # 诱饵基因：与所有抗体无关（纯噪声）
    for i in range(DECOYS):
        g = f"DECOY{i:02d}"
        genes[g] = np.maximum(np.exp(rng.standard_normal(len(cells)) * 0.8 + 1.6), 0)

    rna = pd.DataFrame(genes)
    # 细胞级实测相关系数才是验证基准（抽样噪声会让它略偏离 target）
    achieved = {}
    for row in truth_pairs:
        r_obs = spearmanr(pm[row["antibody"]].to_numpy(float),
                          rna[row["gene"]].to_numpy(float)).statistic
        row["achieved_r"] = round(float(r_obs), 6)
        achieved[f"{row['antibody']}|{row['gene']}"] = row["achieved_r"]

    # ---- RNA 侧落盘（复用蛋白的细胞键与坐标）----
    expr_out = pd.DataFrame({
        "fov": cells["fov"].to_numpy(),
        "cell_ID": cells["cell_key"].str.split("|").str[1].to_numpy(),
    })
    for g in rna.columns:
        # 计数化：Spearman 只看秩，四舍五入引入的并列对秩影响很小
        expr_out[g] = np.round(rna[g].to_numpy()).astype(int)
    expr_out.to_csv(rna_dir / f"{name}_exprMat_file.csv.gz", index=False,
                    compression="gzip")

    # 合成细胞类型：用蛋白侧的三个轴定，便于做 pseudobulk 级一致性核对。
    # 统一取 numpy 数组再相加：DataFrame.get 的兜底 Series 与真实列的索引
    # 不是同一套，直接相加会按索引并集对齐、长度翻倍。
    def col(nm: str) -> np.ndarray:
        return pm[nm].to_numpy(float) if nm in pm.columns else np.zeros(len(cells))

    epi = col("EpCAM")
    imm = col("CD68") + col("CD3")
    strm = col("SMA") + col("Vimentin")
    labels = np.select(
        [epi > np.nanmedian(epi),
         imm > np.nanpercentile(imm, 80),
         strm > np.nanpercentile(strm, 80)],
        ["Epithelial", "Myeloid", "Stromal"], default="Other")

    meta_out = pd.DataFrame({
        "fov": cells["fov"].to_numpy(),
        "cell_ID": expr_out["cell_ID"].to_numpy(),
        "cell_id": cells["cell_key"].str.split("|").str[1].to_numpy(),
        "celltype": labels,
        "CenterX_local_px": cells.get("x_local", pd.Series(np.zeros(len(cells)))).to_numpy(),
        "CenterY_local_px": cells.get("y_local", pd.Series(np.zeros(len(cells)))).to_numpy(),
        "Area": cells.get("Area", pd.Series(np.full(len(cells), 200.0))).to_numpy(),
        # 和蛋白元数据同一种写法，便于对齐器在两种键之间都能匹配
        "cell": cells["cell_key"].to_numpy(),
    })
    meta_out.to_csv(rna_dir / f"{name}_metadata_file.csv.gz", index=False,
                    compression="gzip")

    fovs = sorted(cells["fov"].unique())
    pd.DataFrame({"Slide": [1] * len(fovs), "FOV": fovs,
                  "X_mm": np.round(rng.uniform(0, 6, len(fovs)), 6),
                  "Y_mm": np.round(rng.uniform(0, 6, len(fovs)), 6)}).to_csv(
        rna_dir / f"{name}_fov_positions_file.csv.gz", index=False,
        compression="gzip")

    truth = {
        "synthetic": True,
        "note": "合成配对样本：蛋白侧为真实导出，RNA 侧按抗体映射生成并预设相关。"
                "仅用于验证算子，不得当作生物学结论。",
        "protein_source": bundle.source,
        "n_cells": int(len(cells)),
        "n_fov": int(cells["fov"].nunique()),
        "n_genes": int(len(rna.columns)),
        "mapping": {k: v[0] for k, v in MAPPING.items() if k in pm.columns},
        "pairs": truth_pairs,
        "decoy_genes": [f"DECOY{i:02d}" for i in range(DECOYS)],
        "anti_pair": {"antibody": ab_anti, "gene": gene_anti, "target_r": r_anti,
                      "achieved_r": achieved.get(f"{ab_anti}|{gene_anti}")},
        "celltype_counts": {k: int(v) for k, v in
                            pd.Series(labels).value_counts().items()},
        "rna_dir": str(rna_dir),
        "name": name,
    }
    p = out / "pair_truth.json"
    p.write_text(json.dumps(truth, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] cells={len(cells)} fov={truth['n_fov']} genes={truth['n_genes']} "
          f"pairs={len(truth_pairs)} -> {p}", flush=True)
    return p


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--protein-dir", required=True, help="真实蛋白导出目录")
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-cells", type=int, default=20000,
                    help="抽多少细胞做配对样本；0 = 全量")
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()
    build(Path(args.protein_dir), Path(args.out), args.max_cells, args.seed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
