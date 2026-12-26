"""RNA × 蛋白一致性（联合分析的核心算子）。

统计单位是**细胞**：同一批细胞既有转录本计数、又有抗体强度，于是可以问
「这个抗体的信号，和它对应基因的表达对得上吗」。对不上有两种完全不同的
原因——翻译后调控（真的生物学）或抗体/panel 问题（技术）——靠一致性表能
把可疑的抗体挑出来，而不是把蛋白当成 RNA 的验证真值。

口径

* 逐对（抗体, 基因）算 **Spearman**：两个尺度完全不同（CPM vs 荧光强度），
  秩相关不假设线性、也不用挑归一化方法。
* 同时给 **pseudobulk 级**（按细胞类型取均值后再比）：细胞级受噪声与稀疏
  影响大，类型级回答「这个类型整体上对不对得上」。
* ``verdict`` 只按相关强度分档，**不判断谁对谁错**：蛋白和 RNA 不一致时，
  没有第三方证据谁也不能说哪边是假。

对齐是这里最容易出错的地方：RNA 与蛋白的细胞号常不是同一种写法（数字
``cell_ID`` vs 字符串 ``cell_id``），按列名硬取会静默并出空表。所以沿用
蛋白读取那一套「按实际匹配数选键」的做法，并把匹配率如实返回。
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# 抗体 → 候选基因。只用于「没显式给配对表」时的默认映射；用户可以传自己的。
DEFAULT_MAPS: dict[str, list[str]] = {
    "CD3": ["CD3D", "CD3E"], "CD4": ["CD4"], "CD8": ["CD8A"],
    "CD20": ["MS4A1"], "CD68": ["CD68", "CSF1R"], "CD14": ["CD14", "LYZ"],
    "CD45": ["PTPRC"], "HLA-DR": ["HLA-DRA"], "EpCAM": ["EPCAM", "KRT8"],
    "SMA": ["ACTA2", "TAGLN"], "Vimentin": ["VIM"], "Fibronectin": ["FN1"],
    "CD34": ["CD34"], "CD31": ["PECAM1"], "PD-L1": ["CD274"],
    "FOXP3": ["FOXP3"], "Ki-67": ["MKI67"], "CD11c": ["ITGAX"],
}


@dataclass
class PairedData:
    """蛋白与 RNA 对齐到同一批细胞之后的数据。"""

    protein: pd.DataFrame                    # index=cell_key, columns=抗体
    rna: pd.DataFrame                        # index=cell_key, columns=基因
    labels: pd.Series | None = None          # index=cell_key
    stats: dict[str, Any] = field(default_factory=dict)

    @property
    def n_cells(self) -> int:
        return int(len(self.protein))

    @property
    def antibodies(self) -> list[str]:
        return list(self.protein.columns)

    @property
    def genes(self) -> list[str]:
        return list(self.rna.columns)


def _key_candidates(cells: pd.DataFrame) -> Iterable[pd.Index]:
    """按可能的写法依次给出细胞键候选（fov|id、字符串 id、原样）。"""
    cols = set(cells.columns)
    if "fov" in cols:
        for cand in ("cell_ID", "cell_id", "cell"):
            if cand in cols:
                yield pd.Index(cells["fov"].astype(str) + "|"
                               + cells[cand].astype(str))
    for cand in ("cell_key", "cell", "cell_id", "cell_ID"):
        if cand in cols:
            yield pd.Index(cells[cand].astype(str))


def load_rna_flat(root: str | Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """读一份 RNA 平铺导出（exprMat + metadata），返回 (矩阵, 细胞表)。

    只支持平铺格式：这是合成配对样本与多数 CosMx 客户导出共有的形态。
    h5ad 走 RNA 主线那条路，不在这里重复。
    """
    root = Path(root)
    exprs = [p for p in root.rglob("*") if p.is_file()
             and "exprmat" in p.name.lower()]
    metas = [p for p in root.rglob("*") if p.is_file()
             and "metadata" in p.name.lower()]
    # 拆分样本目录（平台按 FOVindexing 拆出）：exprMat 不复制，按清单回原目录读，
    # 并只保留本样本的 FOV 行，避免把别的样本混进来。
    keep_fovs: set[str] | None = None
    man_p = root / "_fov_subset.json"
    if not exprs and man_p.is_file():
        import json as _json
        try:
            man = _json.loads(man_p.read_text(encoding="utf-8")) or {}
        except (OSError, ValueError):
            man = {}
        pdir = Path(str(man.get("parent_dir") or ""))
        pname = str(man.get("exprmat_file") or "")
        if pname and (pdir / pname).is_file():
            exprs = [pdir / pname]
        elif pdir.is_dir():
            exprs = [p for p in pdir.rglob("*") if p.is_file()
                     and "exprmat" in p.name.lower()]
        keep_fovs = {str(v).strip().removesuffix(".0") for v in (man.get("fovs") or [])}
    if not exprs:
        raise FileNotFoundError(f"没有找到 RNA 表达矩阵（*exprMat*）：{root}")
    df = pd.read_csv(sorted(exprs, key=lambda p: len(p.name))[0],
                     low_memory=False)
    if keep_fovs is not None:
        fc = next((c for c in ("fov", "FOV") if c in df.columns), None)
        if fc is not None:
            norm = df[fc].astype(str).str.strip().str.replace(r"\.0$", "", regex=True)
            df = df[norm.isin(keep_fovs)].reset_index(drop=True)
    key_cols = [c for c in ("fov", "cell_ID", "cell_id", "cell") if c in df.columns]
    if not key_cols:
        raise ValueError(f"RNA 表达矩阵没有细胞键列：{list(df.columns)[:8]}")

    if "fov" in df.columns and ("cell_ID" in df.columns or "cell_id" in df.columns):
        cid = "cell_ID" if "cell_ID" in df.columns else "cell_id"
        keys = pd.Index(df["fov"].astype(str) + "|" + df[cid].astype(str),
                        name="cell_key")
    else:
        keys = pd.Index(df["cell"].astype(str), name="cell_key")
    matrix = df[[c for c in df.columns if c not in key_cols]].copy()
    matrix.index = keys

    cells = pd.DataFrame(index=keys)
    if metas:
        meta = pd.read_csv(sorted(metas, key=lambda p: len(p.name))[0],
                           low_memory=False)
        best = None
        for cand in _key_candidates(meta):
            hit = int(cand.isin(keys).sum())
            if hit and (best is None or hit > best[0]):
                best = (hit, cand)
        if best is not None:
            meta = meta.copy()
            meta.index = best[1]
            for col in ("celltype", "cell_type", "annot", "label", "type",
                        "CenterX_local_px", "CenterY_local_px"):
                if col in meta.columns:
                    cells[col] = meta[col].reindex(cells.index)
    return matrix, cells


def align(bundle, rna_matrix: pd.DataFrame,
          rna_cells: pd.DataFrame | None = None) -> PairedData:
    """把蛋白与 RNA 对齐到同一批细胞。

    优先用 ``(fov, cell_ID)`` 组合键；对不上再依次退回其它写法，并记录
    匹配率——联合分析只有在**同一批细胞**上才有意义，匹配率过低就该报错
    而不是给一份看似正常的表。
    """
    prot = bundle.matrix[bundle.analytes].copy()
    pkey = pd.Index(prot.index.astype(str))
    best = (0, None, None)
    for cand in _key_candidates(
            rna_cells if rna_cells is not None and len(rna_cells.columns) else
            pd.DataFrame({"cell": rna_matrix.index})):
        inter = pkey.intersection(pd.Index(cand.astype(str)))
        if len(inter) > best[0]:
            best = (len(inter), pkey, pd.Index(cand.astype(str)))
    # 直接按 index 相同字符串匹配（最常见的正确情形）
    common = pkey.intersection(pd.Index(rna_matrix.index.astype(str)))
    if len(common) > best[0]:
        best = (len(common), pkey, pd.Index(rna_matrix.index.astype(str)))

    n_match, pk, rk = best
    if n_match == 0:
        raise ValueError(
            "蛋白与 RNA 的细胞号完全对不上：这两份数据不是同一批细胞。"
            "联合分析要求同一次运行（同一套分割），分开跑的两个 run 无法按"
            "细胞配对。")
    p_map = pd.Series(pk, index=pk).groupby(level=0).first()
    r_map = pd.Series(rk, index=rk).groupby(level=0).first()
    shared = pd.Index(p_map.index).intersection(r_map.index)

    # set(shared) 必须提到循环外：写在列表推导里每行都会重建一次集合，
    # 6 万细胞 × 6 万 → 几百秒（实测 290s），提到外面后不到 1 秒
    shared_set = set(shared)
    prot = prot.loc[[i for i in prot.index.astype(str) if i in shared_set]]
    prot.index = pd.Index(prot.index.astype(str))
    rna = rna_matrix.loc[[i for i in rna_matrix.index.astype(str) if i in shared_set]]
    rna.index = pd.Index(rna.index.astype(str))

    labels = None
    if rna_cells is not None and len(rna_cells):
        for col in ("celltype", "cell_type", "annot", "label", "type"):
            if col in rna_cells.columns:
                labels = pd.Series(
                    rna_cells[col].to_numpy(),
                    index=pd.Index(rna_cells.index.astype(str)))
                labels = labels.reindex(prot.index)
                break

    stats = {
        "n_cells_protein": int(len(bundle.cells)),
        "n_cells_rna": int(len(rna_matrix)),
        "n_matched": int(len(shared)),
        # 两个分母都要给：单看「占蛋白侧的比」会把「RNA 侧本来就只导出了一半
        # 细胞」误报成对齐失败。是否可用看覆盖较少的那个的占比。
        "frac_of_protein": round(len(shared) / max(len(bundle.cells), 1), 4),
        "frac_of_rna": round(len(shared) / max(len(rna_matrix), 1), 4),
        "coverage": round(len(shared) / max(min(len(bundle.cells),
                                               len(rna_matrix)), 1), 4),
        "key": "fov|cell_ID",
    }
    if stats["coverage"] < 0.5:
        stats["warning"] = (
            f"细胞覆盖只有 {stats['coverage']:.0%}（蛋白 {len(bundle.cells)} / "
            f"RNA {len(rna_matrix)}，配上 {len(shared)}），大概率不是同一次运行的"
            "导出；联合分析结果不可用。")
        stats["warning_en"] = (
            f"Only {stats['coverage']:.0%} of cells line up (protein "
            f"{len(bundle.cells)} / RNA {len(rna_matrix)}, {len(shared)} matched): "
            "these are most likely not exports from the same run, so joint results "
            "are not usable.")
    return PairedData(protein=prot, rna=rna, labels=labels, stats=stats)


def _verdict(r: float) -> str:
    if r is None or not np.isfinite(r):
        return "unavailable"
    if r <= -0.15:
        return "opposite"
    if r >= 0.5:
        return "strong"
    if r >= 0.3:
        return "moderate"
    if r >= 0.15:
        return "weak"
    return "none"


def concordance(paired: PairedData, pairs: list[tuple[str, str]] | None = None,
                min_cells: int = 30, min_groups: int = 3) -> dict[str, Any]:
    """逐对计算细胞级与 pseudobulk 级相关。

    Args:
        paired: 已对齐的数据。
        pairs: ``[(antibody, gene), …]``；为空时用 ``DEFAULT_MAPS`` 里
            两边都存在的组合。
        min_cells: 少于该细胞数的对直接标 insufficient，不出结论。
        min_groups: pseudobulk 至少需要几种细胞类型才有意义。
    """
    if pairs is None:
        pairs = []
        for ab, genes in DEFAULT_MAPS.items():
            if ab not in paired.protein.columns:
                continue
            for g in genes:
                if g in paired.rna.columns:
                    pairs.append((ab, g))
    pairs = list(dict.fromkeys(pairs))   # 同一对可能从多个来源重复进来
    rows: list[dict[str, Any]] = []
    for ab, gene in pairs:
        if ab not in paired.protein.columns or gene not in paired.rna.columns:
            rows.append({"antibody": ab, "gene": gene, "n_cells": 0,
                         "r_cell": None, "verdict": "missing"})
            continue
        p = pd.to_numeric(paired.protein[ab], errors="coerce")
        r = pd.to_numeric(paired.rna[gene], errors="coerce")
        ok = p.notna() & r.notna()
        n = int(ok.sum())
        if n < min_cells:
            rows.append({"antibody": ab, "gene": gene, "n_cells": n,
                         "r_cell": None, "verdict": "insufficient"})
            continue
        stat = spearmanr(p[ok].to_numpy(), r[ok].to_numpy())
        r_cell = float(stat.statistic)
        row: dict[str, Any] = {
            "antibody": ab, "gene": gene, "n_cells": n,
            "r_cell": round(r_cell, 4),
            "p_cell": float(f"{stat.pvalue:.3g}") if np.isfinite(stat.pvalue) else None,
        }
        # pseudobulk：按细胞类型取均值，回答「类型整体上对不对得上」
        if paired.labels is not None and paired.labels.notna().sum() > 0:
            lab = paired.labels.reindex(paired.protein.index)
            ok2 = lab.notna() & ok
            if lab[ok2].nunique() >= min_groups:
                gp = pd.DataFrame({"lab": lab[ok2], "p": p[ok2], "r": r[ok2]}) \
                    .groupby("lab").mean(numeric_only=True)
                if len(gp) >= min_groups:
                    s2 = spearmanr(gp["p"], gp["r"]).statistic
                    row["r_pseudobulk"] = round(float(s2), 4)
                    row["n_groups"] = int(len(gp))
        row["verdict"] = _verdict(row["r_cell"])
        rows.append(row)

    done = [x for x in rows if x.get("r_cell") is not None]
    counts: dict[str, int] = {}
    for x in done:
        counts[x["verdict"]] = counts.get(x["verdict"], 0) + 1
    rs = np.array([x["r_cell"] for x in done], dtype=float) if done else np.array([])
    return {
        "synthetic": False,
        "n_pairs": len(rows),
        "n_evaluated": len(done),
        "verdict_counts": counts,
        "median_r": round(float(np.median(rs)), 4) if rs.size else None,
        "pairs": rows,
        "alignment": paired.stats,
        "method": "cell-level Spearman + celltype pseudobulk Spearman",
        "caveat": "相关性只说明两个尺度是否同向变化，不判断谁对谁错。"
                  "不一致既可能是翻译后调控，也可能是抗体或 panel 的问题，"
                  "要分开需要同 panel 的阳性对照。",
    }
