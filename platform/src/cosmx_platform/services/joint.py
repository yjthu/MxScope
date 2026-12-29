"""RNA × 蛋白联合分析：只读已有结果，不重跑任何流程。

两个模式（由细胞对齐结果决定，不靠用户选择）

* **配对（paired）**：两边细胞号对得上（同一次分割）。可以做细胞级相关、
  分型混淆矩阵、marker 检出率对照。
* **近似（approximate）**：两边不是同一批细胞（不同切片/不同分割）。只保留
  分布层面的比较（构成对比、按类型的 pseudobulk），任何「逐细胞对应」的
  数字都不给——那种数看着像结论，其实是伪相关。

门槛沿用 ``protein_rna.align`` 的口径：``coverage < 0.5`` 或配上的细胞太少，
就降级为近似；一个都对不上则直接判定「不可联合」，不出图。
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from cosmx_platform.config import get_settings

# 配对模式的最低要求：少于这个量，Spearman / 混淆矩阵都是噪声
MIN_PAIRED_CELLS = 200
MIN_COVERAGE = 0.60

# RNA 细胞类型 ↔ 蛋白谱系：写在代码里但**会回给前端展示**，
# 未映射的类别不会被静默丢掉，页面会把它们列出来。
DEFAULT_LABEL_MAP: dict[str, list[str]] = {
    "T_NK": ["T cell", "NK"],
    "Myeloid": ["Myeloid", "Macrophage", "M2", "M1"],
    "Plasma": ["Plasma"],
    "B": ["B cell"],
    "Endothelial": ["Endothelial"],
    "SmoothMuscle_Pericyte": ["Stromal", "Smooth muscle"],
    "Epithelial": ["Epithelial", "Tumor"],
    "Tumor": ["Tumor", "Epithelial"],
    "Stromal": ["Stromal"],
    "Fibroblast": ["Stromal"],
    "Adipocyte": ["Adipocyte"],
    "Unresolved": ["Unresolved"],
}


def decide_mode(n_matched: int, coverage: float) -> str:
    """配对 / 近似 的判定（纯函数，便于测试与口径统一）。

    门槛高是有原因的：两份**不同样本**的细胞号是 ``fov|cell_ID`` 这种小整数，
    值域很小，会偶然撞上几千个；只看「配上了多少」会被骗。
    """
    if not n_matched:
        return "incompatible"
    if coverage >= MIN_COVERAGE and n_matched >= MIN_PAIRED_CELLS:
        return "paired"
    return "approximate"


def default_runs_root() -> Path:
    """默认产物根：``<platform>/runs_joint``。"""
    return Path(get_settings().home) / "runs_joint"


def runs_root() -> Path:
    """产物根目录；允许像 RNA/蛋白那样改到别的盘（界面设置 ``joint_runs_root``）。"""
    from cosmx_platform.config import load_ui_settings

    s = get_settings()
    ov = str(load_ui_settings(s).get("joint_runs_root") or "").strip()
    root = Path(ov).expanduser() if ov else default_runs_root()
    root.mkdir(parents=True, exist_ok=True)
    return root


def runs_roots() -> list[Path]:
    """当前根 + 默认根：换过目录后，旧结果仍要能打开。"""
    cur = runs_root()
    d = default_runs_root()
    try:
        same = cur.resolve() == d.resolve()
    except OSError:
        same = str(cur) == str(d)
    return [cur] if same else [cur, d]


def _job_dir(joint_id: str) -> Path | None:
    for root in runs_roots():
        d = root / joint_id
        if d.is_dir():
            return d
    return None


def _run_dir(run_id: str) -> Path:
    from cosmx_platform.config import run_dir

    return run_dir(run_id)


def rna_sources_report(repo: Any = None) -> dict[str, Any]:
    """联合分析数据源清单，区分「能用」与「存在但没表达矩阵」。

    只返回能用的一列会让「预置演示任务（随包不带 h5ad）」看起来像
    「一个 RNA 任务都没有」，界面只能给出误导性的空下拉。这里把两类
    分开：``runs`` 可新建联合分析，``unusable`` 保留任务 id/状态/原因，
    供页面说明「这些任务只有结果产物、没有表达矩阵」并给出下一步。

    ``repo`` 由调用方传入（API 侧复用 ``get_repo()``：那里已完成随包演示库
    的种子复制；这里若自己 new 一个库，会先建出空文件把种子复制挡掉）。
    """
    from cosmx_platform.repositories.sqlite_repo import SqliteRepo
    from cosmx_platform.config import db_path, seed_state_db
    from cosmx_platform.services.objects import has_master

    if repo is None:
        s = get_settings()
        seed_state_db(s)
        repo = SqliteRepo(db_path(s))
    usable: list[dict[str, Any]] = []
    unusable: list[dict[str, Any]] = []
    for rec in repo.all_runs()[:200]:
        d = _run_dir(rec["run_id"])
        has_p1 = has_master(d)
        has_annot = (d / "annot" / "adata_annotated.h5ad").is_file()
        row = {"run_id": rec["run_id"], "status": rec["status"],
               "dataset_ids": list(rec.get("dataset_ids") or []),
               "updated_at": rec.get("updated_at", "")}
        if has_p1 or has_annot:
            usable.append({**row, "has_p1": has_p1, "has_annot": has_annot})
        else:
            unusable.append({**row, "reason": "no_matrix"})
    return {"runs": usable, "unusable": unusable,
            "total_runs": len(usable) + len(unusable)}


def rna_sources() -> list[dict[str, Any]]:
    """可用来做联合分析的 RNA 任务（有 p1 或 annot 的 h5ad）。"""
    return rna_sources_report()["runs"]


_LABEL_COLS = ("celltype", "cell_type", "annot", "label", "celltype_subtype")


def _labels_missing(series: pd.Series) -> bool:
    """标签列是否等于「没有标签」：全 NaN、全空串，或只剩 ``nan``/``None`` 字面量。"""
    if series is None or len(series) == 0:
        return True
    txt = series.astype(str).str.strip()
    real = txt[~txt.isin(("", "nan", "None", "<NA>"))]
    return real.empty or real.nunique() == 0


def _obs_labels(obs: "pd.DataFrame", keys: pd.Index) -> pd.Series:
    """从一份 obs 里取出按 ``fov|cell_ID`` 对齐的细胞标签。

    三种写法都可能遇到，按可靠性从高到低尝试：

    1. obs 自带 ``fov`` + ``cell_ID`` → 直接拼组合键（最可靠，annot 就属于这种）
    2. ``obs_names`` 本身就是 ``fov|cell_ID`` → 直接用
    3. ``obs_names`` 是 ``cell_ID`` 单值 → 退回单键（两份表都这么写时才对得上）
    """
    col = next((c for c in _LABEL_COLS if c in obs.columns), None)
    if col is None:
        return pd.Series(pd.NA, index=keys, dtype="object")
    values = pd.Series(obs[col].astype(str).to_numpy(), index=pd.Index(obs.index.astype(str)))
    values = values[~values.index.duplicated()]

    if "fov" in obs.columns and "cell_ID" in obs.columns:
        combo = pd.Index(obs["fov"].astype(str).to_numpy() + "|"
                         + obs["cell_ID"].astype(str).to_numpy())
        by_combo = pd.Series(obs[col].astype(str).to_numpy(), index=combo)
        by_combo = by_combo[~by_combo.index.duplicated()]
        out = by_combo.reindex(keys)
        if out.notna().any():
            return out

    out = values.reindex(keys)
    if out.notna().any():
        return out
    return values.reindex(keys.str.split("|").str[-1])


def load_rna_run(run_id: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """读一个 RNA run 的表达与细胞表。

    表达取主对象（整合模式为 ``integration/adata_integrated.h5ad``，否则 p1）；
    标签优先取
    ``annot/adata_annotated.h5ad`` 的 ``celltype``。两份 obs 的 cell id 一致，
    用 obs_names 关联。
    """
    import anndata as ad

    d = _run_dir(run_id)
    from cosmx_platform.services.objects import master_h5ad
    p1 = master_h5ad(d)          # 整合模式取联合矩阵，单样本取 p1
    ann = d / "annot" / "adata_annotated.h5ad"
    if not p1.is_file():
        raise FileNotFoundError(
            f"任务 {run_id} 还没有表达矩阵（p1 或整合后的联合矩阵），先跑到质控之后。")

    a = ad.read_h5ad(p1)
    if "fov" not in a.obs.columns or "cell_ID" not in a.obs.columns:
        raise ValueError(f"任务 {run_id} 的 obs 缺 fov / cell_ID，无法与蛋白按细胞配对。")
    keys = pd.Index(a.obs["fov"].astype(str).to_numpy() + "|"
                    + a.obs["cell_ID"].astype(str).to_numpy(), name="cell_key")
    X = a.X
    if hasattr(X, "toarray"):
        X = X.toarray()
    matrix = pd.DataFrame(np.asarray(X), index=keys, columns=a.var_names)

    cells = pd.DataFrame({"fov": a.obs["fov"].astype(str).to_numpy(),
                          "cell_ID": a.obs["cell_ID"].astype(str).to_numpy()},
                         index=keys)
    cells["celltype"] = _obs_labels(a.obs, keys)
    # p1 里没有可用标签（早期 run 未回写）时才去读注释产物。
    # 注意 annot 的 obs_names 是全局编号（如 "14145"），**不是 cell_ID**；
    # 用 cell_ID 去 reindex 会得到全 NaN。它自带 fov / cell_ID 列，用组合键才对。
    if _labels_missing(cells["celltype"]) and ann.is_file():
        b = ad.read_h5ad(ann)
        cells["celltype"] = _obs_labels(b.obs, keys)
    return matrix, cells


def load_rna_dir(path: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """读一份 RNA 平铺导出（exprMat + metadata）；合成配对样本走这条。"""
    from cosmx_platform.services import protein_rna

    return protein_rna.load_rna_flat(path)


def load_rna(run_id: str = "", rna_dir: str = "") -> tuple[pd.DataFrame, pd.DataFrame, str]:
    if run_id:
        m, c = load_rna_run(run_id)
        return m, c, f"run:{run_id}"
    if rna_dir:
        m, c = load_rna_dir(rna_dir)
        return m, c, f"dir:{Path(rna_dir).name}"
    raise ValueError("请指定 RNA 任务或 RNA 平铺目录。")


def preview(protein_job_id: str, run_id: str = "", rna_dir: str = "",
            max_cells: int = 0) -> dict[str, Any]:
    """只做对齐诊断：能配多少细胞、能不能配对分析、标签映射缺哪些。

    这一步要快且**不改磁盘**——用户选完两边就该立刻看到结论，
    而不是先建任务再等结果。
    """
    from cosmx_platform.services import protein, protein_rna

    from cosmx_platform.services import protein_jobs as pj

    job = pj.job_payload(protein_job_id)
    if not job:
        raise ValueError(f"蛋白任务 {protein_job_id} 不存在")
    # 老任务的 job.json 可能没有 sample_path（早期版本不落这个字段）：
    # 按样本名回数据根里找，找不到就报错，不能拿空路径去 rglob（会读到别的 CSV）
    sp = job.get("sample_path") or ""
    if not sp or not Path(sp).is_dir():
        sp = ""
        for cand in pj.scan_samples():
            if cand.get("sample") == job.get("sample"):
                sp = cand.get("path") or ""
                break
    if not sp or not Path(sp).is_dir():
        raise ValueError(
            f"找不到蛋白任务 {protein_job_id} 对应的样本目录"
            f"（sample={job.get('sample')}）；该任务可能已被清除。")
    bundle = protein.load_bundle(sp, max_cells=max_cells or 0)
    rna_matrix, rna_cells, src = load_rna(run_id, rna_dir)

    out: dict[str, Any] = {"protein_job": protein_job_id,
                           "protein_sample": job.get("sample", ""),
                           "protein_modules": job.get("tasks") or [],
                           "rna_source": src,
                           "n_rna_cells": int(len(rna_matrix)),
                           "n_protein_cells": int(len(bundle.cells))}
    try:
        paired = protein_rna.align(bundle, rna_matrix, rna_cells)
        st = paired.stats
        n_match = int(st["n_matched"])
        # 两份不同样本的细胞号（fov|cell_ID）值域很小，会**偶然**撞上几千个；
        # 只看「配上了多少」会被骗，所以覆盖率门槛必须高，且额外提示样本名不符
        mode = decide_mode(n_match, float(st.get("coverage") or 0))
        if mode == "approximate" and n_match:
            out["collision_hint"] = (
                f"配上 {n_match} 个细胞（覆盖率 {st.get('coverage', 0):.0%}），"
                "但覆盖率过低：更可能是两份不同样本的细胞编号撞号，"
                "不是同一次分割。已降级为近似分析。")
            out["collision_hint_en"] = (
                f"{n_match:,} cells matched ({st.get('coverage', 0):.0%} coverage), "
                "which is too low: most likely the cell IDs of two different "
                "samples collide rather than a shared segmentation. "
                "Downgraded to approximate analysis.")
        out.update({"mode": mode, "n_matched": n_match,
                    "coverage": st.get("coverage"),
                    "frac_of_protein": st.get("frac_of_protein"),
                    "frac_of_rna": st.get("frac_of_rna"),
                    "key": st.get("key"),
                    "warning": st.get("warning", ""),
                    "warning_en": st.get("warning_en", "")})
    except ValueError as exc:
        out.update({"mode": "incompatible", "n_matched": 0,
                    "reason": str(exc)})

    # 标签可用性与映射缺口：未映射的类别要列出来，别静默丢掉
    rna_labels = sorted({str(x) for x in rna_cells.get("celltype", pd.Series(dtype=str))
                         .dropna().unique()}) if len(rna_cells.columns) else []
    lc = (job.get("summary", {}).get("cluster", {}) or {}).get("label_counts") or {}
    if isinstance(lc, dict):
        prot_labels = sorted(str(k) for k in lc)
    elif isinstance(lc, list):
        prot_labels = sorted({str(r.get("label", r)) if isinstance(r, dict) else str(r)
                              for r in lc})
    else:
        prot_labels = []
    if not prot_labels:      # 没有分型汇总时退回 clusters 表
        try:
            from cosmx_platform.services import protein_jobs as pj
            p = Path(job["output_dir"]) / "cluster" / "protein_clusters.csv"
            if p.is_file():
                prot_labels = sorted(set(pd.read_csv(p)["label"].astype(str)))
        except Exception:      # noqa: BLE001
            prot_labels = []
    mapped = {lab: DEFAULT_LABEL_MAP.get(lab, []) for lab in rna_labels}
    out["rna_labels"] = rna_labels
    out["protein_labels"] = prot_labels
    out["label_map"] = mapped
    out["unmapped_rna_labels"] = [k for k, v in mapped.items() if not v]
    return out


# ---------- 任务：派生一次联合分析（只读已有结果） ----------
import json
import threading
import time
import uuid

_JOBS: dict[str, dict[str, Any]] = {}
_LOCK = threading.Lock()


class _NoProteinLabels(RuntimeError):
    """没有可用的蛋白分型：近似模式只保留构成对比，不算失败。"""


def _find_protein_cells(job: dict[str, Any]) -> tuple[Path | None, str]:
    """找一份可用的蛋白 per-cell 分型，返回 ``(路径, 来源 job_id)``。

    选纯模块任务（只有 qc / fov_types）时，`cluster/protein_cells.csv` 不存在；
    但同一批细胞的其它任务里往往有（用户跑过 qc+cluster）。按类型分组这件事
    只关心「细胞 → 类型」，用同一样本的分型是安全且更有用的回退，
    比直接报错让用户以为功能坏了要好。来源会写进结果，避免看起来像凭空来的。
    """
    p = Path(job["output_dir"]) / "cluster" / "protein_cells.csv"
    if p.is_file():
        return p, str(job.get("job_id") or "")
    from cosmx_platform.services import protein_jobs as pj
    try:
        rows = pj.scan_history(limit=200)
    except Exception:      # noqa: BLE001 - 历史读不到就当作没有
        return None, ""
    same = [r for r in rows
            if (r.get("sample") or "") == (job.get("sample") or "")]
    same.sort(key=lambda r: str(r.get("created_at") or ""), reverse=True)
    for r in same:
        q = Path(r.get("output_dir") or "") / "cluster" / "protein_cells.csv"
        if q.is_file():
            return q, str(r.get("job_id") or "")
    return None, ""


def _canonical_map(rna_labels: list[str], prot_labels: list[str],
                   label_map: dict[str, list[str]] | None = None
                   ) -> tuple[dict[str, str], list[str], list[str]]:
    """蛋白标签 → RNA 标签的对应（用于混淆矩阵与 ARI）。

    Returns:
        ``(prot_to_rna, unmapped_protein, unmapped_rna)``；两张「未映射」列表
        会被写进结果里展示——静默丢掉类别会让混淆矩阵看起来比实际干净。
    """
    lm = label_map or DEFAULT_LABEL_MAP
    prot_to_rna: dict[str, str] = {}
    for lab in prot_labels:
        for rna, targets in lm.items():
            if rna in rna_labels and lab in targets:
                prot_to_rna[lab] = rna
                break
    mapped_rna = {v for v in prot_to_rna.values()}
    unmapped_prot = [p for p in prot_labels if p not in prot_to_rna]
    unmapped_rna = [r for r in rna_labels if r not in mapped_rna]
    return prot_to_rna, unmapped_prot, unmapped_rna


def _analyse_core(protein_job_id: str, run_id: str, rna_dir: str,
                  label_map: dict[str, list[str]] | None = None,
                  min_cells: int = 30) -> tuple[dict[str, Any], dict[str, pd.DataFrame]]:
    from cosmx_platform.services import protein, protein_jobs as pj, protein_rna

    job = pj.job_payload(protein_job_id)
    if not job:
        raise ValueError(f"蛋白任务 {protein_job_id} 不存在")
    sp = job.get("sample_path") or ""
    if not sp or not Path(sp).is_dir():
        sp = next((c.get("path", "") for c in pj.scan_samples()
                   if c.get("sample") == job.get("sample")), "")
    if not sp or not Path(sp).is_dir():
        raise ValueError(f"找不到蛋白任务 {protein_job_id} 的样本目录")

    bundle = protein.load_bundle(sp, max_cells=0)
    rna_matrix, rna_cells, src = load_rna(run_id, rna_dir)
    paired = protein_rna.align(bundle, rna_matrix, rna_cells)
    st = paired.stats
    mode = decide_mode(int(st.get("n_matched") or 0),
                       float(st.get("coverage") or 0))
    summary: dict[str, Any] = {
        "mode": mode, "protein_job": protein_job_id,
        "protein_sample": job.get("sample", ""), "rna_source": src,
        "n_matched": int(st.get("n_matched") or 0),
        "coverage": st.get("coverage"),
        "n_cells_protein": st.get("n_cells_protein"),
        "n_cells_rna": st.get("n_cells_rna"),
        "key": st.get("key"),
    }
    tables: dict[str, pd.DataFrame] = {}

    # 两套标签的构成：配对与近似都给（这是分布层面的比较，不需要逐细胞对应）
    prot_clusters = Path(job["output_dir"]) / "cluster" / "protein_clusters.csv"
    prot_lab = pd.read_csv(prot_clusters) if prot_clusters.is_file() else pd.DataFrame()
    comp_rows = []
    if not prot_lab.empty and "label" in prot_lab:
        total = float(prot_lab["n_cells"].sum()) or 1.0
        for _, r in prot_lab.iterrows():
            comp_rows.append({"label": str(r["label"]), "side": "protein",
                              "n": int(r["n_cells"]),
                              "pct": round(float(r["n_cells"]) / total * 100, 2)})
    if len(rna_cells.columns) and "celltype" in rna_cells.columns:
        vc = rna_cells["celltype"].astype(str).value_counts()
        total_r = float(vc.sum()) or 1.0
        for lab, n in vc.items():
            comp_rows.append({"label": str(lab), "side": "rna",
                              "n": int(n), "pct": round(float(n) / total_r * 100, 2)})
    if comp_rows:
        comp = pd.DataFrame(comp_rows)
        wide = comp.pivot_table(index="label", columns="side",
                                values="pct", aggfunc="first").fillna(0.0)
        wide.columns = [f"pct_{c}" for c in wide.columns]
        wide["diff"] = wide.get("pct_protein", 0) - wide.get("pct_rna", 0)
        tables["composition.csv"] = wide.round(2).reset_index()
        summary["composition"] = wide.round(2).reset_index().to_dict("records")

    # 近似模式：两边不是同一批细胞，仍可按「各自标签的组均值」做一次分布级核对
    if mode != "paired" and comp_rows:
        try:
            from scipy.stats import spearmanr
            from cosmx_platform.services.protein_rna import DEFAULT_MAPS
            lab_r = (rna_cells["celltype"].astype(str)
                     if "celltype" in rna_cells.columns else None)
            pc_path, pc_src = _find_protein_cells(job)
            if pc_path is None:
                summary["approx_note"] = (
                    "本次只有谱系构成对比：所选蛋白任务没有分型结果，同一样本里"
                    "也找不到带分型的任务。要看按细胞类型的组均值核验，"
                    "请先跑一次「QC + 聚类与分型」。")
                summary["approx_note_en"] = (
                    "Composition only: the selected protein job has no cluster "
                    "labels and no other job of this sample has them either. "
                    "Run QC + clustering first to get the group-mean check.")
                raise _NoProteinLabels()
            if pc_src and pc_src != str(job.get("job_id") or ""):
                summary["approx_label_source"] = pc_src
            pcx = pd.read_csv(pc_path, usecols=lambda c: c in ("cell_key", "label"))
            pcx["cell_key"] = pcx["cell_key"].astype(str)
            lab_p = pcx.set_index("cell_key")["label"].astype(str)
            p2r, _, _ = _canonical_map(sorted(set(lab_r.dropna().unique())) if lab_r is not None else [],
                                       sorted(set(lab_p.unique())), label_map)
            prot_grp = bundle.matrix[bundle.analytes].groupby(
                lab_p.reindex(bundle.matrix.index) .map(p2r).values).mean()
            rna_grp = (rna_matrix.groupby(lab_r.values).mean()
                       if lab_r is not None else pd.DataFrame())
            shared_g = [g for g in prot_grp.index
                        if g is not None and g in set(rna_grp.index)]
            rows = []
            if len(shared_g) >= 3:
                for ab, genes in DEFAULT_MAPS.items():
                    if ab not in prot_grp.columns:
                        continue
                    for g in genes:
                        if g not in rna_grp.columns:
                            continue
                        x = prot_grp.loc[shared_g, ab].to_numpy(float)
                        y = rna_grp.loc[shared_g, g].to_numpy(float)
                        if not (np.isfinite(x).all() and np.isfinite(y).all()):
                            continue
                        r = float(spearmanr(x, y).statistic)
                        rows.append({"antibody": ab, "gene": g,
                                     "n_groups": len(shared_g),
                                     "r_pseudobulk_approx": round(r, 4)})
            if rows:
                df = pd.DataFrame(rows).sort_values("r_pseudobulk_approx",
                                                    key=lambda c: -c.abs())
                tables["pseudo_pairs.csv"] = df
                summary["approx_pseudobulk"] = {
                    "n_pairs": len(df), "n_groups": len(shared_g),
                    "median_r": round(float(df["r_pseudobulk_approx"].median()), 4),
                    "top": df.iloc[0].to_dict(),
                }
        except _NoProteinLabels:
            pass      # 原因已写进 approx_note，这不是失败
        except Exception as exc:      # noqa: BLE001 - 近似块失败不该毁掉整次分析
            summary["approx_pseudobulk_error"] = str(exc)[:200]
    if mode != "paired":
        summary["note"] = (
            "近似模式：两份数据不是同一批细胞，只给构成对比；"
            "细胞级相关、分型混淆矩阵、检出率对照都不可用。")
        summary["note_en"] = (
            "Approximate mode: the two datasets are not the same cells, so only "
            "composition is reported; cell-level correlation, confusion matrix and "
            "detection rates are not available.")
        return summary, tables

    # ---- 以下仅配对模式 ----
    conc = protein_rna.concordance(paired, min_cells=min_cells)
    pairs_df = pd.DataFrame(conc.get("pairs") or conc.get("rows") or [])
    if not pairs_df.empty:
        tables["pairs.csv"] = pairs_df
    summary["concordance"] = {k: v for k, v in conc.items()
                              if k not in ("pairs", "rows")}

    # 分型混淆矩阵（RNA celltype × 蛋白 label）；未映射的类别单独列出
    pc = pd.read_csv(Path(job["output_dir"]) / "cluster" / "protein_cells.csv",
                     usecols=lambda c: c in ("cell_key", "label"))
    pc["cell_key"] = pc["cell_key"].astype(str)
    pc = pc.set_index("cell_key")
    prot_per_cell = pc["label"].astype(str).reindex(paired.protein.index)
    rna_per_cell = (paired.labels.astype(str) if paired.labels is not None
                    else pd.Series([None] * len(paired.protein),
                                   index=paired.protein.index))
    ok = prot_per_cell.notna() & rna_per_cell.notna()
    if ok.any():
        ct = pd.crosstab(rna_per_cell[ok], prot_per_cell[ok])
        conf = ct.reset_index()
        conf.columns = ["rna"] + [str(c) for c in ct.columns]
        tables["confusion.csv"] = conf
        p2r, unmapped_prot, unmapped_rna = _canonical_map(
            [str(x) for x in ct.index], [str(x) for x in ct.columns], label_map)
        summary["label_map_used"] = p2r
        summary["unmapped_protein_labels"] = unmapped_prot
        summary["unmapped_rna_labels"] = unmapped_rna
        sub = pd.DataFrame({"rna": rna_per_cell[ok], "prot": prot_per_cell[ok]})
        sub["prot_c"] = sub["prot"].map(p2r)
        sub = sub.dropna(subset=["prot_c"])
        if len(sub) >= MIN_PAIRED_CELLS:
            from sklearn.metrics import (adjusted_rand_score,
                                         normalized_mutual_info_score)
            summary["ari"] = round(float(adjusted_rand_score(sub["rna"],
                                                             sub["prot_c"])), 4)
            summary["nmi"] = round(float(normalized_mutual_info_score(
                sub["rna"], sub["prot_c"])), 4)
            summary["n_confusion_cells"] = int(len(sub))

    # marker 检出率：RNA 检出（表达 > 0）vs 蛋白阳性（原始强度 > 同型 p99）
    if bundle.isotypes:
        iso = bundle.matrix[bundle.isotypes].to_numpy(float)
        thr = float(np.nanpercentile(iso, 99))
        rows = []
        for row in (conc.get("pairs") or []):
            ab, gene = row.get("antibody"), row.get("gene")
            if ab not in paired.protein.columns or gene not in paired.rna.columns:
                continue
            pv = pd.to_numeric(paired.protein[ab], errors="coerce").to_numpy(float)
            rv = pd.to_numeric(paired.rna[gene], errors="coerce").to_numpy(float)
            n = int(np.isfinite(pv).sum() & np.isfinite(rv).sum())
            if n < min_cells:
                continue
            r_pos = float(np.nanmean(rv > 0) * 100)
            p_pos = float(np.nanmean(pv > thr) * 100)
            rows.append({"antibody": ab, "gene": gene, "n_cells": n,
                         "rna_detect_pct": round(r_pos, 2),
                         "protein_pos_pct": round(p_pos, 2),
                         "delta_pp": round(p_pos - r_pos, 2)})
        if rows:
            det = pd.DataFrame(rows).sort_values("delta_pp", key=lambda s: -s.abs())
            tables["detection.csv"] = det
            summary["detection_threshold"] = round(thr, 3)
            summary["top_detection_gap"] = det.iloc[0].to_dict()

    summary["caveat"] = ("联合分析只做「对不对得上」的核对，不判断谁对谁错："
                         "蛋白与 RNA 不一致时，可能来自翻译后调控，也可能是抗体或"
                         "panel 的问题，需要第三方证据才能定性。")
    summary["caveat_en"] = ("This checks whether the two layers agree; it does not "
                            "decide who is right. A mismatch can come from "
                            "post-transcriptional regulation or from antibody/panel "
                            "issues, and needs third-party evidence to attribute.")
    return summary, tables


def _write_out(joint_id: str, summary: dict[str, Any],
               tables: dict[str, pd.DataFrame], spec: dict[str, Any]) -> None:
    d = runs_root() / joint_id
    d.mkdir(parents=True, exist_ok=True)
    for name, df in tables.items():
        df.to_csv(d / name, index=False)
    summary["files"] = sorted(tables)
    (d / "joint_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    (d / "job.json").write_text(
        json.dumps({**spec, "joint_id": joint_id, "status": "DONE",
                    "created_at": summary.get("created_at", "")},
                   ensure_ascii=False, indent=2), encoding="utf-8")


def _run(joint_id: str, spec: dict[str, Any]) -> None:
    with _LOCK:
        job = _JOBS.get(joint_id)
    if not job:
        return
    job["status"] = "RUNNING"
    try:
        summary, tables = _analyse_core(
            spec["protein_job_id"], spec.get("run_id", ""),
            spec.get("rna_dir", ""), spec.get("label_map"),
            int(spec.get("min_cells") or 30))
        summary["created_at"] = job["created_at"]
        _write_out(joint_id, summary, tables, spec)
        job["summary"] = summary
        job["status"] = "DONE"
    except Exception as exc:      # noqa: BLE001 - 后台线程不能带走服务
        job["status"] = "FAILED"
        job["error"] = f"{type(exc).__name__}: {exc}"[:800]
        job["summary"] = {"error": job["error"], "status": "UNAVAILABLE"}


def start(protein_job_id: str, run_id: str = "", rna_dir: str = "",
          label_map: dict[str, list[str]] | None = None,
          min_cells: int = 30, label: str = "") -> dict[str, Any]:
    """登记一次联合分析并后台执行（只读已有结果，不动 RNA/蛋白任务）。

    Args:
        label: 可选的任务名（与 RNA/蛋白一致），只用于列表里辨识；
            留空时列表退回「模式 · 样本」。
    """
    if not protein_job_id:
        raise ValueError("请选择一个蛋白任务")
    if not run_id and not rna_dir:
        raise ValueError("请选择 RNA 任务或 RNA 平铺目录")
    # 先做一次轻量校验：对齐不上就没必要建任务
    pv = preview(protein_job_id, run_id, rna_dir)
    if pv.get("mode") == "incompatible":
        raise ValueError(pv.get("reason") or "两份数据无法联合分析")
    joint_id = uuid.uuid4().hex[:12]
    spec = {"protein_job_id": protein_job_id, "run_id": run_id,
            "rna_dir": rna_dir, "label_map": label_map,
            "min_cells": min_cells, "mode": pv.get("mode"),
            "label": str(label or "").strip()[:60]}
    job = {**spec, "joint_id": joint_id, "status": "QUEUED",
           "created_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
           "error": "", "summary": {}}
    with _LOCK:
        _JOBS[joint_id] = job
    threading.Thread(target=_run, args=(joint_id, spec), daemon=True).start()
    return dict(job)


def get(joint_id: str) -> dict[str, Any] | None:
    with _LOCK:
        j = _JOBS.get(joint_id)
    if j:
        return dict(j)
    d = _job_dir(joint_id)
    if d is None:
        return None
    sj = d / "joint_summary.json"
    if sj.is_file():
        try:
            summary = json.loads(sj.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            summary = {}
        meta = {}
        mj = d / "job.json"
        if mj.is_file():
            try:
                meta = json.loads(mj.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                meta = {}
        # 顶层补一份 files：进程重启后任务只在磁盘上，前端/工作区读的是
        # `j.files`，只给 summary.files 会让它们以为「没有产物」。清单以
        # summary 里记录的为准，缺了就扫一遍任务目录。
        files = summary.get("files")
        if not isinstance(files, list) or not files:
            try:
                files = sorted(p.name for p in d.iterdir()
                               if p.is_file() and p.suffix.lower() in
                               (".csv", ".tsv", ".png", ".pdf"))
            except OSError:
                files = []
        # JSON（汇总/job 元数据）属内部文件，不在网页文件清单里出现
        files = [str(n) for n in files if not str(n).lower().endswith(".json")]
        return {**meta, "joint_id": joint_id,
                "status": meta.get("status", "DONE"),
                "summary": summary, "files": files, "from_disk": True}
    return None


def list_jobs(limit: int = 20) -> list[dict[str, Any]]:
    rows = []
    seen: set[str] = set()
    for root in runs_roots():
        if not root.is_dir():
            continue
        for d in sorted(root.iterdir(), key=lambda p: p.stat().st_mtime, reverse=True):
            if not d.is_dir() or d.name.startswith(".") or d.name in seen:
                continue
            seen.add(d.name)
            j = get(d.name)
            if j:
                rows.append(j)
    rows.sort(key=lambda j: str(j.get("created_at") or ""), reverse=True)
    return rows[:limit]


def trash_root() -> Path:
    """联合分析的回收站：``runs_joint/.trash``（与蛋白的 ``runs_protein/.trash`` 同语义）。"""
    r = runs_root() / ".trash"
    r.mkdir(parents=True, exist_ok=True)
    return r


def delete_job(joint_id: str) -> dict[str, Any]:
    """把一次联合分析移进回收站（产物不立即销毁，RNA/蛋白任务不受影响）。

    这里**不能用** ``shutil.rmtree``：运行环境的 safe-delete 钩子会在
    一次删除超过阈值（50 个条目）时抛 ``SystemExit``，那个异常逃到
    FastAPI 的线程池里会把整个服务进程带走（实测：点删除 → 500 → 服务退出）。
    跨目录同一分区，用 ``shutil.move`` 只是改名，既不触发钩子也能恢复。
    """
    import shutil

    d = _job_dir(joint_id)
    if d is None:
        raise ValueError("联合分析不存在或已被清除")
    n = sum(1 for p in d.rglob("*") if p.is_file())
    dest = trash_root() / f"{joint_id}-{time.strftime('%Y%m%d%H%M%S')}"
    try:
        shutil.move(str(d), str(dest))
    except OSError as exc:
        raise ValueError(f"移入回收站失败：{exc}") from exc
    with _LOCK:
        _JOBS.pop(joint_id, None)
    return {"deleted": joint_id, "n_files": n, "trash": str(dest)}


def package(joint_id: str) -> Path:
    """把一次联合分析的可见产物打成一个 ZIP（CSV + 图；内部 JSON 不打包）。"""
    import zipfile

    d = _job_dir(joint_id)
    if d is None:
        raise ValueError("联合分析不存在或已被清除")
    zpath = d / f"{joint_id}_joint_results.zip"
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(d.iterdir()):
            if p.is_file() and p.suffix.lower() not in (".zip", ".json"):
                zf.write(p, p.name)
    return zpath


def file_path(joint_id: str, name: str) -> Path:
    d = _job_dir(joint_id)
    if d is None:
        raise FileNotFoundError(name)
    base = d.resolve()
    p = (base / name).resolve()
    if base not in p.parents and p != base:
        raise ValueError("非法文件名")
    if not p.is_file():
        raise FileNotFoundError(name)
    return p
