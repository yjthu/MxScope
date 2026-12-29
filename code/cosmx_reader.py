#!/usr/bin/env python3
"""CosMx 数据读取层（唯一入口）。

本模块把两个容易静默出错的约定固化下来：
  1) 局部 → 全局坐标是 **Y 轴镜像**：x = x_local + fov_x, y = fov_y - y_local
  2) 像素 → 微米的比例从 fov_positions 的 mm 列反推，而不是写死 0.12

任何下游模块都应通过本模块取坐标，不要自己算。

CLI:
  python cosmx_reader.py --dir <cosmx_dir>            # 仅校验，打印报告
  python cosmx_reader.py --dir <cosmx_dir> --h5ad out.h5ad   # 额外导出带 spatial 的 AnnData
"""
from __future__ import annotations

import argparse
import glob
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

CONTROL_PREFIX = ("Negative", "NegPrb", "SystemControl", "SysCtrl", "FalseCode")


# ---------------------------------------------------------------- 基础工具
def find_one(root: Path, suffix: str) -> Path | None:
    for s in (suffix, suffix + ".gz"):
        hits = [h for h in sorted(glob.glob(str(root / f"*{s}"))) if not h.endswith(".md5")]
        if hits:
            return Path(hits[0])
    return None


def find_fov_index(root: Path) -> Path | None:
    """定位 FOV 索引：平台导入的手工映射优先于厂商 FOVindexing.csv。"""
    pats = ("*FOVindexing_manual*.csv", "*FOVindexing_manual*.csv.gz",
            "*FOVindexing.csv", "*FOVindexing.csv.gz")
    for pat in pats:
        hits = [h for h in sorted(glob.glob(str(root / pat))) if not h.endswith(".md5")]
        if hits:
            return Path(hits[0])
    return None


def read_fov_subset(root: Path) -> dict | None:
    """拆分样本目录的清单（由平台按 FOVindexing 拆分生成）。

    拆分目录里只有筛选后的 metadata / fov_positions / FOVindexing 和一份
    ``_fov_subset.json``；表达矩阵仍在原目录里，靠这里记录的 parent_dir 与
    fovs 读取时过滤，避免复制 GB 级的 exprMat。
    """
    p = Path(root) / "_fov_subset.json"
    if not p.is_file():
        return None
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


def find_expr_file(root: Path) -> Path | None:
    """定位表达矩阵：本目录没有时沿拆分清单回到原目录取 exprMat。"""
    p = find_one(root, "exprMat_file.csv")
    if p is not None:
        return p
    man = read_fov_subset(root)
    if man:
        parent = Path(str(man.get("parent_dir") or ""))
        name = str(man.get("exprmat_file") or "")
        if name and (parent / name).is_file():
            return parent / name
        if parent.is_dir():
            p2 = find_one(parent, "exprMat_file.csv")
            if p2 is not None:
                return p2
    return None


def allowed_fovs_for(root: Path) -> set[str] | None:
    """拆分样本返回允许的 FOV 集合（字符串，已规范化）；普通目录返回 None。"""
    man = read_fov_subset(root)
    if not man:
        return None
    fovs = man.get("fovs") or []
    out = set()
    for v in fovs:
        s = str(v).strip()
        if s.endswith(".0") and s[:-2].lstrip("-").isdigit():
            s = s[:-2]
        if s:
            out.add(s)
    return out


def _fov_strings(series) -> pd.Series:
    """FOV 值转成对齐用的字符串：1 / 1.0 / "1" 都归一成 "1"。"""
    return (series.astype(str).str.strip()
            .str.replace(r"\.0$", "", regex=True))


def pick(cols, *cands):
    # 先按候选的「精确大小写」找：CosMx 导出里常见同时存在数值键 ``cell_ID``
    # 与字符串规范名 ``cell_id``（c_1_1_2）两列，按小写建索引会把 cell_id 当
    # 成 cell_ID，坐标表拿到字符串而表达表是数值 → 全部细胞对不上（6K 平民
    # 额叶皮层基准实测：5910/5910 报缺失）。精确命中不到再退回大小写不敏感。
    exact = {str(c): c for c in cols}
    for c in cands:
        if c in exact:
            return exact[c]
    low = {str(c).lower(): c for c in cols}
    for c in cands:
        if c.lower() in low:
            return low[c.lower()]
    return None


def resolve_genes(names, universe) -> dict[str, str]:
    """把 marker 名解析成数据里真实存在的基因名（大小写不敏感）。

    CosMx 人类 panel 的导出是全大写（``EPCAM``），而 marker 表按基因符号惯例
    写成 ``Epcam``；精确匹配会让注释阶段一个 marker 都找不到，整片细胞被判成
    Unassigned——看起来像「数据没信号」，其实是名字没对上。

    Returns:
        ``{marker 名: 数据里的真实写法}``，找不到的 marker 不会出现在结果里。
    """
    low = {}
    for g in universe:
        low.setdefault(str(g).lower(), str(g))
    out = {}
    for n in names:
        hit = low.get(str(n).lower())
        if hit:
            out[n] = hit
    return out


def is_control(col: str) -> bool:
    low = str(col).lower()
    return any(low.startswith(p.lower()) for p in CONTROL_PREFIX)


def _slice_cols(mat, keep_idx: np.ndarray):
    """Slice columns of a dense or sparse matrix (no densification)."""
    if hasattr(mat, "tocsc") or hasattr(mat, "tocsr"):
        return mat[:, keep_idx]
    return np.asarray(mat)[:, keep_idx]


def strip_control_genes(adata) -> dict[str, Any]:
    """Remove residual negative-control probe columns from a canonical h5ad.

    Externally produced h5ad files sometimes leave the vendor's
    ``Negative*`` / ``NegPrb*`` / ``SystemControl*`` / ``SysCtrl*`` /
    ``FalseCode*`` probe columns inside ``X``.  They are not genes: leaving
    them in inflates total counts and detected-gene counts, dilutes PCA and
    clustering, and hides the negative-control signal (``pct_ctrl`` reads 0
    when ``obs.n_ctrl`` was never filled).

    The function works in place and only touches the AnnData object (no file
    I/O):

    * removes control columns from ``X``, every layer, ``var`` / ``varm`` and
      the ``raw`` snapshot when it shares the same var space;
    * accumulates the removed per-cell counts into ``obs['n_ctrl']``
      (avoiding double counting when ``n_ctrl`` already equals the sum);
    * adjusts cached ``total_counts`` / ``n_genes_by_counts`` when they match
      the pre-strip matrix, and recomputes ``pct_ctrl`` if present.

    Returns a summary ``{"n_removed", "genes", "n_ctrl_added"}``; an h5ad
    without control probes is left untouched and reports ``n_removed=0``.
    """
    names = [str(v) for v in adata.var_names]
    ctrl_pos = [i for i, name in enumerate(names) if is_control(name)]
    if not ctrl_pos:
        return {"n_removed": 0, "genes": [], "n_ctrl_added": False}
    ctrl_idx = np.asarray(ctrl_pos, dtype=int)
    keep_idx = np.asarray([i for i in range(len(names))
                           if i not in set(ctrl_pos)], dtype=int)

    def _col_sum(mat) -> np.ndarray:
        if hasattr(mat, "tocsc") or hasattr(mat, "tocsr"):
            sub = mat[:, ctrl_idx]
            return np.asarray(sub.sum(axis=1)).ravel().astype(np.float64)
        return np.asarray(mat)[:, ctrl_idx].sum(axis=1).astype(np.float64)

    def _col_pos(mat) -> np.ndarray:
        if hasattr(mat, "tocsc") or hasattr(mat, "tocsr"):
            sub = mat[:, ctrl_idx]
            return np.asarray((sub > 0).sum(axis=1)).ravel().astype(np.int64)
        return (np.asarray(mat)[:, ctrl_idx] > 0).sum(axis=1).astype(np.int64)

    X_old = adata.X
    ctrl_sum = _col_sum(X_old)
    ctrl_pos_cnt = _col_pos(X_old)
    raw = adata.raw
    raw_same = (raw is not None and raw.n_vars == len(names)
                and [str(v) for v in raw.var_names] == names)
    # AnnData 内部变量子集：同步截取 X / layers / var / varm（保持稀疏类型；
    # 直接逐项赋值会因尚未更新的 n_vars 触发 reshape 校验失败）
    adata._inplace_subset_var(keep_idx)
    if raw_same:
        try:
            import anndata as _ad
            # raw setter 只接受 AnnData：用一个只承载 X/var 的临时对象重建快照
            tmp = _ad.AnnData(X=_slice_cols(raw.X, keep_idx),
                              var=raw.var.iloc[keep_idx].copy())
            adata.raw = tmp
        except Exception:  # noqa: BLE001 - stale raw must not break the main path
            pass

    obs = adata.obs
    prev_ctrl = (obs["n_ctrl"].to_numpy(dtype=np.float64)
                 if "n_ctrl" in obs.columns else None)
    if prev_ctrl is None:
        new_ctrl = ctrl_sum
        added = True
    else:
        # per-cell: already aggregated (prev == control sum) stays as-is;
        # otherwise add the stripped counts (prev=0 is the common case)
        same = np.isclose(prev_ctrl, ctrl_sum, rtol=1e-4, atol=1e-6)
        if bool(np.all(same)):
            new_ctrl = prev_ctrl
            added = False
        else:
            new_ctrl = np.where(same, prev_ctrl, prev_ctrl + ctrl_sum)
            added = bool(np.any(ctrl_sum[~same] > 0))
    obs["n_ctrl"] = new_ctrl.astype(np.float32)

    X_new = adata.X
    gene_sum = np.asarray(X_new.sum(axis=1)).ravel().astype(np.float64)
    if "total_counts" in obs.columns:
        cur = obs["total_counts"].to_numpy(dtype=np.float64)
        if np.allclose(cur, gene_sum + ctrl_sum, rtol=1e-4, atol=1e-4):
            obs["total_counts"] = np.maximum(cur - ctrl_sum, 0.0)
    if "n_genes_by_counts" in obs.columns:
        gene_pos = (np.asarray((X_new > 0).sum(axis=1)).ravel().astype(np.float64)
                    if hasattr(X_new, "tocsr") else
                    (np.asarray(X_new) > 0).sum(axis=1).astype(np.float64))
        cur = obs["n_genes_by_counts"].to_numpy(dtype=np.float64)
        if np.allclose(cur, gene_pos + ctrl_pos_cnt, rtol=1e-6, atol=0.5):
            obs["n_genes_by_counts"] = np.maximum(cur - ctrl_pos_cnt, 0.0)
    if "pct_ctrl" in obs.columns:
        denom = (obs["total_counts"].to_numpy(dtype=np.float64)
                 if "total_counts" in obs.columns else gene_sum)
        obs["pct_ctrl"] = 100.0 * new_ctrl / np.maximum(denom, 1.0)

    genes = [names[i] for i in ctrl_pos]
    print(f"[info] h5ad var_names 含 {len(genes)} 个负对照探针，自动从矩阵剥离并"
          f"累加到 obs.n_ctrl：{', '.join(genes[:6])}"
          + (" …" if len(genes) > 6 else ""), flush=True)
    return {"n_removed": len(genes), "genes": genes, "n_ctrl_added": added}


# ---------------------------------------------------------------- 坐标层
def read_fov_positions(root: Path, meta: pd.DataFrame | None = None) -> pd.DataFrame:
    p = find_one(root, "fov_positions_file.csv")
    if p is None:
        raise FileNotFoundError(f"fov_positions_file.csv 不存在于 {root}")
    df = pd.read_csv(p)
    fcol = pick(df.columns, "FOV", "fov")
    if fcol is None:
        raise KeyError(f"fov_positions 缺少 FOV 列: {list(df.columns)}")
    out = pd.DataFrame({"fov": df[fcol].astype(int)})

    xpx, ypx = pick(df.columns, "x_global_px"), pick(df.columns, "y_global_px")
    if xpx and ypx:
        out["fov_x_px"] = df[xpx].astype(float)
        out["fov_y_px"] = df[ypx].astype(float)
        xmm, ymm = pick(df.columns, "x_global_mm"), pick(df.columns, "y_global_mm")
        if xmm and ymm:
            out["fov_x_mm"] = df[xmm].astype(float)
            out["fov_y_mm"] = df[ymm].astype(float)
        return out

    # 某些导出只给毫米坐标（X_mm/Y_mm）。用 metadata 中 global~local 的
    # 每 FOV 拟合截距作为像素参考角，不依赖毫米单位。
    if meta is None:
        raise KeyError("fov_positions 缺少像素坐标，且未提供 metadata 用于重建")
    lx, ly = pick(meta.columns, "CenterX_local_px"), pick(meta.columns, "CenterY_local_px")
    gx, gy = pick(meta.columns, "CenterX_global_px"), pick(meta.columns, "CenterY_global_px")
    if not all([lx, ly, gx, gy]):
        raise KeyError("无法从 metadata 重建 FOV 像素参考角")
    rows = []
    for f, g in meta.groupby("fov", sort=False):
        if len(g) < 5:
            continue
        bx = np.polyfit(g[lx].to_numpy(float), g[gx].to_numpy(float), 1)[1]
        by = np.polyfit(g[ly].to_numpy(float), g[gy].to_numpy(float), 1)[1]
        rows.append((f, bx, by))
    out = pd.DataFrame(rows, columns=["fov", "fov_x_px", "fov_y_px"])
    xmm, ymm = pick(df.columns, "X_mm"), pick(df.columns, "Y_mm")
    if xmm and ymm:
        ext = pd.DataFrame({"fov": df[fcol].astype(int), "fov_x_mm": df[xmm].astype(float),
                            "fov_y_mm": df[ymm].astype(float)})
        out = out.merge(ext, on="fov", how="left")
    return out


def detect_convention(df: pd.DataFrame, lx: str, ly: str, gx: str, gy: str,
                      min_cells: int = 5) -> dict:
    """从数据本身判定局部→全局的坐标符号（CosMx 不同导出版本约定不同）。

    小鼠结肠：x=+1, y=-1（Y 镜像）；人胃癌：x=+1, y=+1（无镜像）。
    """
    sx, sy = [], []
    for f, g in df.groupby("fov", sort=False):
        if len(g) < min_cells:
            continue
        sx.append(np.polyfit(g[lx].to_numpy(float), g[gx].to_numpy(float), 1)[0])
        sy.append(np.polyfit(g[ly].to_numpy(float), g[gy].to_numpy(float), 1)[0])
    if not sx:
        raise AssertionError("没有足够的细胞用于判定坐标约定")
    ax, ay = float(np.median(sx)), float(np.median(sy))
    sign_x = 1 if ax > 0 else -1
    sign_y = 1 if ay > 0 else -1
    dev = max(abs(ax - sign_x), abs(ay - sign_y))
    if dev > 0.01:
        raise AssertionError(f"坐标斜率不是 ±1（x={ax:.4f}, y={ay:.4f}），约定无法判定")
    return {"sign_x": sign_x, "sign_y": sign_y,
            "slope_x_median": ax, "slope_y_median": ay,
            "y_mirrored": sign_y < 0, "n_fov_used": len(sx)}


def to_global(x_local, y_local, fov_x, fov_y, sign_x=1, sign_y=1):
    """局部 → 全局：各轴独立取符号后加 FOV 参考角。"""
    return (sign_x * np.asarray(x_local, float) + fov_x,
            fov_y + sign_y * np.asarray(y_local, float))


def px_to_um_scale(fovpos: pd.DataFrame) -> float:
    """从 mm/px 反推比例（µm per px）。缺失时回退 0.12。"""
    if "fov_x_mm" not in fovpos:
        return 0.12
    ratio = fovpos["fov_x_mm"] / fovpos["fov_x_px"].replace(0, np.nan)
    ratio = ratio.replace([np.inf, -np.inf], np.nan).dropna()
    if not len(ratio):
        return 0.12
    return float(np.median(ratio) * 1000.0)


# ---------------------------------------------------------------- FOV 样本索引
# CosMx 一份导出目录里可能并排放了多块组织/多个样本（FFPE 切片 + Sample position）。
# FOVindexing.csv 是厂商给出的「FOV → 样本」唯一映射；这里把它规范化成
# fov_sample_* 列，随细胞写入 obs、QC 表和 reader 报告，避免后续只按目录名
# 把整份数据当成一个样本，或者只拿 FOV 覆盖率、丢掉每个 FOV 到底来自哪个样本。
FOV_SAMPLE_COLUMNS = (
    "fov_sample_position",
    "fov_ffpe_id",
    "fov_genotype",
    "fov_sample_id",
)


def _clean_index_value(v: Any) -> str:
    if v is None:
        return ""
    if isinstance(v, float) and np.isnan(v):
        return ""
    s = str(v).strip()
    if s.lower() in ("nan", "none", "na", "n/a", "null"):
        return ""
    if s.endswith(".0") and s[:-2].lstrip("-").isdigit():
        s = s[:-2]
    return s


def read_fov_sample_index(root: Path) -> pd.DataFrame:
    """读取 FOVindexing.csv，返回每个 FOV 对应的样本字段。

    返回列：``fov``、``fov_sample_position``、``fov_ffpe_id``、``fov_genotype``
    与规范化的 ``fov_sample_id``。样本身份优先用「FFPE ID + Sample position」，
    缺一项则用另一项，若两者都未提供则退回 Genotype / FOV 编号。没有索引文件
    时返回空表（调用方据此报告 available=False，而不是假装所有 FOV 属于同一样本）。
    """
    cols = ["fov", *FOV_SAMPLE_COLUMNS]
    p = find_fov_index(root)
    if p is None:
        return pd.DataFrame(columns=cols)
    try:
        idx = pd.read_csv(p, encoding="utf-8-sig", dtype=str, keep_default_na=False)
    except Exception:
        return pd.DataFrame(columns=cols)
    if idx.empty:
        return pd.DataFrame(columns=cols)
    idx.columns = [str(c).strip().lstrip("\ufeff") for c in idx.columns]

    def _nkey(v: str) -> str:
        # 列名归一化：大小写、空格、下划线、连字符都不敏感（Sample ID / sample_id /
        # sample-id 等价；平台上传的中文「样本名称」等也能识别）。
        return re.sub(r"[\s_\-]+", "", str(v).strip().lower())

    low = {_nkey(c): c for c in idx.columns}

    def col(*names: str) -> str | None:
        for n in names:
            k = _nkey(n)
            if k in low:
                return low[k]
        return None

    fov_col = col("FOV", "fov", "FOV_ID", "FOVIndex", "FOV编号", "视野", "视野编号", "视野ID")
    if not fov_col:
        return pd.DataFrame(columns=cols)
    pos_col = col("Sample position", "sample_position", "Sample_Position", "position",
                  "样本位置", "样本位点", "位置")
    ffpe_col = col("FFPE ID", "FFPE_ID", "FFPE", "Patient ID", "patient_id", "Patient",
                   "patient", "FFPE编号", "患者编号")
    geno_col = col("Genotype", "genotype", "Condition", "condition", "Group", "group",
                   "基因型", "分组", "实验分组")
    # 手工整理的映射表可能只给「FOV → 样本」两列（sample_id / sample / 样本名称）。
    sample_col = col("sample_id", "sample", "sampleid", "sample id", "sample_name",
                     "sample name", "samplename", "subject", "subject_id", "subject id",
                     "donor", "donor_id", "donor id", "样本", "样本ID", "样本编号",
                     "样本名称", "样本名", "样品", "样品ID", "样品编号", "样品名称")
    if not any((pos_col, ffpe_col, geno_col, sample_col)):
        # 只有 FOV 列、没有任何样本信息：不能把每个 FOV 当成一个样本
        return pd.DataFrame(columns=cols)

    rows: list[dict[str, str]] = []
    seen: set[str] = set()
    for _, r in idx.iterrows():
        fov = _clean_index_value(r.get(fov_col))
        if not fov or fov in seen:
            continue
        seen.add(fov)
        pos = _clean_index_value(r.get(pos_col)) if pos_col else ""
        ffpe = _clean_index_value(r.get(ffpe_col)) if ffpe_col else ""
        geno = _clean_index_value(r.get(geno_col)) if geno_col else ""
        explicit = _clean_index_value(r.get(sample_col)) if sample_col else ""
        if explicit:
            sid = explicit
        else:
            parts = [x for x in (ffpe, pos) if x]
            if parts:
                sid = ":".join(parts)
            elif geno:
                sid = geno
            else:
                continue  # 该行没有样本身份，留作未标注而不是造一个 FOV 样本
        rows.append({"fov": fov, "fov_sample_position": pos, "fov_ffpe_id": ffpe,
                     "fov_genotype": geno, "fov_sample_id": sid})
    return pd.DataFrame(rows, columns=cols)


def merge_fov_samples(df: pd.DataFrame, idx: pd.DataFrame | None = None,
                      root: Path | None = None) -> pd.DataFrame:
    """把 FOV 级样本字段按 fov 合并到细胞表；不改已存在的同名列。"""
    if idx is None:
        if root is None:
            return df
        idx = read_fov_sample_index(root)
    if idx is None or idx.empty or df is None or df.empty or "fov" not in df.columns:
        return df
    out = df.copy()
    # fov 在厂商 CSV 里可能是 int/float/str；双方都按字符串对齐，避免 1 vs 1.0 漏匹配
    out["_fov_join"] = out["fov"].map(_clean_index_value)
    ix = idx.copy()
    ix["_fov_join"] = ix["fov"].map(_clean_index_value)
    add = [c for c in FOV_SAMPLE_COLUMNS if c not in out.columns]
    if not add:
        return out.drop(columns=["_fov_join"])
    keep = ix[["_fov_join", *add]].drop_duplicates("_fov_join")
    out = out.merge(keep, on="_fov_join", how="left").drop(columns=["_fov_join"])
    for c in add:
        out[c] = out[c].fillna("").astype(str)
    return out


def summarize_fov_samples(df: pd.DataFrame, idx: pd.DataFrame | None = None) -> dict:
    """给 reader 报告用的 FOV-样本映射摘要（按样本统计 FOV 数与细胞数）。"""
    if idx is None or idx.empty:
        return {"available": False, "n_samples": 0, "n_fov_indexed": 0,
                "n_fov_unassigned": int(df["fov"].nunique()) if df is not None and "fov" in df else 0,
                "warning": True,
                "note": "未找到 FOVindexing.csv；无法识别每个 FOV 的样本来源，所有 FOV 将视为未标注"}
    if df is None or "fov_sample_id" not in df.columns:
        return {"available": False, "n_samples": 0, "n_fov_indexed": len(idx),
                "n_fov_unassigned": 0, "warning": True,
                "note": "FOVindexing.csv 存在，但未成功映射到细胞表"}
    mapped = df["fov_sample_id"].fillna("").astype(str)
    assigned = mapped != ""
    n_fov_total = int(df["fov"].nunique())
    n_fov_unassigned = int(df.loc[~assigned, "fov"].nunique()) if (~assigned).any() else 0
    samples = []
    for sid, g in df.loc[assigned].groupby(mapped[assigned], sort=True):
        samples.append({
            "sample_id": str(sid),
            "ffpe_id": str(g["fov_ffpe_id"].iloc[0]) if "fov_ffpe_id" in g else "",
            "sample_position": str(g["fov_sample_position"].iloc[0]) if "fov_sample_position" in g else "",
            "genotype": str(g["fov_genotype"].iloc[0]) if "fov_genotype" in g else "",
            "n_fov": int(g["fov"].nunique()),
            "n_cells": int(len(g)),
        })
    return {
        "available": True,
        "n_samples": len(samples),
        "n_fov_total": n_fov_total,
        "n_fov_indexed": int(assigned.sum() and df.loc[assigned, "fov"].nunique()),
        "n_fov_unassigned": n_fov_unassigned,
        "warning": n_fov_unassigned > 0,
        "note": (f"识别到 {len(samples)} 个 FOV 样本；"
                 + (f"{n_fov_unassigned} 个 FOV 未在 FOVindexing.csv 中标注" if n_fov_unassigned
                    else "全部 FOV 均有样本标注")),
        "samples": samples,
    }


def check_sample_coverage(root: Path, meta: pd.DataFrame, fov_col: str = "fov") -> dict:
    """检查样本/基因型索引对 FOV 的覆盖率（第一道 QC 闸门）。

    覆盖率不足时，任何分组比较（如 HET vs KO）都会把无标注细胞混入分组。
    """
    idx_p = find_fov_index(root)
    if idx_p is None:
        return {"available": False, "warning": False,
                "note": "未找到 FOVindexing.csv；无法检查样本标注覆盖率"}
    idx = pd.read_csv(idx_p, encoding="utf-8-sig")
    idx.columns = [c.strip().lstrip("\ufeff") for c in idx.columns]
    col = "FOV" if "FOV" in idx.columns else ("fov" if "fov" in idx.columns else None)
    if col is None:
        return {"available": False, "warning": False, "note": "索引表无 FOV 列"}
    indexed = set(pd.to_numeric(idx[col], errors="coerce").dropna().astype(int))
    all_fov = set(pd.to_numeric(meta[fov_col], errors="coerce").dropna().astype(int))
    missing = all_fov - indexed
    n_miss_cells = int(meta[fov_col].isin(missing).sum()) if missing else 0
    cov = len(all_fov - missing) / max(len(all_fov), 1)
    return {"available": True, "n_fov_meta": len(all_fov), "n_fov_indexed": len(indexed & all_fov),
            "n_fov_unindexed": len(missing), "coverage": round(float(cov), 4),
            "n_cells_unindexed": n_miss_cells,
            "warning": cov < 0.90,
            "note": (f"样本标注覆盖率 {cov*100:.1f}%；{n_miss_cells:,} 个细胞无分组信息，"
                     "分组分析前必须过滤或确认")}


def read_cell_coords(root: Path, strict: bool = True) -> tuple[pd.DataFrame, dict]:
    """返回 (cells[fov, cell_ID, x_global, y_global, x_um, y_um], report)。"""
    meta_p = find_one(root, "metadata_file.csv")
    if meta_p is None:
        raise FileNotFoundError(f"metadata_file.csv 不存在于 {root}")

    meta = pd.read_csv(meta_p, low_memory=False)
    fovpos = read_fov_positions(root, meta)
    cid = pick(meta.columns, "cell_ID", "cell_id")
    if "fov" not in meta.columns or cid is None:
        raise KeyError(f"metadata 缺少 fov/cell_ID: {list(meta.columns)[:20]}")

    lx, ly = pick(meta.columns, "CenterX_local_px"), pick(meta.columns, "CenterY_local_px")
    gx, gy = pick(meta.columns, "CenterX_global_px"), pick(meta.columns, "CenterY_global_px")
    if lx is None or ly is None:
        raise KeyError("metadata 缺少 CenterX/Y_local_px，无法重建坐标")

    df = meta[["fov", cid, lx, ly] + ([gx, gy] if gx and gy else [])].rename(
        columns={cid: "cell_ID"}).copy()
    df = df.merge(fovpos[["fov", "fov_x_px", "fov_y_px"]], on="fov", how="left")
    # FOV 级样本信息：不是所有 FOV 都来自同一个样本，必须保留到每个细胞
    fov_idx = read_fov_sample_index(root)
    df = merge_fov_samples(df, fov_idx)

    missing = df["fov_x_px"].isna()
    if missing.any():
        msg = f"{int(missing.sum())} 个细胞所属 FOV 在 fov_positions 中缺失"
        if strict:
            raise AssertionError(msg)
        print(f"[warn] {msg}，这些细胞将被丢弃")
        df = df[~missing].copy()

    report: dict = {"n_cells": int(len(df)), "n_fov": int(df["fov"].nunique())}
    report["sample_coverage"] = check_sample_coverage(root, meta)
    report["fov_samples"] = summarize_fov_samples(df, fov_idx)
    if gx and gy:
        conv = detect_convention(df, lx, ly, gx, gy)
        sign_x, sign_y = conv["sign_x"], conv["sign_y"]
        report["convention"] = conv
    else:
        # 无记录全局坐标时无法判定；保留历史默认（Y 镜像）并在报告中标注
        sign_x, sign_y = 1, -1
        report["convention"] = {"sign_x": 1, "sign_y": -1, "inferred": False}

    cx, cy = to_global(df[lx], df[ly], df["fov_x_px"], df["fov_y_px"], sign_x, sign_y)
    df["x_global_px"] = cx
    df["y_global_px"] = cy

    # 与 metadata 自带全局坐标交叉验证（若存在）
    if gx and gy:
        d = np.hypot(df["x_global_px"] - df[gx], df["y_global_px"] - df[gy]).dropna()
        report["verify_vs_recorded"] = {
            "n": int(len(d)),
            "max_px": float(d.max()) if len(d) else None,
            "p99_px": float(d.quantile(0.99)) if len(d) else None,
        }
        if len(d) and d.max() > 2.0:
            msg = f"重建坐标与 metadata 记录偏差 {d.max():.2f} px（>2 px），坐标约定可能变了"
            if strict:
                raise AssertionError(msg)
            print(f"[warn] {msg}")

    # 包围盒一致性：不应超出 FOV 网格范围
    fw = report.setdefault("fov_grid", {})
    fw["x_min"], fw["x_max"] = float(fovpos["fov_x_px"].min()), float(fovpos["fov_x_px"].max())
    fw["y_min"], fw["y_max"] = float(fovpos["fov_y_px"].min()), float(fovpos["fov_y_px"].max())
    span_x = df["x_global_px"].max() - df["x_global_px"].min()
    span_y = df["y_global_px"].max() - df["y_global_px"].min()
    report["extent_px"] = {"span_x": float(span_x), "span_y": float(span_y)}

    scale = px_to_um_scale(fovpos)
    df["x_um"] = df["x_global_px"] * scale
    df["y_um"] = df["y_global_px"] * scale
    report["um_per_px"] = scale
    report["extent_mm"] = {"span_x": float(span_x * scale / 1000),
                           "span_y": float(span_y * scale / 1000)}

    if strict:
        assert span_x > 0 and span_y > 0, "全局跨度为零，坐标未生效"
        assert report["um_per_px"] > 0, "像素比例异常"
    return df, report


# ---------------------------------------------------------------- 表达层
ID_COLS = ("fov", "FOV", "cell_ID", "cell_id", "cell", "Cell")


def read_expression_header(root: Path) -> tuple[list[str], list[str], list[str]]:
    """Return (genes, controls, id_columns) without loading the matrix."""
    p = find_expr_file(root)
    if p is None:
        raise FileNotFoundError(f"exprMat_file.csv 不存在于 {root}")
    cols = pd.read_csv(p, nrows=0).columns
    ids = [c for c in ID_COLS if c in cols]
    genes = [c for c in cols if c not in ids and not is_control(c)]
    ctrls = [c for c in cols if is_control(c)]
    return genes, ctrls, ids


def read_expression(root: Path):
    """返回 (counts DataFrame[obs x genes], genes, controls)。

    保留此接口用于小数据与兼容；大数据请用 read_expression_chunked。
    """
    p = find_expr_file(root)
    if p is None:
        raise FileNotFoundError(f"exprMat_file.csv 不存在于 {root}")
    df = pd.read_csv(p, low_memory=False)
    fovs = allowed_fovs_for(root)
    if fovs is not None:
        fc = next((c for c in ("fov", "FOV") if c in df.columns), None)
        if fc is not None:
            df = df[_fov_strings(df[fc]).isin(fovs)].reset_index(drop=True)
    ids = [c for c in ID_COLS if c in df.columns]
    genes = [c for c in df.columns if c not in ids and not is_control(c)]
    ctrls = [c for c in df.columns if is_control(c)]
    return df, genes, ctrls


def read_expression_chunked(root: Path, genes: list[str], ctrls: list[str],
                            chunk_rows: int = 200_000,
                            allowed_fovs: set[str] | None = None):
    """分块读取表达矩阵并直接构造 CSR。

    Args:
        root: 数据集目录。
        genes: 基因列顺序。
        ctrls: 对照列（只累加求和，不进入矩阵）。
        chunk_rows: 每块行数。

    Returns:
        (keys, X, ctrl_sums)：细胞键、CSR 矩阵、每细胞对照计数。

    Raises:
        FileNotFoundError: 找不到 exprMat 文件。
    """
    from scipy import sparse

    p = find_expr_file(root)
    if p is None:
        raise FileNotFoundError(f"exprMat_file.csv 不存在于 {root}")
    if allowed_fovs is None:
        allowed_fovs = allowed_fovs_for(root)

    keys_parts: list[np.ndarray] = []
    blocks: list = []
    ctrl_parts: list[np.ndarray] = []
    fov_col = None
    cid_col = None
    for chunk in pd.read_csv(p, chunksize=chunk_rows, low_memory=False):
        if fov_col is None:
            cols = list(chunk.columns)
            fov_col = next(c for c in ("fov", "FOV") if c in cols)
            cid_col = next(c for c in ("cell_ID", "cell_id", "cell", "Cell") if c in cols)
        fov_norm = _fov_strings(chunk[fov_col])
        if allowed_fovs is not None:
            keep = fov_norm.isin(allowed_fovs)
            if not keep.any():
                continue
            if not keep.all():
                chunk = chunk.loc[keep]
                fov_norm = fov_norm.loc[keep]
        keys_parts.append((fov_norm + "_" +
                           chunk[cid_col].astype(str)).to_numpy())
        blocks.append(sparse.csr_matrix(chunk[genes].to_numpy(dtype=np.float32)))
        if ctrls:
            ctrl_parts.append(chunk[ctrls].sum(axis=1).to_numpy(dtype=np.float32))
        else:
            ctrl_parts.append(np.zeros(len(chunk), dtype=np.float32))
        print(f"[info] 已读 {sum(b.shape[0] for b in blocks):,} 行", flush=True)

    keys = np.concatenate(keys_parts)
    X = sparse.vstack(blocks, format="csr")
    ctrl_sum = np.concatenate(ctrl_parts)
    return keys, X, ctrl_sum


def build_anndata(root: Path, out_h5ad: Path | None = None, strict: bool = True,
                  chunk_rows: int = 200_000):
    import anndata as ad
    from scipy import sparse

    coords, rep = read_cell_coords(root, strict=strict)
    genes, ctrls, _ = read_expression_header(root)

    def _key(frame):
        return (_fov_strings(frame["fov"]) + "_" +
                frame["cell_ID"].astype(str)).to_numpy()

    coords["_key"] = _key(coords)
    order_keys = coords["_key"].to_numpy()

    allowed = set(_fov_strings(coords["fov"])) if "fov" in coords else None
    keys, X, ctrl_sum = read_expression_chunked(root, genes, ctrls, chunk_rows=chunk_rows,
                                                allowed_fovs=allowed)
    # Align expression rows to coordinate order without loading a DataFrame.
    idx = pd.Index(keys).get_indexer(order_keys)
    if (idx < 0).any():
        missing = int((idx < 0).sum())
        raise ValueError(f"{missing} 个细胞在 exprMat 中缺失，无法对齐坐标")
    X = X[idx]
    ctrl_sum = ctrl_sum[idx]
    coords = coords.set_index("_key")

    adata = ad.AnnData(X=X, obs=coords.copy(),
                       var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    adata.obs["n_ctrl"] = ctrl_sum if ctrls else 0
    adata.obsm["spatial"] = coords[["x_um", "y_um"]].to_numpy()
    adata.uns["cosmx"] = {"um_per_px": rep["um_per_px"],
                          "coordinate_convention": rep["convention"]}
    if out_h5ad:
        adata.write_h5ad(out_h5ad, compression="gzip")
        print(f"[done] 写入 {out_h5ad}")
    return adata, rep


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--h5ad", default=None)
    ap.add_argument("--no-strict", action="store_true")
    ap.add_argument("--chunk-rows", type=int, default=200_000)
    args = ap.parse_args()

    root = Path(args.dir).resolve()
    adata, rep = build_anndata(root, Path(args.h5ad) if args.h5ad else None,
                               strict=not args.no_strict,
                               chunk_rows=args.chunk_rows)

    print("===== 坐标校验 =====")
    print(f"细胞数 / FOV        : {rep['n_cells']:,} / {rep['n_fov']}")
    print(f"坐标符号 x / y      : {rep['convention']['sign_x']:+d} / {rep['convention']['sign_y']:+d}"
          f"  (Y 镜像={rep['convention']['y_mirrored']})")
    print(f"像素比例            : {rep['um_per_px']:.4f} µm/px")
    print(f"全局跨度            : {rep['extent_mm']['span_x']:.2f} × {rep['extent_mm']['span_y']:.2f} mm")
    v = rep.get("verify_vs_recorded")
    if v:
        print(f"对比记录坐标        : n={v['n']:,}, 最大 {v['max_px']:.3f} px, P99 {v['p99_px']:.3f} px")
    scov = rep.get("sample_coverage", {})
    if scov.get("available"):
        print(f"样本标注覆盖率      : {scov['coverage'] * 100:.1f}% "
              f"({scov['n_fov_indexed']}/{scov['n_fov_meta']} FOV, {scov['n_cells_unindexed']:,} 细胞无标注)")
        if scov.get("warning"):
            print(f"WARNING: {scov['note']}")
    fvs = rep.get("fov_samples") or {}
    if fvs.get("available"):
        print(f"FOV 样本来源        : {fvs['n_samples']} 个样本 "
              f"({fvs['n_fov_indexed']} FOV 有标注, {fvs['n_fov_unassigned']} FOV 未标注)")
    print(f"矩阵                : {adata.shape[0]:,} cells × {adata.shape[1]:,} genes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
