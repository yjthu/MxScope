"""蛋白分析的任务登记与执行（独立于 RNA 的 run / revision 体系）。

为什么另起一套而不是复用 ``runs`` 表

RNA 的任务是一条带 revision、检查点、阶段事件的流水线；蛋白只有「一次计算
一份产物」这么简单的事。硬塞进 ``runs`` 会带来两个后果：RNA 的任务列表里
混进蛋白任务、蛋白侧被迫继承一堆用不到的字段（阶段条、确认点、revision）。

所以这里用**内存注册表 + 磁盘产物目录**：

* 任务在进程内存里（重启后历史任务不可查，但产物仍在磁盘上）；
* 产物落在 ``runs_protein/<sample>/<job_id>/``，与 RNA 的 ``runs/`` 完全分开；
* 长任务在后台线程跑，前端轮询状态。

这是一次「需求少、交互轻」的取舍：不引入新表、不改 RNA 的迁移，代价是
重启会丢任务列表。真要长期留存，再加一张 ``protein_jobs`` 表也不迟。
"""
from __future__ import annotations

import json
import re
import threading
import time
import uuid
from pathlib import Path
from typing import Any

from cosmx_platform.config import data_root_str, get_settings
from cosmx_platform.services import protein

# 任务表：job_id → 状态字典。模块级变量，随进程存活。
_JOBS: dict[str, dict[str, Any]] = {}
_LOCK = threading.Lock()
_MAX_HISTORY = 60      # 只保留最近这些条，避免内存无限增长

# 内建的两条主流程
TASKS = ("qc", "cluster")

# 扩展分析模块：每条声明脚本、汇总文件名、参数与说明。前端只读这份声明渲染，
# 新增模块不需要改界面——和 RNA 侧 MODULES 的做法一致。
MODULES: dict[str, dict[str, Any]] = {
    "seg_qc": {
        "label": "分割质量核查",
        "label_en": "Segmentation QC",
        # 归「扩展分析」而不是主流程，理由和共现/邻域一致：
        #   · 它不产出任何下游依赖（聚类不读它的结果），跑不跑都不影响分型；
        #   · 它回答的是「边界切得对不对」，是随阈值反复查看的核查，不是一次定稿；
        #   · 只有做卡片时才能在不重开任务的前提下换阈值重跑。
        # 只读蛋白导出里的形态学通道，不涉及任何 RNA 产物。
        "standalone": True,
        "reads": "protein",
        "category": "技术质量",
        "category_en": "Technical quality",
        "script": "protein_seg_qc.py",
        "summary": "seg_summary.json",
        "desc": "用形态学通道（Membrane/DNA）和面积分布查分割：膜信号被摊薄、"
                "细胞大小明显偏离的视野会被挑出来。回答的是「细胞边界切得对不对」，"
                "与抗体强弱无关。",
        "desc_en": "Checks segmentation with the morphology channels (membrane/DNA) "
                   "and cell area, flagging FOVs whose borders look diluted or whose "
                   "cells are clearly the wrong size. It answers whether the cell "
                   "borders were drawn correctly, independently of antibody signal.",
        "params": [
            {"key": "low_ratio", "label": "膜信号偏低阈值(相对中位)", "label_en": "Membrane signal floor (× median)", "default": 0.5},
            {"key": "high_ratio", "label": "面积异常倍数", "label_en": "Abnormal area (× median)", "default": 2.0},
        ],
    },
    "cooccur": {
        "label": "表型共现",
        "label_en": "Phenotype co-expression",
        "category": "表型",
        "category_en": "Phenotype",
        "script": "protein_cooccur.py",
        "summary": "cooc_summary.json",
        "standalone": True,
        "reads": "protein",
        "desc": "哪些抗体在同一个细胞上同时为阳：M2、耗竭 T、检查点双阳这类「状态」，"
                "只看单个抗体的分布是看不出来的。阳性以同型对照的 p99 为界，"
                "排行榜同时给出共阳细胞数和 lift。",
        "desc_en": "Which antibodies are positive on the same cell at once — states "
                   "like M2 macrophages, exhausted T or double-positive checkpoints "
                   "cannot be read off single-marker distributions. Positivity uses "
                   "the isotype p99, and the ranking reports co-positive counts "
                   "together with lift.",
        "params": [
            {"key": "min_pos", "label": "抗体最少阳性细胞", "label_en": "Min positive cells per antibody", "default": 30},
            {"key": "min_co", "label": "一对最少共阳细胞", "label_en": "Min co-positive cells per pair", "default": 15},
            {"key": "top", "label": "矩阵抗体数", "label_en": "Antibodies in matrix", "default": 20},
        ],
    },
    "niche": {
        "label": "空间邻域（niche）",
        "label_en": "Spatial niches",
        "category": "空间",
        "category_en": "Spatial",
        "script": "protein_niche.py",
        "summary": "niche_summary.json",
        "standalone": True,
        "reads": "protein",
        "desc": "一个细胞的邻居都是谁：按抗体阳性把细胞分成上皮 / 免疫 / 基质 / 内皮，"
                "再看每个细胞周围的组成，聚成几种「邻域」，并给出上皮周围免疫细胞的多少"
                "——低了就是免疫进不去。",
        "desc_en": "Who a cell's neighbours are: cells are assigned to epithelial / "
                   "immune / stromal / endothelial compartments by antibody "
                   "positivity, neighbourhood composition is clustered into a few "
                   "niches, and the immune share around epithelium is reported — a "
                   "low value means immune cells are kept out.",
        "params": [
            {"key": "k", "label": "邻域细胞数", "label_en": "Neighbours per cell", "default": 15},
            {"key": "k_niche", "label": "niche 数", "label_en": "Number of niches", "default": 4},
            {"key": "pos_pct", "label": "抗体阳性分位", "label_en": "Positivity percentile", "default": 80.0},
            {"key": "max_fov", "label": "最多用几个视野", "label_en": "Max FOVs used", "default": 60},
        ],
    },
    "ab_stability": {
        "label": "抗体稳定性",
        "label_en": "Antibody stability",
        "category": "技术质量",
        "category_en": "Technical quality",
        "script": "protein_ab_stability.py",
        "summary": "ab_summary.json",
        "standalone": True,          # 只出现在「扩展分析」卡片区，不并入本次提交
        "reads": "protein",
        "desc": "逐个视野看抗体信号是否稳定：整体看起来正常的抗体，也可能在某些"
                "视野系统性偏弱。给漂移榜和 视野 × 抗体 的热图。",
        "desc_en": "Per-FOV stability of each antibody: one that looks fine overall "
                   "can still be systematically weak in specific FOVs. Gives a drift "
                   "ranking and a FOV × antibody heatmap.",
        "params": [
            {"key": "min_cells", "label": "视野最少细胞", "label_en": "Min cells per FOV", "default": 20},
            {"key": "z_cut", "label": "漂移判定 z", "label_en": "Drift z cutoff", "default": 3.0},
        ],
    },
}

MODULES.update({
    "state_score": {
        "label": "细胞状态打分",
        "label_en": "Cell state scoring",
        "category": "表型",
        "category_en": "Phenotype",
        "script": "protein_state_score.py",
        "summary": "state_summary.json",
        "standalone": True,
        "reads": "protein",
        # 需要一次已完成的分型：状态要落在簇与 UMAP 上，自己重算聚类会让
        # 同一份数据的「状态」和「分型」来自两次不同计算
        "needs": "cluster",
        "desc": "把 M2、耗竭 T、检查点双阳、Treg、增殖这些状态落到每个细胞上："
                "分数画到 UMAP 和代表视野，再看各谱系里哪种状态更集中。"
                "聚类沿用你选定的那次分型。",
        "desc_en": "Puts states (M2, exhausted T, checkpoint double-positive, Treg, "
                   "proliferating) on every cell: continuous scores on UMAP and a "
                   "representative FOV, plus a lineage × state heatmap. Scores only — "
                   "clustering comes from the selected run.",
        "params": [
            {"key": "score_cut", "label": "状态判定分（z）",
             "label_en": "State cutoff (z)", "default": 1.0},
            {"key": "min_state_cells", "label": "状态最少细胞",
             "label_en": "Min cells per state", "default": 20},
        ],
    },
    "lineage_ab": {
        "label": "谱系 × 抗体",
        "label_en": "Lineage × antibody",
        "category": "表型",
        "category_en": "Phenotype",
        "script": "protein_lineage_ab.py",
        "summary": "lineage_ab_summary.json",
        "standalone": True,
        "reads": "protein",
        "needs": "cluster",
        "desc": "每个谱系里哪些抗体明显更多见：谱系内阳性率对比全片阳性率，"
                "给出 log2 富集、显著性检验与校正后的 q 值。回答「M2 是不是主要"
                "在基质里」这类问题，和共现互补。",
        "desc_en": "Which antibodies are over-represented in each lineage: positivity "
                   "inside the lineage vs the whole section, log2 enrichment with "
                   "Fisher tests and BH correction. Complements co-expression.",
        "params": [
            {"key": "min_cells", "label": "谱系最少细胞",
             "label_en": "Min cells per lineage", "default": 30},
            {"key": "min_pos", "label": "抗体最少阳性细胞",
             "label_en": "Min positive cells per antibody", "default": 10},
        ],
    },
    "fov_types": {
        "label": "视野分型",
        "label_en": "FOV types",
        "category": "空间",
        "category_en": "Spatial",
        "script": "protein_fov_types.py",
        "summary": "fov_types_summary.json",
        "standalone": True,
        "reads": "protein",
        # 逐视野的：FOV 可能上千个，必须支持只算指定视野
        "fov_select": True,
        "desc": "按每个视野的组成和细胞密度，把视野分成几类（肿瘤实性、间质、"
                "免疫浸润…），看这批切片里有几种「区域」。视野多时只算细胞最多的"
                "前若干个，也可以指定具体视野。",
        "desc_en": "Clusters FOVs by compartment composition and density into a few "
                   "tile types (tumour / stromal / immune-rich). With many FOVs only "
                   "the densest are used by default; specific FOVs can be selected.",
        "params": [
            {"key": "k", "label": "视野类型数", "label_en": "FOV types", "default": 3},
            {"key": "min_cells", "label": "视野最少细胞",
             "label_en": "Min cells per FOV", "default": 40},
            {"key": "max_fov", "label": "最多用几个视野",
             "label_en": "Max FOVs", "default": 200},
            {"key": "pos_pct", "label": "抗体阳性分位",
             "label_en": "Positivity percentile", "default": 80.0},
        ],
    },
    "compare": {
        "label": "任务间构成对比",
        "label_en": "Job composition compare",
        "category": "对比",
        "category_en": "Comparison",
        "script": "protein_compare.py",
        "summary": "compare_summary.json",
        "standalone": True,
        "reads": "protein",
        "needs": "jobs2",
        "desc": "两次分型的谱系构成并排比较：差多少、是否超出抽样波动、整体构成"
                "本身有没有不同。回答「处理组比对照组少了哪类细胞」。",
        "desc_en": "Side-by-side lineage composition of two clustering runs: "
                   "differences, two-proportion tests with BH correction and an "
                   "overall chi-square. No re-clustering.",
        "params": [
            {"key": "min_cells", "label": "最少细胞", "label_en": "Min cells",
             "default": 20},
        ],
    },
})

# 需要「先有一次分型」或「两个任务」的模块：_execute 里解析成目录参数
NEEDS_CLUSTER = {k for k, v in MODULES.items() if v.get("needs") == "cluster"}
NEEDS_JOBS2 = {k for k, v in MODULES.items() if v.get("needs") == "jobs2"}


# 蛋白导出的判据：表头列数。RNA 的 1K panel 也有 1000+ 列，蛋白 panel 通常
# 不超过 70 列（64 抗体 + 同型 + 通道）。用列数比用文件名稳：客户导出的
# 文件名花样很多，但列数是面板规模决定的。
_MAX_PROTEIN_COLS = 300


def default_runs_root() -> Path:
    """默认根目录：``<platform>/runs_protein``。"""
    return Path(get_settings().home) / "runs_protein"


def runs_root() -> Path:
    """蛋白产物根目录：与 RNA 的 runs/ 并列但互不干扰。

    允许像 RNA 那样改到别的盘（界面设置 ``protein_runs_root``）；只影响之后
    新跑的任务，旧任务的产物仍在原根下，由 :func:`runs_roots` 兜底扫到。
    """
    from cosmx_platform.config import load_ui_settings

    s = get_settings()
    override = str(load_ui_settings(s).get("protein_runs_root") or "").strip()
    root = Path(override).expanduser() if override else default_runs_root()
    root.mkdir(parents=True, exist_ok=True)
    return root


def runs_roots() -> list[Path]:
    """当前根 + 默认根（去重）。

    换过输出目录后，旧任务还在原目录里；只扫当前根会让历史凭空消失。
    """
    cur = runs_root()
    out = [cur]
    dflt = default_runs_root()
    try:
        same = cur.resolve() == dflt.resolve()
    except OSError:
        same = str(cur) == str(dflt)
    if not same:
        out.append(dflt)
    return out


def _header_columns(p: Path) -> list[str]:
    """只读表头，用来判断这是不是蛋白导出。"""
    import gzip
    try:
        if p.suffix == ".gz":
            with gzip.open(p, "rt", encoding="utf-8-sig", errors="replace") as f:
                head = f.readline()
        else:
            with p.open("r", encoding="utf-8-sig", errors="replace") as f:
                head = f.readline()
    except Exception:  # noqa: BLE001 - 读不了就当不是蛋白
        return []
    return [c.strip() for c in head.rstrip("\n").split(",") if c.strip()]


_CELLCOUNT_CACHE: dict[str, int] = {}


def _organism_from_meta(meta: Path | None) -> str:
    """从 metadata 的文本列里找物种线索。

    蛋白导出的 ``Run_Tissue_name`` 常常写着 "Human Protein Immuno-oncology"
    或 "Mouse ..."；这比目录名可靠（目录名是用户起的）。只看表头 + 第一行，
    不读整张表。
    """
    if meta is None or not meta.exists():
        return ""
    try:
        import csv
        import gzip
        op = gzip.open if meta.suffix == ".gz" else open
        with op(meta, "rt", encoding="utf-8-sig", errors="replace") as f:
            rd = csv.reader(f)
            head = next(rd, [])
            row = next(rd, [])
        for col, val in zip(head, row):
            lc = f"{col} {val}".lower()
            if any(k in lc for k in ("human", "homo sapiens", "hs_")):
                return "human"
            if any(k in lc for k in ("mouse", "mus musculus", "mm_")):
                return "mouse"
    except Exception:      # noqa: BLE001 - 读不到就当没有线索
        return ""
    return ""


def _count_cells(meta: Path | None) -> int:
    """metadata 的行数 = 细胞数。按 路径+mtime 缓存，扫描目录时不重复数几万行。"""
    if meta is None:
        return 0
    key = f"{meta}|{meta.stat().st_mtime if meta.exists() else 0}"
    if key in _CELLCOUNT_CACHE:
        return _CELLCOUNT_CACHE[key]
    n = 0
    try:
        import gzip
        op = gzip.open if meta.suffix == ".gz" else open
        with op(meta, "rt", encoding="utf-8-sig", errors="replace") as f:
            n = max(0, sum(1 for _ in f) - 1)
    except Exception:      # noqa: BLE001 - 数不出来就当 0，不影响能不能分析
        n = 0
    _CELLCOUNT_CACHE[key] = n
    return n


def looks_like_protein(folder: Path) -> dict[str, Any]:
    """判断一个目录是不是蛋白导出，并给出理由（目录不存在也算「不是」）。"""
    folder = Path(folder)
    if not folder.is_dir():
        return {"path": str(folder), "has_expr": False, "has_meta": False,
                "n_cols": 0, "reason": f"目录不存在：{folder}"}
    files = protein.find_bundle(folder)
    expr = files.get("expr")
    subset = protein.read_subset(folder)
    info: dict[str, Any] = {
        "path": str(folder),
        "has_expr": expr is not None,
        "has_meta": files.get("meta") is not None,
        "n_cols": 0,
        "reason": "",
        "split_child": bool(subset),
        "parent_path": str(subset.get("parent_dir") or "") if subset else "",
        "display_name": (
            str((subset.get("sample") or {}).get("sample_id") or "") if subset else ""
        ) or folder.name,
    }
    if expr is None:
        info["reason"] = "没有表达矩阵文件"
        return info
    cols = _header_columns(Path(str(expr)))
    info["n_cols"] = len(cols)
    if not cols:
        info["reason"] = "表头读不出来"
        return info
    if len(cols) > _MAX_PROTEIN_COLS:
        info["reason"] = (f"{len(cols)} 列，超过蛋白面板规模"
                          f"（≤{_MAX_PROTEIN_COLS}），看起来是 RNA 导出")
        return info
    markers = protein.classify_markers([c for c in cols
                                        if c.lower() not in
                                        ("fov", "cell_id", "cell", "slides")])
    if not markers["analytes"]:
        info["reason"] = "没有识别出抗体列"
        return info
    notes: list[str] = []
    if files.get("meta") is None:
        # 坐标来自 metadata：缺了它 QC 照样能跑，但没有空间图、也没有逐 FOV 统计
        notes.append(
            "缺少 metadata 文件：可以跑抗体检出率与同型背景，但无法生成空间图与"
            "逐 FOV 统计（坐标来自 metadata 的 CenterX/Y_local_px）。")
    if files.get("fov") is None:
        notes.append("缺少 fov_positions：FOV 级统计仍可做（按 metadata 的 fov 列），"
                     "全片拼接示意会退化为按 FOV 网格排列。")
    try:
        from cosmx_platform.services.ingest_catalog import infer_organism, infer_tissue
        organism = _organism_from_meta(files.get("meta")) or infer_organism(folder.name)
        tissue = infer_tissue(folder.name)
        if not tissue and subset:
            tissue = infer_tissue(Path(str(subset.get("parent_dir") or "")).name)
    except Exception:      # noqa: BLE001 - 推断失败不影响可用性
        organism, tissue = "", ""
    info.update({
        "reason": "ok",
        # 文件是不是就在这个目录里（而不是在子目录）：扫描时要靠它把
        # 「样本目录」与「样本目录的上几级 run 目录」区分开
        "direct": bool(expr) and (
            Path(str(expr)).resolve().parent == folder.resolve() or bool(subset)),
        "tissue": tissue,
        "organism": organism,
        "panel": f"{len(markers['analytes'])}-plex",
        "n_cells": _count_cells(files.get("meta")),
        "notes": notes,
        "has_meta": files.get("meta") is not None,
        "has_fov": files.get("fov") is not None,
        "n_analytes": len(markers["analytes"]),
        "n_isotypes": len(markers["isotypes"]),
        "n_channels": len(markers["channels"]),
        "sample": folder.name,
    })
    try:
        from cosmx_platform.services import protein_fov
        fs = [] if subset else protein_fov.index_samples(folder)
    except Exception:  # noqa: BLE001 - advisory metadata only
        fs = []
    info["n_fov_samples"] = len(fs)
    info["fov_samples"] = fs
    return info


def enrich_samples(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Attach FOV-tree metadata (parent/children/pending/display names) to rows.

    Protein samples are path-based, so parent/child relationships come from the
    ``_fov_subset.json`` manifests created by the shared splitter.  Children of a
    split that still awaits registration are hidden until confirmed.
    """
    from cosmx_platform.services import protein_fov

    enriched: list[dict[str, Any]] = []
    for raw in rows:
        r = dict(raw)
        path = Path(str(r.get("path") or ""))
        r["path_key"] = _registry_key(str(path))
        man = protein.read_subset(path)
        if man:
            parent_path = str(man.get("parent_dir") or "")
            r["split_child"] = True
            r["parent_path"] = parent_path
            r["parent_key"] = _registry_key(parent_path) if parent_path else ""
            r["display_name"] = (
                str((man.get("sample") or {}).get("sample_id") or "").strip()
                or path.name
            )
        else:
            r["split_child"] = False
            r["parent_path"] = ""
            r["parent_key"] = ""
            r["display_name"] = str(r.get("display_name") or path.name)
        r["split_children"] = []
        r["pending_split"] = bool(
            (not r["split_child"]) and protein_fov.has_pending_split(path))
        enriched.append(r)

    children_by_parent: dict[str, list[str]] = {}
    for r in enriched:
        if r.get("split_child") and r.get("parent_key"):
            children_by_parent.setdefault(str(r["parent_key"]), []).append(
                str(r.get("path") or ""))
    out: list[dict[str, Any]] = []
    for r in enriched:
        if r.get("split_child"):
            if r.get("parent_path") and protein_fov.has_pending_split(
                    Path(str(r["parent_path"]))):
                continue
        else:
            r["split_children"] = sorted(
                str(p) for p in children_by_parent.get(str(r["path_key"]), []))
        out.append(r)
    return out


def scan_samples(root: str | Path | None = None,
                 max_depth: int = 3) -> list[dict[str, Any]]:
    """在数据根目录下找可分析的蛋白样本（深度有限，避免扫全盘）。"""
    base = Path(root or data_root_str())
    if not base.is_dir():
        return []
    out: list[dict[str, Any]] = []
    for cur, dirs, _files in _walk(base, max_depth):
        info = looks_like_protein(cur)
        if info["reason"] == "ok":
            out.append(info)
    # find_bundle 是递归查找，于是「样本目录」和它的上级目录都会命中。列给用户
    # 看的应该是真正的样本目录（文件就在它里面）：CosMx 的导出是
    # ``<run>/flatFiles/<sample>/``，只按「最外层」挑会把 row 的名字写成
    # flatFiles，细胞数也来自整批文件。
    direct = [x for x in out if x.get("direct")]
    pool = direct or out
    paths = {x["path"] for x in pool}
    top = [x for x in pool if str(Path(x["path"]).parent) not in paths]
    top.sort(key=lambda x: x["path"])
    return enrich_samples(top)


def import_zip(zip_path: Path, name: str = "", overwrite: bool = False) -> dict[str, Any]:
    """把蛋白导出的压缩包解到 ``<数据根>/_protein_uploads/<name>/``。

    刻意**不复用** RNA 的 ``import_zip``：那个会把目录当数据集去描述基因数、
    登记样本，而蛋白目录没有 RNA 表达矩阵，硬套只会得到一堆空字段。这里只做
    三件事：防路径穿越、只认一层顶层目录、解压后用 ``looks_like_protein`` 验证。

    Raises:
        ValueError: 不是 zip / 目录名非法 / 已存在且未勾覆盖 / 解压后不是蛋白导出。
    """
    import zipfile

    zip_path = Path(zip_path)
    if not zip_path.is_file():
        raise ValueError(f"压缩包不存在：{zip_path}")
    base_root = Path(data_root_str()) / "_protein_uploads"
    base_root.mkdir(parents=True, exist_ok=True)

    with zipfile.ZipFile(zip_path) as zf:   # 坏包会抛 BadZipFile，由调用方转 400
        members = [i for i in zf.infolist() if not i.is_dir()]
        if not members:
            raise ValueError("压缩包里没有文件")
        tops = {Path(i.filename).parts[0] for i in members
                if len(Path(i.filename).parts) > 1}
        flat = [i for i in members if len(Path(i.filename).parts) == 1]
        if flat:
            target_name = name or zip_path.stem
            rels = [Path(i.filename) for i in members]
        else:
            if len(tops) != 1:
                raise ValueError(
                    "压缩包里有多层目录但没有单一数据集文件夹；请只压缩一个"
                    "蛋白导出目录（内含 *proteinExpr*/exprMat + metadata）")
            target_name = name or tops.pop()
            rels = [Path(*Path(i.filename).parts[1:]) for i in members]

        safe = re.sub(r"[^\w\- .]", "", str(target_name)).strip(" ._")[:80]
        if not safe:
            raise ValueError("无法从压缩包推断数据集名称，请显式指定 name")
        dest = (base_root / safe).resolve()
        if dest.exists() and any(dest.iterdir()) and not overwrite:
            raise ValueError(f"目录已存在：{dest}。换个名字或勾选「覆盖同名目录」")
        dest.mkdir(parents=True, exist_ok=True)

        for info, rel in zip(members, rels):
            target = (dest / rel).resolve()
            if dest != target and dest not in target.parents:
                raise ValueError(f"非法解压路径：{info.filename}")
            target.parent.mkdir(parents=True, exist_ok=True)
            with zf.open(info) as src, open(target, "wb") as dst:
                while True:
                    chunk = src.read(1024 * 1024)
                    if not chunk:
                        break
                    dst.write(chunk)

    info = looks_like_protein(dest)
    if info["reason"] != "ok":
        raise ValueError(
            f"压缩包解出来的目录不是蛋白导出：{info['reason']}。"
            "蛋白导出应含 *proteinExpr*/exprMat（几十列抗体的表）与 metadata。")
    info["path"] = str(dest)
    info["n_files"] = len(members)
    return info


def _walk(base: Path, max_depth: int):
    depth0 = len(base.parts)
    for cur, dirs, files in _os_walk(base):
        if len(Path(cur).parts) - depth0 >= max_depth:
            dirs[:] = []
        yield Path(cur), dirs, files


# ---- 蛋白样本注册表 -------------------------------------------------------
# 和 RNA 的样本库同一个道理：扫到一次就该留在列表里。早先扫描只是「本次目录的
# 一份快照」，换个目录再扫，上一个样本就从界面上消失了（还会连带把「当前选用」
# 换掉），看起来像被覆盖。这里把扫到的样本路径记进平台 UI 设置，重启后仍在。

_REGISTRY_KEY = "protein_samples"


def _registry_key(p: str) -> str:
    """按解析后的路径去重（Windows 下不分大小写）。"""
    try:
        return str(Path(p).expanduser().resolve()).lower()
    except OSError:
        return str(p).strip().lower()


def registry_paths() -> list[str]:
    from cosmx_platform.config import load_ui_settings
    raw = load_ui_settings().get(_REGISTRY_KEY) or []
    if not isinstance(raw, list):
        return []
    return [str(p) for p in raw if str(p or "").strip()]


def save_registry(paths: list[str]) -> list[str]:
    from cosmx_platform.config import save_ui_settings
    seen: set[str] = set()
    out: list[str] = []
    for p in paths:
        s = str(p or "").strip()
        if not s:
            continue
        k = _registry_key(s)
        if k in seen:
            continue
        seen.add(k)
        out.append(s)
    save_ui_settings({_REGISTRY_KEY: out})
    return out


def register_samples(paths: list[str]) -> list[str]:
    """把若干样本目录加进注册表（重复的按路径去重，不换位置）。"""
    return save_registry(registry_paths() + [str(p) for p in paths])


def unregister_sample(path: str) -> list[str]:
    k = _registry_key(path)
    return save_registry([p for p in registry_paths() if _registry_key(p) != k])


def registry_rows() -> list[dict[str, Any]]:
    """返回注册表里仍然有效的蛋白样本（目录没了/不再是蛋白导出就自动剔除）。"""
    rows: list[dict[str, Any]] = []
    keep: list[str] = []
    for p in registry_paths():
        d = Path(p).expanduser()
        if not d.is_dir():
            continue
        info = looks_like_protein(d)
        if info.get("reason") != "ok":
            continue
        info["source"] = "registry"
        rows.append(info)
        keep.append(p)
    if len(keep) != len(registry_paths()):
        save_registry(keep)
    return enrich_samples(rows)


def _os_walk(base: Path):
    import os
    return os.walk(base)


def _hidden_path() -> Path:
    return runs_root() / ".hidden_jobs.json"


def _hidden_map() -> dict[str, list[str]]:
    """隐藏清单分两类：``bulk`` 是「隐藏已结束」批量藏起来的（可恢复），
    ``row`` 是单行「移出列表」删掉的（永久，恢复不该把它复活）。"""
    p = _hidden_path()
    if not p.is_file():
        return {"bulk": [], "row": []}
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except Exception:      # noqa: BLE001 - 坏文件当空
        return {"bulk": [], "row": []}
    if isinstance(data, list):          # 旧格式：一条平铺列表，全部当 bulk
        return {"bulk": [str(x) for x in data], "row": []}
    return {"bulk": [str(x) for x in data.get("bulk") or []],
            "row": [str(x) for x in data.get("row") or []]}


def hidden_ids() -> set[str]:
    m = _hidden_map()
    return set(m["bulk"]) | set(m["row"])


def _save_hidden_map(m: dict[str, list[str]]) -> None:
    try:
        _hidden_path().write_text(
            json.dumps({"bulk": sorted(set(m["bulk"])),
                        "row": sorted(set(m["row"]))},
                       ensure_ascii=False, indent=2), encoding="utf-8")
    except OSError:
        pass


def _save_hidden(ids: set[str]) -> None:
    """兼容旧调用：整体替换成 bulk（单行删除请用 forget 的 row 通道）。"""
    _save_hidden_map({"bulk": sorted(ids), "row": []})


def scan_history(limit: int = 20) -> list[dict[str, Any]]:
    """从磁盘反推历史任务。

    任务表只在内存里，服务重启就没了；但产物还在 ``runs_protein/<样本>/<job>``。
    页面上「最近的任务」若只读内存，重启后会一片空白，用户会以为结果丢了。
    这里扫目录并读各自的 summary 补齐状态与任务类型。
    """
    rows: list[dict[str, Any]] = []
    skip = hidden_ids()
    seen: set[str] = set()
    job_dirs: list[Path] = []
    for root in runs_roots():
        if not root.is_dir():
            continue
        for sample_dir in sorted(root.iterdir()):
            if not sample_dir.is_dir() or sample_dir.name.startswith("."):
                continue
            for job_dir in sorted(sample_dir.iterdir()):
                if not job_dir.is_dir() or job_dir.name in skip or job_dir.name in seen:
                    continue
                seen.add(job_dir.name)
                job_dirs.append(job_dir)

    for job_dir in job_dirs:
        sample_dir = job_dir.parent
        meta = {}
        mj = job_dir / "job.json"
        if mj.is_file():
            try:
                meta = json.loads(mj.read_text(encoding="utf-8"))
            except Exception:      # noqa: BLE001 - 坏文件不该毁掉整段历史
                meta = {}
        tasks = [t for t in list(TASKS) + list(MODULES)
                 if (job_dir / t).is_dir() and any((job_dir / t).iterdir())]
        if meta.get("tasks"):
            # 只保留认识的 id，但主流程和扩展模块都要认：早先只过 TASKS，
            # 于是 tasks=["qc","seg_qc"] 会被削成 ["qc"]，seg_qc 失败也显示 DONE。
            known = [t for t in meta["tasks"] if t in TASKS or t in MODULES]
            tasks = known or tasks
        # 一个产物都没写出来的失败任务也要留：否则「为什么失败」在列表里
        # 完全找不到（job.json 里有 status/error，读出来即可）
        if not tasks and not mj.is_file():
            continue
        summary_files = {"qc": "protein_summary.json",
                         "cluster": "protein_cluster_summary.json"}
        for mid, spec in MODULES.items():
            summary_files[mid] = spec["summary"]
        def _summary_ok(path: Path) -> bool:
            """有 summary 文件不等于跑成功：脚本在数据不合格时也会写一份
            ``{"error": ...}`` 的 summary。"""
            if not path.is_file():
                return False
            try:
                data = json.loads(path.read_text(encoding="utf-8"))
            except Exception:      # noqa: BLE001 - 坏 summary 当未完成
                return False
            return not data.get("error") and data.get("status") != "UNAVAILABLE"

        done = bool(tasks) and all(_summary_ok(job_dir / t / summary_files[t])
                                   for t in tasks)
        try:
            ts = meta.get("created_at") or time.strftime(
                "%Y-%m-%dT%H:%M:%S", time.localtime(job_dir.stat().st_mtime))
        except OSError:
            ts = ""
        rows.append({
            "job_id": job_dir.name,
            "label": meta.get("label", ""),
            "sample": meta.get("sample") or sample_dir.name,
            "sample_path": meta.get("sample_path", ""),
            "tasks": tasks,
            "params": meta.get("params", {}),
            "status": (meta["status"] if meta.get("status") in
                       ("FAILED", "RUNNING", "QUEUED")
                       else ("DONE" if done else "UNKNOWN")),
            "output_dir": str(job_dir),
            "created_at": ts,
            "error": meta.get("error", ""),
            "steps": {},
            "from_disk": True,
        })
    rows.sort(key=lambda j: j.get("created_at", ""), reverse=True)
    return rows[:limit]


def _scope_ok(job: dict[str, Any], scope: str) -> bool:
    """主线任务（qc/cluster）与扩展模块任务要分开列，和 RNA 的
    ④ 任务 / ⑤ 执行记录 两个列表对齐。"""
    tasks = set(job.get("tasks") or [])
    if scope == "main":
        return bool(tasks & set(TASKS))
    if scope == "module":
        return bool(tasks & set(MODULES))
    return True


def list_jobs(limit: int = 20, scope: str = "all") -> list[dict[str, Any]]:
    """内存中的任务（含运行中的），并用磁盘历史补齐重启前的记录。

    Args:
        scope: ``all`` / ``main``（qc、cluster）/ ``module``（扩展模块）。
    """
    with _LOCK:
        live = {j["job_id"]: dict(j) for j in _JOBS.values()}
    merged = dict(live)
    # 过滤后再截断：先按 limit 截会把某一类任务挤掉
    for j in scan_history(limit=500):
        merged.setdefault(j["job_id"], j)     # 内存里的状态更新，优先
    rows = sorted(merged.values(), key=lambda j: j.get("created_at", ""),
                  reverse=True)
    rows = [j for j in rows if _scope_ok(j, scope)]
    return rows[:limit]


def get_job(job_id: str) -> dict[str, Any] | None:
    """取一个任务：先查内存，再退回磁盘历史。

    只查内存的话，重启前的任务在详情页、/cells、打包、清除这些接口上全是 404
    ——产物明明还在，界面却打不开。
    """
    with _LOCK:
        j = _JOBS.get(job_id)
    if j:
        return dict(j)
    for row in scan_history(limit=500):
        if row["job_id"] == job_id:
            return row
    return None


def start(sample_path: str, tasks: list[str],
          params: dict[str, Any] | None = None) -> dict[str, Any]:
    """登记并异步执行一次蛋白分析。

    Args:
        sample_path: 蛋白导出目录。
        tasks: ``qc`` 与/或 ``cluster``。
        params: 传给各脚本的参数（method/resolution/min_score/…）。

    Raises:
        ValueError: 目录不可用、任务类型非法。
    """
    folder = Path(sample_path)
    if not folder.is_dir():
        raise ValueError(f"目录不存在：{sample_path}")
    info = looks_like_protein(folder)
    if info["reason"] != "ok":
        raise ValueError(f"这个目录不是可用的蛋白导出：{info['reason']}")
    from cosmx_platform.services import protein_fov

    if protein_fov.has_pending_split(folder):
        raise ValueError(
            "该蛋白样本的 FOV 拆分待确认注册：请先确认样本注册，或改用拆分后的子样本")
    _kids = protein_fov.existing_children(folder)
    if _kids:
        raise ValueError(
            f"这个蛋白目录含 {len(_kids)} 个 FOV 子样本，请选用拆分后的子样本分析")
    if protein_fov.needs_split(folder):
        raise ValueError(
            "这个蛋白目录含多个 FOV 样本（FOVindexing.csv），请先扫描或导入 FOV 样本信息表确认拆分")
    tasks = [t for t in (tasks or []) if t]
    allowed = list(TASKS) + list(MODULES)
    bad = [t for t in tasks if t not in allowed]
    if bad or not tasks:
        raise ValueError(f"任务类型只能是 {'/'.join(allowed)}，收到：{tasks or '空'}")

    job_id = uuid.uuid4().hex[:12]
    out_dir = runs_root() / info["sample"] / job_id
    for t in tasks:
        (out_dir / t).mkdir(parents=True, exist_ok=True)
    label = str((params or {}).get("label") or "").strip()[:60]
    job = {
        "job_id": job_id,
        "label": label,
        "sample": info["sample"],
        "sample_path": str(folder),
        "n_analytes": info.get("n_analytes", 0),
        "tasks": tasks,
        "params": params or {},
        "status": "QUEUED",
        "output_dir": str(out_dir),
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "error": "",
        "steps": {},
    }
    with _LOCK:
        _JOBS[job_id] = job
        if len(_JOBS) > _MAX_HISTORY:
            for old in sorted(_JOBS.values(), key=lambda j: j["created_at"])[
                    :len(_JOBS) - _MAX_HISTORY]:
                _JOBS.pop(old["job_id"], None)
    try:   # 落盘一份任务元数据：历史回扫时名称/参数都还在
        (out_dir / "job.json").write_text(
            json.dumps({k: job[k] for k in
                        ("job_id", "label", "sample", "sample_path", "tasks",
                         "params", "created_at")}, ensure_ascii=False, indent=2),
            encoding="utf-8")
    except OSError:
        pass
    threading.Thread(target=_execute, args=(job_id,), daemon=True).start()
    return get_job(job_id) or job


def _conda_env() -> dict[str, str]:
    import os
    env = os.environ.copy()
    env.setdefault("PYTHONUTF8", "1")
    env.setdefault("PYTHONIOENCODING", "utf-8")
    return env


def _job_dir(job_id: Any) -> Path | None:
    """任务 id → 产物目录（存在才算数）。"""
    if job_id in (None, ""):
        return None
    j = get_job(str(job_id))
    if not j:
        return None
    d = Path(j["output_dir"])
    return d if d.is_dir() else None


def _latest_cluster_dir(sample_path: str, sample_name: str = "") -> Path | None:
    """同一份导出里最近一次跑成功、且真有细胞表的分型任务。

    卡片默认用它：用户不用先记住 job id 才能算状态分。找不到就让任务失败并
    说清楚缺什么，而不是静默换一份别的数据。
    """
    try:
        target = Path(sample_path).resolve()
    except OSError:
        target = Path(sample_path)
    rows = []
    for j in list_jobs(limit=500):
        if j.get("status") != "DONE" or "cluster" not in (j.get("tasks") or []):
            continue
        sp = j.get("sample_path") or ""
        try:
            same = Path(sp).resolve() == target
        except OSError:
            same = sp == str(sample_path)
        # 老任务的 job.json 里没有 sample_path：按样本名兜底匹配，
        # 否则「自动挑最近一次分型」对历史任务永远失效
        if not same and not sp and sample_name:
            same = str(j.get("sample") or "") == sample_name
        if not same:
            continue
        d = Path(j["output_dir"]) / "cluster"
        if (d / "protein_cells.csv").is_file():
            rows.append((j.get("created_at", ""), d))
    rows.sort(reverse=True)
    return rows[0][1] if rows else None


def _save_job_meta(job: dict[str, Any]) -> None:
    """把状态与错误也写进 job.json：失败任务没有产物，只有这份元数据能解释原因。"""
    try:
        out = Path(job["output_dir"])
        (out / "job.json").write_text(
            json.dumps({k: job.get(k) for k in
                        ("job_id", "label", "sample", "sample_path", "tasks",
                         "params", "created_at", "status", "error")},
                       ensure_ascii=False, indent=2), encoding="utf-8")
    except (OSError, KeyError):
        pass


def _execute(job_id: str) -> None:
    from cosmx_platform.services.runner import AnalysisRunner

    with _LOCK:
        job = _JOBS.get(job_id)
    if not job:
        return
    job["status"] = "RUNNING"
    out_dir = Path(job["output_dir"])
    runner = AnalysisRunner()
    steps: dict[str, Any] = {}
    try:
        for task in job["tasks"]:
            p = dict(job.get("params") or {})
            if task == "qc":
                args = ["--dir", job["sample_path"], "--out", str(out_dir / "qc")]
                if p.get("max_cells"):
                    args += ["--max-cells", str(int(p["max_cells"]))]
                if p.get("threshold_percentile"):
                    args += ["--threshold-percentile",
                             str(float(p["threshold_percentile"]))]
            elif task in MODULES:      # 扩展模块：按声明拼参数
                spec = MODULES[task]
                args = ["--dir", job["sample_path"], "--out", str(out_dir / task)]
                needs = spec.get("needs")
                if needs == "cluster":
                    base = _job_dir(p.get("job_id"))
                    cdir = (base / "cluster") if base else _latest_cluster_dir(
                        job["sample_path"], job.get("sample", ""))
                    if not cdir or not (Path(cdir) / "protein_cells.csv").is_file():
                        raise ValueError(
                            "这个模块要基于一次已完成的分型：先跑一次「聚类与分型」，"
                            "或在卡片里指定一个分型任务。")
                    args += ["--cluster-dir", str(cdir)]
                elif needs == "jobs2":
                    if str(p.get("job_a") or "") == str(p.get("job_b") or ""):
                        raise ValueError("对比需要两个不同的任务；现在 A 和 B 是同一个。")
                    da, db = _job_dir(p.get("job_a")), _job_dir(p.get("job_b"))
                    if not da or not db:
                        raise ValueError("这个模块要选两个已完成的任务。")
                    args += ["--a", str(da), "--b", str(db),
                             "--name-a", (get_job(str(p["job_a"])) or {}).get("label")
                             or str(p["job_a"])[:8],
                             "--name-b", (get_job(str(p["job_b"])) or {}).get("label")
                             or str(p["job_b"])[:8]]
                for one in spec.get("params") or []:
                    if one.get("key") in ("job_id", "job_a", "job_b"):
                        continue          # 上面已解析成目录
                    v = p.get(one["key"])
                    if v in (None, ""):
                        continue
                    args += ["--" + one["key"].replace("_", "-"), str(v)]
                if spec.get("fov_select") and p.get("fovs"):
                    # 视野多时要能只算指定的几个：--fovs 不是声明参数，
                    # 必须单独透传，否则前端填了也不会生效
                    args += ["--fovs", str(p["fovs"])]
                if p.get("max_cells"):
                    args += ["--max-cells", str(int(p["max_cells"]))]
            else:
                args = ["--dir", job["sample_path"],
                        "--out", str(out_dir / "cluster"),
                        "--method", str(p.get("method") or "arcsinh"),
                        "--resolution", str(float(p.get("resolution", 1.0))),
                        "--min-score", str(float(p.get("min_score", 0.3))),
                        "--min-margin", str(float(p.get("min_margin", 0.15))),
                        "--min-abs-score", str(float(p.get("min_abs_score", 0.2))),
                        "--n-pcs", str(int(p.get("n_pcs", 20))),
                        "--seed", str(int(p.get("seed", 0)))]
                if p.get("max_cells"):
                    args += ["--max-cells", str(int(p["max_cells"]))]
            script = {"qc": "protein_qc.py",
                      "cluster": "protein_cluster.py"}.get(task) \
                or MODULES[task]["script"]
            res = runner.execute(script, args, timeout=3600)
            steps[task] = {"ok": bool(res.ok), "code": res.returncode}
            if not res.ok:
                job["error"] = (res.stderr or res.stdout or "")[-1200:]
                job["status"] = "FAILED"
                job["steps"] = steps
                _save_job_meta(job)
                return
        job["status"] = "DONE"
        job["steps"] = steps
        _save_job_meta(job)
    except Exception as exc:  # noqa: BLE001 - 后台线程不能把服务带走
        job["status"] = "FAILED"
        job["error"] = f"{type(exc).__name__}: {exc}"[:1200]
        job["steps"] = steps
        _save_job_meta(job)


def summary_names() -> dict[str, str]:
    """任务 id → 汇总文件名（主流程与模块都在这里，接口和智能体共用一份）。"""
    names = {"qc": "protein_summary.json", "cluster": "protein_cluster_summary.json"}
    for mid, spec in MODULES.items():
        names[mid] = spec["summary"]
    return names


def job_payload(job_id: str) -> dict[str, Any] | None:
    """任务的完整视图：元数据 + 产物清单 + 各任务的 summary。

    页面接口与智能体工具都读这一份，避免两处各自拼装导致字段不一致。
    """
    job = get_job(job_id)
    if not job:
        return None
    job = dict(job)
    job["files"] = job_files(job_id)
    names = summary_names()
    summary: dict[str, Any] = {}
    for task in job.get("tasks") or []:
        p = Path(job["output_dir"]) / task / names.get(task, "summary.json")
        if not p.is_file():
            continue
        try:
            summary[task] = json.loads(p.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
    job["summary"] = summary
    return job


def job_files(job_id: str) -> dict[str, list[str]]:
    """列出某任务的产物（按 qc / cluster 分组）。

    JSON（任务元数据/汇总/参数）是内部文件，不进入网页文件清单与下载包。
    """
    job = get_job(job_id)
    if not job:
        return {}
    out: dict[str, list[str]] = {}
    for task in (job.get("tasks") or TASKS):
        d = Path(job["output_dir"]) / task
        if d.is_dir():
            out[task] = sorted(p.name for p in d.iterdir()
                               if p.is_file() and p.suffix.lower() != ".json")
    return out


def trash_root() -> Path:
    """平台回收站：与 RNA 的 ``runs/.trash`` 同一个理念，各存各的。"""
    root = runs_root() / ".trash"
    root.mkdir(parents=True, exist_ok=True)
    return root


def package(job_id: str) -> Path:
    """把一次任务的全部可见产物打成一个 ZIP（图 + 表；内部 JSON 不打包）。"""
    import zipfile

    job = get_job(job_id) or next(
        (j for j in scan_history(limit=500) if j["job_id"] == job_id), None)
    if not job:
        raise ValueError("任务不存在")
    base = Path(job["output_dir"])
    if not base.is_dir():
        raise ValueError("产物目录不存在（可能已被清除）")
    out_dir = runs_root() / job["sample"]
    out_dir.mkdir(parents=True, exist_ok=True)
    zpath = out_dir / f"{job_id}_protein_results.zip"
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(base.rglob("*")):
            if p.is_file() and p.suffix.lower() != ".json":
                zf.write(p, p.relative_to(base).as_posix())
    return zpath



def _find_job_dir(job_id: str) -> "Path | None":
    """按 job_id 定位产物目录，内存、磁盘历史、目录扫描三级兜底。

    单行「删除」只把记录移出列表（产物保留），之后再点「清除」就会走到
    ``任务不存在``——记录没了，pid 还在磁盘上占着几百 MB，界面却再也清不掉。
    这里最后一步直接按 ``runs_root/<样本>/<job_id>`` 扫一遍。
    """
    job = get_job(job_id) or next(
        (j for j in scan_history(limit=2000) if j["job_id"] == job_id), None)
    if job:
        p = Path(str(job.get("output_dir") or ""))
        if p.is_dir():
            return p
    for root in runs_roots():
        try:
            for cand in root.glob(f"*/{job_id}"):
                if cand.is_dir():
                    return cand
        except OSError:
            continue
    return None

def purge_preview(job_id: str) -> dict[str, Any]:
    """清除前的账目：多少文件、多大、留什么（summary 也一起清，但会提示）。"""
    job = get_job(job_id) or next(
        (j for j in scan_history(limit=500) if j["job_id"] == job_id), None)
    base = _find_job_dir(job_id)
    if base is None:
        raise ValueError("任务不存在")
    files = [p for p in base.rglob("*") if p.is_file()] if base.is_dir() else []
    groups: dict[str, dict[str, Any]] = {}
    for p in files:
        rel = p.relative_to(base).as_posix()
        top = rel.split("/")[0] if "/" in rel else "(root)"
        g = groups.setdefault(top, {"name": top, "n_files": 0, "bytes": 0})
        g["n_files"] += 1
        g["bytes"] += p.stat().st_size
    return {
        "job_id": job_id,
        "sample": (job or {}).get("sample") or base.parent.name,
        "exists": base.is_dir(),
        "can_purge": (job or {}).get("status") not in ("RUNNING", "QUEUED"),
        "status": (job or {}).get("status") or "已移出列表",
        "n_files": len(files),
        "bytes": sum(g["bytes"] for g in groups.values()),
        "groups": sorted(groups.values(), key=lambda g: -g["bytes"]),
    }


def purge(job_id: str, hard: bool = False) -> dict[str, Any]:
    """删掉一次任务的产物：默认移进 ``.trash``，``hard`` 才真删。

    和 RNA 的「清除」同一个取舍：产物可能有几百 MB 到几 GB，误点一次就没了
    太危险，所以默认先进回收站；记录与产物分开处理——不清记录的话，历史里
    还能看到「跑过、已清除」。
    """
    pv = purge_preview(job_id)
    if not pv["exists"]:
        raise ValueError("产物目录不存在")
    if not pv["can_purge"]:
        raise ValueError("任务正在运行，等它结束再清除")
    base = _find_job_dir(job_id) or Path("")
    if not base or not base.is_dir():
        raise ValueError("产物目录不存在")
    if hard:
        import shutil as _sh
        _sh.rmtree(base, ignore_errors=True)
        moved = ""
    else:
        dest = trash_root() / f"{job_id}-{time.strftime('%Y%m%d%H%M%S')}"
        import shutil as _sh
        _sh.move(str(base), str(dest))
        moved = str(dest)
    with _LOCK:
        _JOBS.pop(job_id, None)
    return {"job_id": job_id, "n_files": pv["n_files"], "bytes": pv["bytes"],
            "trash": moved, "hard": bool(hard)}


def forget(job_id: str) -> dict[str, Any]:
    """只把任务从列表里去掉，磁盘产物保留（对应 RNA 的「删除任务记录」）。

    内存任务直接 pop；磁盘历史任务记进 ``.hidden_jobs.json``——否则「重启后
    的历史」永远删不掉，点了也没有任何变化。
    """
    with _LOCK:
        existed = _JOBS.pop(job_id, None) is not None
    m = _hidden_map()
    if job_id in set(m["bulk"]) | set(m["row"]):
        raise ValueError("这条记录已经被移出列表")
    m["row"].append(job_id)
    _save_hidden_map(m)
    return {"forgotten": job_id, "from_memory": existed}


def hidden_list() -> list[str]:
    """隐藏清单里**仍然真实存在**的记录。

    产物被「清除」之后，隐藏清单里的 id 就指向了不存在的目录；留着会让界面
    显示「恢复已隐藏 3 条」，点下去却一条也回不来。这里顺手把死条目删掉。
    """
    ids = set(_hidden_map()["bulk"])
    if not ids:
        return []
    alive: set[str] = set()
    for root in runs_roots():        # 换过输出根后，旧根里的记录也要算数
        if not root.is_dir():
            continue
        for sample_dir in root.iterdir():
            if not sample_dir.is_dir() or sample_dir.name.startswith("."):
                continue
            for job_dir in sample_dir.iterdir():
                if job_dir.name in ids:
                    alive.add(job_dir.name)
    if alive != ids:
        m = _hidden_map()
        m["bulk"] = sorted(alive)
        _save_hidden_map(m)
    return sorted(alive)


def clear_preview(scope: str = "all") -> dict[str, Any]:
    """点「隐藏已结束」之前先算清账：会隐藏多少、有多少正在跑、已隐藏多少。

    这个动作之前没有确认框，一点下去整个列表就空了，用户第一反应是「产物
    被删了」。实际只是从列表里隐藏，但界面必须先说清楚，并给回退的口。
    """
    rows = list_jobs(limit=500, scope=scope)
    running = [j for j in rows if j.get("status") in ("RUNNING", "QUEUED")]
    finished = [j for j in rows if j.get("status") not in ("RUNNING", "QUEUED")]
    return {"n_finished": len(finished), "n_running": len(running),
            "n_hidden": len(hidden_list())}


def restore_hidden() -> dict[str, Any]:
    """把「隐藏已结束」藏起来的记录全部放回列表（产物一直在磁盘上）。"""
    ids = hidden_list()          # 只算「批量隐藏」且还找得回来的
    m = _hidden_map()
    m["bulk"] = []
    _save_hidden_map(m)          # 单行移出的（row）保持删除状态
    return {"restored": len(ids)}


def clear_finished(scope: str = "all") -> dict[str, Any]:
    """清空已结束的任务记录：内存里移除，磁盘历史记进隐藏清单。

    产物一律不动（要删产物用「清除」）。之前只清内存，重启后的历史任务点了
    这个按钮毫无变化——用户看到的就是「点了没反应」。
    """
    removed: list[str] = []
    with _LOCK:
        for jid, j in list(_JOBS.items()):
            # 只清「产物还在磁盘上」的：没有目录的内存记录隐藏了也恢复不回来，
            # 清了就等于凭空少一条（重启后本来也不会再出现）
            if j.get("status") not in ("DONE", "FAILED"):
                continue
            if not _scope_ok(j, scope):
                continue
            if not Path(j.get("output_dir") or "").is_dir():
                continue
            _JOBS.pop(jid, None)
            removed.append(jid)
    m = _hidden_map()
    hid = set(m["bulk"])
    disk = [j for j in scan_history(limit=500)
            if j.get("status") in ("DONE", "UNKNOWN", "FAILED")
            and _scope_ok(j, scope)]
    for j in disk:
        if j["job_id"] not in hid:
            hid.add(j["job_id"])
            removed.append(j["job_id"])
    if disk:
        m["bulk"] = sorted(hid)
        _save_hidden_map(m)
    return {"removed": removed, "n": len(removed)}


_SAFE = re.compile(r"^[A-Za-z0-9_.\-]+$")


def file_path(job_id: str, task: str, name: str) -> Path:
    """产物路径（白名单校验，防止路径穿越）。"""
    if not _SAFE.match(name or "") or (task not in TASKS and task not in MODULES):
        raise ValueError("非法文件名")
    job = get_job(job_id)
    if not job:
        raise ValueError("任务不存在")
    p = (Path(job["output_dir"]) / task / name).resolve()
    root = Path(job["output_dir"]).resolve()
    if not str(p).startswith(str(root)) or not p.is_file():
        raise ValueError("文件不存在")
    return p
