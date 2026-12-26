#!/usr/bin/env python3
"""注释模块 v4：簇级基因秩打分 + marker 可检出性过滤。

v3 的教训：若某类 marker 在全片接近背景，跨簇 z 标准化会把极小差异放大，
导致"内皮/T 细胞"被错误判给成纤维/上皮簇。因此先做可检出性过滤：
    marker 的簇间最大平均表达 < --min-marker-expr  ->  该 marker 不可用
    某类可用 marker < --min-markers                  ->  该类型标记为 not_assayable
无法判定的簇输出 Unresolved，而不是硬给一个标签。

用法:
  python cosmx_annotate.py --in runs/p1_mouse_colon/adata_p1.h5ad --out runs/p1b_annot
"""
from __future__ import annotations

import sys as _s0
_s0.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
from cosmx_reader import resolve_genes  # noqa: E402

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from plotstyle import save as _save, setup as _setup  # noqa: E402
from plotstyle import BAD, INK_2, MUTED, PALETTE, SEQ_NAME  # noqa: E402
from plotstyle import lineage_color, lineage_rank, warm_lineage_colors  # noqa: E402
_setup()

# marker 面板拆到 tissue_markers：人鼠双份 + 组织亚型。导入失败时退回内联旧表，
# 保证换机器/漏拷文件时脚本仍能跑（宁可只有粗谱系，也不要在注释步骤崩掉）。
try:
    import tissue_markers as _tm
except Exception as _exc:  # noqa: BLE001
    print(f"[warn] tissue_markers 不可用（{type(_exc).__name__}），只用内联谱系表")
    _tm = None

_FALLBACK_LINEAGES = {
    "Epithelial": ["Epcam", "Cdh1", "Krt8", "Krt18", "Krt19", "Krt20", "Pigr", "Olfm4"],
    "Fibroblast": ["Col1a1", "Col1a2", "Col3a1", "Pdgfra", "Dcn", "Lum", "Wif1", "Spock2"],
    "Endothelial": ["Pecam1", "Cdh5", "Flt1", "Emcn", "Vwf"],
    "T_NK": ["Cd3e", "Cd3d", "Cd3g", "Cd2", "Nkg7", "Gzma"],
    "B": ["Cd19", "Ms4a1", "Cd79a", "Cd79b"],
    "Plasma": ["Jchain", "Mzb1", "Sdc1", "Derl3", "Igha", "Igkc"],
    "Myeloid": ["Lyz2", "Cd68", "Itgam", "Csf1r", "Fcgr3", "Ccl6", "Cd74", "H2-Ab1"],
    "SmoothMuscle_Pericyte": ["Acta2", "Tagln", "Des", "Rgs5", "Myh11", "Tpm2", "Myl9"],
}

LINEAGES = _tm.LINEAGES if _tm else _FALLBACK_LINEAGES

# 状态与谱系分开：增殖是状态，不应与谱系抢标签
STATES = _tm.STATES if _tm else {
    "Proliferating": ["Mki67", "Top2a", "Stmn1", "Birc5", "Tyms", "Hmgb2"],
}


def apply_override(label_map: "pd.Series", raw: dict) -> tuple[dict, list[str]]:
    """把人工复核结果写进簇标签（原地改 label_map）。

    返回 ``({簇: {from,to,locked}}, [不存在的簇])``。抽成函数是为了能单测：
    覆盖逻辑一旦写错，错的是最终结论，不是一张图。
    """
    labels = {str(k): str(v) for k, v in (raw.get("labels") or {}).items() if str(v).strip()}
    locked = {str(x) for x in (raw.get("locked") or [])}
    applied: dict[str, dict] = {}
    missing: list[str] = []
    for cid, new_label in labels.items():
        if cid not in label_map.index:
            missing.append(cid)
            continue
        old_label = str(label_map.loc[cid])
        if old_label == new_label:
            continue
        label_map.loc[cid] = new_label
        applied[cid] = {"from": old_label, "to": new_label, "locked": cid in locked}
    return applied, missing


def cluster_mean_matrix(adata, group_key="leiden") -> pd.DataFrame:
    groups = adata.obs[group_key].astype(str).unique()
    groups = sorted(groups, key=lambda x: int(x) if x.isdigit() else x)
    rows = {g: np.asarray(adata[adata.obs[group_key].astype(str) == g].X.mean(axis=0)).ravel()
            for g in groups}
    return pd.DataFrame(rows, index=adata.var_names).T


def cluster_detect_matrix(adata, group_key="leiden") -> pd.DataFrame:
    """每簇每个基因的检出率（表达>0 的细胞占比）。

    靶向 panel 深度浅时（本平台实测中位 112 counts/细胞），T 细胞 marker 的
    簇均表达只有 0.2，绝对阈值一定判死；但「在某簇里 12% 的细胞测到、其它簇
    只有 1%」仍然是真信号。绝对均值 + 检出率对比两条判据并用，才不会把整块
    免疫区室判成不可分析。
    """
    groups = adata.obs[group_key].astype(str).unique()
    groups = sorted(groups, key=lambda x: int(x) if x.isdigit() else x)
    rows = {}
    for g in groups:
        sub = adata[adata.obs[group_key].astype(str) == g].X
        det = (sub > 0).mean(axis=0)
        rows[g] = np.asarray(det).ravel()
    return pd.DataFrame(rows, index=adata.var_names).T


def mark_usable(genes: list[str], max_expr: pd.Series, det: pd.DataFrame,
                min_expr: float, min_detect: float, min_contrast: float) -> tuple[list[str], dict]:
    """判定哪些 marker 可用，并记录**每条判据**的原始数值。

    两条放行路径：
      * ``abs``    簇间最大均值 ≥ ``min_expr``（原判据，高表达 marker 走这条）
      * ``detect`` 最富集的簇检出率 ≥ ``min_detect``，且 ≥ ``min_contrast`` ×
                   各簇检出率中位数（低表达但簇间对比强的 marker 走这条）
    两条都不满足才算「不可检出」。detail 里存下均值/检出率/放行方式，
    报告与对话被追问时能逐条复核。
    """
    usable, info = [], {}
    for g in genes:
        mx = float(max_expr.get(g, 0.0))
        if g in det.columns:
            rates = det[g].astype(float)
            top = float(rates.max())
            med = float(rates.median())
        else:
            top = med = 0.0
        via = []
        if mx >= min_expr:
            via.append("abs")
        if top >= min_detect and med >= 0 and top >= max(min_contrast * med, min_detect):
            via.append("detect")
        info[g] = {"max_cluster_mean": round(mx, 3),
                   "max_detect_rate": round(top, 4),
                   "median_detect_rate": round(med, 4),
                   "via": "+".join(via) or "none"}
        if via:
            usable.append(g)
    return usable, info


def plot_smoothing(adata, smooth_info: dict, cats: list, out: Path) -> None:
    """平滑前后对照：两张空间图 + 一张「被改写的细胞」。

    单独成函数是为了能对**已经跑完的**任务补图（重跑注释要几十分钟，
    而平滑对照只看 h5ad 里的 celltype / celltype_smoothed 两列）。
    """
    lab = adata.obs["celltype"].astype(str).to_numpy()
    sm = adata.obs["celltype_smoothed"].astype(str).to_numpy()
    chg = lab != sm
    xy = np.asarray(adata.obsm[smooth_info["coords"]])[:, :2]
    pal = {str(c): lineage_color(str(c)) for c in cats}
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.0))
    # 两张图共用同一套谱系色，读者才能在左右之间对位比较
    for ax, vals, ttl in (
            (axes[0], lab, "Before \u00b7 cluster-level calls only"),
            (axes[1], sm, f"After \u00b7 k={smooth_info['k']} majority")):
        for c in cats:
            m = vals == str(c)
            if not m.any():
                continue
            ax.scatter(xy[m, 0], xy[m, 1], s=1.8, linewidths=0,
                       color=pal.get(str(c), MUTED), label=str(c))
        ax.invert_yaxis()          # 图像坐标 y 向下，与形态学图一致
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(ttl, fontsize=10)
        for sp in ("top", "right", "bottom", "left"):
            ax.spines[sp].set_visible(False)
    axes[1].legend(markerscale=4, fontsize=7, frameon=False,
                   loc="center left", bbox_to_anchor=(1.0, .5))

    ax = axes[2]
    if (~chg).any():
        ax.scatter(xy[~chg, 0], xy[~chg, 1], s=1.6, linewidths=0,
                   color="#D9D3E2", label="unchanged")
    if chg.any():
        ax.scatter(xy[chg, 0], xy[chg, 1], s=2.6, linewidths=0,
                   color=BAD, label=f"relabelled {int(chg.sum()):,}")
    ax.invert_yaxis()
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"Relabelled {int(chg.sum()):,} cells "
                 f"({chg.mean() * 100:.1f}%) \u00b7 should sit on boundaries",
                 fontsize=10)
    ax.legend(markerscale=4, fontsize=7.5, loc="lower right", frameon=True,
              framealpha=.88, edgecolor="none")
    for sp in ("top", "right", "bottom", "left"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    _save(fig, out, "spatial_smoothing")
    plt.close(fig)


def parse_custom_markers(spec: str) -> dict[str, list[str]]:
    """解析自定义 marker 表：文件（.json/.csv/.tsv）或内联 ``类型: g1,g2; 类型2: g3``。

    自定义表是给「内置八类 + 组织表覆盖不到的样本」用的（特殊组织、1K 小 panel
    上只挑得出几个可用 marker、或病理学家坚持某个名字）。解析放在脚本里而不是
    配置层，是为了让同一条命令行在远端也能独立复现。
    """
    spec = str(spec or "").strip()
    if not spec:
        return {}
    p = Path(spec)
    if p.is_file():
        if p.suffix.lower() == ".json":
            raw = json.loads(p.read_text(encoding="utf-8"))
            return {str(k): [str(g).strip() for g in (v or []) if str(g).strip()]
                    for k, v in raw.items()}
        # CSV/TSV：celltype,gene 两列（可带表头）；也允许一行里写多个基因
        sep = "\t" if p.suffix.lower() in (".tsv", ".tab") else ","
        out: dict[str, list[str]] = {}
        for row in csv.reader(p.read_text(encoding="utf-8-sig").splitlines(), delimiter=sep):
            row = [c.strip() for c in row if c and c.strip()]
            if len(row) < 2:
                continue
            ct = row[0]
            if ct.lower() in ("celltype", "cell_type", "type", "lineage"):
                continue  # 表头
            genes = [g for c in row[1:] for g in c.replace(";", " ").split()]
            out.setdefault(ct, []).extend(genes)
        return {k: sorted(set(v)) for k, v in out.items()}
    # 内联：Type: g1,g2; Type2: g3
    out2: dict[str, list[str]] = {}
    for chunk in spec.split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        name, _, genes = chunk.partition(":")
        name = name.strip()
        gl = [g.strip() for g in genes.replace(",", " ").split() if g.strip()]
        if name and gl:
            out2[name] = gl
    return out2


def expected_lineages_check(
    names: list[str],
    lineage_table: dict,
    assayable: dict,
    detail: dict,
    label_by_cluster: dict[str, str],
    n_by_cluster: dict[str, int],
    min_markers: int,
) -> dict:
    """人工声明的期望谱系是否被检出（存在性核对）。

    为什么需要它：低分辨率下稀有类（实测 WTx r=0.5 的 T_NK）会被并进大簇，
    簇级标签里没有任何簇叫 T_NK，于是平台「静默漏检」。人工提供「这片组织
    应含 T_NK」的先验后，逐条核对未检出的原因：

      * detected           有簇被判为该谱系 → 通过
      * panel_limited      panel 内 marker 不足 min_markers 个 → 面板限制，需人工复核
      * markers_diluted    panel 内有足够 marker，但当前聚类下可用者不足 —— 信号被
                           并簇稀释（实测 WTx r=0.5：T_NK 8 个 marker 只剩 CD3G 可用；
                           r=1.5 变为 CD3G+IL7R 并检出 836 细胞）→ 建议提分辨率
      * not_detected       marker 可用但无簇判为该类 → 可能真缺失或表达过弱，需复核
      * excluded_by_config 被注释白名单排除 → 需加入允许列表
      * unknown_lineage    名字不在本样本的谱系表里（拼写/该组织无此谱系）
    """
    out: dict = {"requested": list(names), "items": {}}
    if not names:
        return out
    lower_map = {str(k).lower(): str(k) for k in lineage_table}
    for raw in names:
        key = str(raw).strip()
        if not key:
            continue
        canon = lower_map.get(key.lower(), "")
        if not canon:
            out["items"][key] = {
                "canonical": "", "status": "unknown_lineage", "n_clusters": 0, "n_cells": 0,
                "usable_markers": [], "present_in_panel": 0,
                "advice": f"名称 {key} 不在本样本的谱系表里（检查拼写或组织是否用错）"}
            continue
        det = detail.get(canon) or {}
        # 不可判的谱系不在 assayable 里，它的可用 marker 存在 detail[ct]["usable"]
        usable = list(assayable.get(canon) or det.get("usable") or [])
        present = list(det.get("present") or [])
        n_cells = int(sum(n_by_cluster.get(c, 0) for c, lb in label_by_cluster.items()
                          if str(lb) == canon))
        n_clusters = int(sum(1 for lb in label_by_cluster.values() if str(lb) == canon))
        base = {"canonical": canon, "n_clusters": n_clusters, "n_cells": n_cells,
                "usable_markers": usable, "present_in_panel": len(present)}
        if n_clusters > 0:
            out["items"][key] = {**base, "status": "detected", "advice": ""}
        elif det.get("excluded"):
            out["items"][key] = {**base, "status": "excluded_by_config",
                                 "advice": (f"该谱系被注释白名单（frozen_types）排除；"
                                            f"若需要它参与判定，请把它加入白名单后重跑")}
        elif len(present) < min_markers:
            out["items"][key] = {**base, "status": "panel_limited",
                                 "advice": (f"本 panel 内该谱系 marker 只有 {len(present)} 个"
                                            f"（判定需 ≥{min_markers} 个）：属面板限制，"
                                            f"请人工复核或改用覆盖该谱系 marker 的面板")}
        elif len(usable) < min_markers:
            out["items"][key] = {**base, "status": "markers_diluted",
                                 "advice": (f"该谱系在 panel 内有 {len(present)} 个 marker，"
                                            f"但按当前聚类仅 {len(usable)} 个可用（其余因簇间"
                                            f"信号被稀释未过判据）——若样本确实含该类，常见于"
                                            f"聚类分辨率偏低把它并进了更大的簇；建议提高 "
                                            f"cluster.resolution 重跑后复查，或人工复核该群")}
        else:
            out["items"][key] = {**base, "status": "not_detected",
                                 "advice": ("marker 可用但没有任何簇被判为该谱系：若样本"
                                            "确实应含该类，建议提高 cluster.resolution 或人工"
                                            "复核（也可能该类过稀/表达过弱或确实缺失）")}
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", default="runs/annot")
    ap.add_argument("--min-markers", type=int, default=2)
    ap.add_argument("--min-marker-expr", type=float, default=1.0,
                    help="marker 的簇间最大平均表达下限（log-normalized，约 2.7 counts/10k）")
    ap.add_argument("--min-margin", type=float, default=0.25)
    ap.add_argument("--margin-sweep", default="0.15,0.20,0.25,0.30,0.35",
                    help="换一组 min_margin 重新判定，看结论对阈值有多敏感（逗号分隔，"
                         "只改判定不重算聚类，几乎零成本）；留空则不算")
    ap.add_argument("--single-subtype-z", type=float, default=1.0,
                    help="某父谱系只有 1 个亚型可判时，用它的簇级 z 均值做单侧判定："
                         "≥ 该值的簇直接命名（不做相对竞争）。设很大等于关闭")
    ap.add_argument("--min-state-z", type=float, default=0.5)
    ap.add_argument("--null-reps", type=int, default=2)
    ap.add_argument("--types", default="",
                    help="逗号分隔，冻结可判定类型（跨数据集比较时必须固定，否则构成不可比）")
    ap.add_argument("--tissue", default="",
                    help="样本组织；给了才做亚型细分（kidney/colon/lung/liver/...）")
    ap.add_argument("--species", default="",
                    help="human/mouse：选对应的 marker 表；留空则用内联通用表（旧行为）")
    ap.add_argument("--min-marker-detect", type=float, default=0.05,
                    help="检出率判据：最富集簇至少这么多细胞测到（默认 5%%）")
    ap.add_argument("--min-contrast", type=float, default=3.0,
                    help="检出率判据：最富集簇检出率 ÷ 各簇中位检出率 的下限")
    ap.add_argument("--override", default="",
                    help="人工复核结果 JSON：{\"labels\": {\"3\": \"T_NK\"}, "
                         "\"locked\": [\"3\"]}；按簇覆盖算法标签")
    ap.add_argument("--spatial-smooth", type=int, default=0,
                    help="空间邻域平滑：取最近 N 个邻居（含自身）的多数标签，"
                         "只改细胞级 celltype，不动簇级判定；0=关闭")
    ap.add_argument("--smooth-min-share", type=float, default=0.6,
                    help="平滑时邻居多数标签占比下限，达不到就保留原标签")
    ap.add_argument("--no-detect-rescue", action="store_true",
                    help="关掉检出率判据，只用原有的绝对均值阈值（复现旧结果时用）")
    ap.add_argument("--markers", default="",
                    help="自定义 marker 表：.json/.csv/.tsv 文件路径，或内联 "
                         "\"T_NK: CD3D,CD3E; Tumor: EPCAM,KRT8\"")
    ap.add_argument("--expect-lineages", default="",
                    help="逗号分隔：人工声明本样本应当存在的谱系（如 T_NK,B,Endothelial）。"
                         "逐个核对是否被检出；未检出时区分「被聚类稀释（可提分辨率）」与"
                         "「panel/深度限制（需人工复核）」，写进 expected_lineages 供判定章与报告用")
    ap.add_argument("--markers-mode", default="merge", choices=("merge", "replace"),
                    help="merge=并入内置表（同名类型用自定义覆盖）；replace=只用自定义表")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    adata = sc.read_h5ad(args.inp)
    print(f"[info] 载入 {adata.shape[0]:,} cells × {adata.shape[1]:,} genes")

    # 物种与组织：不给物种就用内联旧表（含鼠特异符号），保证老配置行为不变
    species = (args.species or "").strip().lower()
    if species not in ("human", "mouse"):
        species = ""
    # 组织确定时并入该组织的额外父谱系（脑的星形胶质/少突/神经元…），
    # 否则这些细胞只能被硬塞进 Fibroblast 一类，属于错标。
    lineage_table = (_tm.lineages_for(species, args.tissue) if (_tm and species)
                     else LINEAGES)
    state_table = (_tm.states_for(species) if (_tm and species) else STATES)
    if species:
        print(f"[info] marker 表：{species}")

    # 自定义 marker：内置表按组织/物种挑完之后再合并。merge 时同名类型由用户
    # 的定义整体替换（用户既然写了，就按他的写法定），并允许出现表里没有的新类型。
    custom = parse_custom_markers(args.markers)
    if custom:
        before = set(lineage_table)
        if args.markers_mode == "replace":
            lineage_table = dict(custom)
        else:
            lineage_table = {**lineage_table, **custom}
        added = [k for k in custom if k not in before]
        print(f"[info] 自定义 marker：{len(custom)} 类（{args.markers_mode}）"
              f"{'，新增 ' + str(added) if added else ''}")

    means = cluster_mean_matrix(adata)
    max_expr = means.max(axis=0)
    det = pd.DataFrame(index=means.index)
    if not args.no_detect_rescue:
        det = cluster_detect_matrix(adata)

    assayable, not_assayable, detail = {}, {}, {}
    # 白名单（--types）是跨数据集可比性的约束；用户自定义的类型必须一起放进来，
    # 否则他写了 marker 却在下一步被「不在冻结白名单」整类丢掉，只会看到空结果。
    allowed = {t.strip() for t in args.types.split(",") if t.strip()} or None
    if allowed and custom:
        allowed |= set(custom)
    for ct, genes in lineage_table.items():
        if allowed and ct not in allowed:
            not_assayable[ct] = []
            detail[ct] = {"present": [], "usable": [], "dropped_low_expression": [],
                          "max_cluster_mean": {}, "excluded": "frozen_type_list",
                          "requested": list(genes), "missing_in_panel": []}
            continue
        # 大小写不敏感：真实数据常是全大写（EPCAM），marker 表写 Epcam
        present = list(resolve_genes(genes, adata.var_names).values())
        usable, minfo = mark_usable(
            present, max_expr, det,
            args.min_marker_expr,
            0.0 if args.no_detect_rescue else args.min_marker_detect,
            1e9 if args.no_detect_rescue else args.min_contrast)
        # 请求的 marker 里，有多少根本不在本 panel 上：这是「注释判不出来」最常见的
        # 原因，而以前的 detail 只有 present（已解析到的），读者看不出缺了什么。
        _up = {str(x).upper(): str(x) for x in adata.var_names}
        _missing = [g for g in dict.fromkeys(genes) if str(g).upper() not in _up]
        detail[ct] = {
            "present": present,
            "usable": usable,
            "requested": list(dict.fromkeys(genes)),
            "missing_in_panel": _missing,
            "dropped_low_expression": [g for g in present if g not in usable],
            "max_cluster_mean": {g: float(max_expr.get(g, 0.0)) for g in present},
            "marker_check": minfo,
        }
        (assayable if len(usable) >= args.min_markers else not_assayable)[ct] = usable

    print(f"[info] 可判定 {len(assayable)} 类: {list(assayable)}")
    print(f"[info] marker 不可用 {len(not_assayable)} 类: {list(not_assayable)}")
    for ct in not_assayable:
        print(f"       {ct:<22s} 可用 marker={detail[ct]['usable']} "
              f"(原始 {detail[ct]['present']})")
    _rescued = [(ct, g) for ct, d in detail.items()
                for g, v in (d.get("marker_check") or {}).items()
                if "detect" in str(v.get("via")) and "abs" not in str(v.get("via"))]
    if _rescued:
        print(f"[info] 仅靠检出率判据放行的 marker {len(_rescued)} 个："
              + ", ".join(f"{g}({ct})" for ct, g in _rescued[:12]))

    # 按簇内总表达做相对归一，消除测序深度差异（否则低深度簇所有 marker 都过不了绝对阈值）
    rel = means.div(means.mean(axis=1).replace(0, np.nan), axis=0)
    z_gene = (rel - rel.mean(0)) / (rel.std(0) + 1e-9)
    score = pd.DataFrame({ct: z_gene[genes].mean(axis=1) for ct, genes in assayable.items()})
    arr = score.to_numpy(dtype=float)
    order = np.argsort(-arr, axis=1)
    top1 = arr[np.arange(len(arr)), order[:, 0]]
    # 只有 1 个谱系可判定时没有 top2：原来的 order[:,1] 会直接 IndexError，
    # 这类「面板只够判一类」的样本（如只有上皮的 1K 小 panel）以前会整步崩掉。
    top2 = (arr[np.arange(len(arr)), order[:, 1]] if arr.shape[1] >= 2
            else np.zeros(len(arr)))
    n_valid = np.sum(~np.isnan(score.to_numpy(dtype=float)), axis=1)
    margin = np.where(n_valid >= 2, top1 - top2, 0.0)
    raw_label = score.columns.to_numpy()[order[:, 0]]
    label = np.where((margin < args.min_margin) | (n_valid < 2), "Unresolved", raw_label)

    table = score.copy()
    table.insert(0, "label", label)
    table["margin"] = margin
    table["n_cells"] = [int((adata.obs["leiden"].astype(str) == g).sum()) for g in score.index]

    label_map = pd.Series(label, index=score.index.astype(str))
    margin_map = pd.Series(margin, index=score.index.astype(str))

    # ---------- 注释阈值敏感度：换 min_margin 结论会变多少
    # 这里几乎零成本：簇的分数与边距已经算好，换阈值只是重新比一次大小。
    # 为什么必须给：阈值 0.25 常常正好卡在某簇的边距旁边（实测有簇边距 0.24），
    # 读者看到「56% 未定类」会以为是数据差，其实可能是阈值选得紧。
    margin_sweep: dict = {}
    if str(args.margin_sweep or "").strip():
        try:
            ms = sorted({float(x) for x in str(args.margin_sweep).split(",") if x.strip()})
        except ValueError:
            ms = []
            print("[warn] --margin-sweep 里有非数字，跳过阈值敏感度")
        if len(ms) >= 2:
            # 按**细胞数**加权，不能数簇：一个簇 4,427 个细胞，数簇会把
            # 「23% 的细胞换了结论」看成「1 个簇变了」，量级差两个数量级。
            ncls = table["n_cells"].to_numpy(dtype=int)
            total = int(ncls.sum()) or 1
            pct: dict[str, dict[str, float]] = {}
            rows_sweep: list[dict] = []
            for m in ms:
                lab = np.where((margin < m) | (n_valid < 2), "Unresolved", raw_label)
                row = {"min_margin": m}
                for ct in list(score.columns) + ["Unresolved"]:
                    n = int(ncls[lab == ct].sum())
                    row[ct] = n
                    pct.setdefault(ct, {})[f"{m:g}"] = round(n / total * 100, 2)
                rows_sweep.append(row)
            spread = {ct: round(max(v.values()) - min(v.values()), 2)
                      for ct, v in pct.items()}
            # 5 pp 是报告里「占比」那个量级能看出来的最小差别；更小的抖动
            # 属于换参数就会有的噪声，写进报告只会制造焦虑。
            sensitive = sorted([ct for ct, v in spread.items() if v >= 5.0],
                               key=lambda c: -spread[c])
            margin_sweep = {
                "margins": [f"{m:g}" for m in ms],
                "current": args.min_margin,
                "pct_by_type": pct,
                "range_pp": spread,
                "sensitive": sensitive,
                "sensitive_range_pp": {ct: spread[ct] for ct in sensitive},
                "rows": rows_sweep,
            }
            pd.DataFrame(rows_sweep).to_csv(out / "margin_sweep.csv", index=False)
            print(f"[info] 阈值敏感度：min_margin "
                  f"{margin_sweep['margins'][0]}–{margin_sweep['margins'][-1]}，"
                  f"变化 ≥5pp 的谱系 {sensitive or '无'}")

    # ---------- 人工复核回填：按簇覆盖标签（在亚型之前，让细分也跟着走）
    # 算法只能看表达；病理学家看 H&E 一眼能认出的东西它认不出。覆盖不做二次打分，
    # 原样采纳（这是人工判断，不是又一个模型），但把「原本是什么」记进 summary，
    # 报告里能对账；locked 只表示这条是人定的、后续重跑不要再覆盖回去。
    override_info: dict = {"n_overridden": 0, "items": {}, "source": ""}
    if args.override:
        try:
            raw = json.loads(Path(args.override).read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            print(f"[warn] 复核文件读不了（{exc}），本次按算法结果输出")
            raw = {}
        applied, missing = apply_override(label_map, raw)
        for cid in missing:
            print(f"[warn] 复核文件里的簇 {cid} 不在本次聚类里，忽略")
        label = label_map.reindex(score.index.astype(str)).to_numpy()
        for cid, item in applied.items():
            print(f"[info] 人工复核 簇{cid}: {item['from']} → {item['to']}"
                  + ("（已锁定）" if item["locked"] else ""))
        override_info = {"n_overridden": len(applied), "items": applied,
                         "source": str(Path(args.override).name),
                         "locked": sorted({str(x) for x in (raw.get("locked") or [])})}
    # 复核后的标签要回写到簇表：cluster_scores.csv 是复核与报告的公共底稿，
    # 里面留着算法原判、不给人工结论，两边对不上账。
    table["label"] = label
    table["manual_override"] = [int(str(g) in (override_info.get("items") or {}))
                                for g in score.index]
    # 索引必须有名字：没有名字时 pandas 写出一个空表头，下游（复核面板、标定脚本）
    # 只能按位置猜第一列是簇号，换个 pandas 版本就可能对不上。
    table.index.name = "leiden"
    table.to_csv(out / "cluster_scores.csv")
    adata.obs["celltype"] = adata.obs["leiden"].astype(str).map(label_map).astype("category")
    adata.obs["cluster_margin"] = adata.obs["leiden"].astype(str).map(margin_map).astype(float)

    # ---------- 组织亚型：只在父谱系已判定的簇里细分
    # 亚型是「细分」不是「重新定类」：父谱系判成 Myeloid 的簇不会被肾小管亚型抢走，
    # 这样下游按 celltype 统计的结果与上一版完全可比。
    subtype_info: dict = {}
    sub_labels: dict[str, str] = {}
    if _tm and args.tissue:
        panel = _tm.panel_for(args.tissue, species or "human",
                              lineages=set(assayable))
        cov = _tm.coverage(args.tissue, species or "human", adata.var_names,
                           lineages=set(assayable), resolve=resolve_genes)
        subtype_info = {"panel": panel, "coverage": cov,
                        "assign": {}, "margin": {}, "marker_check": {}}
        if panel:
            for parent, subs in panel.items():
                # 每种亚型都要求至少 2 个可检出 marker，否则不参与竞争
                ok: dict[str, list[str]] = {}
                for name, genes in subs.items():
                    present = list(resolve_genes(genes, adata.var_names).values())
                    usable, minfo = mark_usable(
                        present, max_expr, det, args.min_marker_expr,
                        0.0 if args.no_detect_rescue else args.min_marker_detect,
                        1e9 if args.no_detect_rescue else args.min_contrast)
                    subtype_info["marker_check"][name] = minfo
                    if len(usable) >= 2:
                        ok[name] = usable
                if len(ok) < 2:
                    # 只有 1 个亚型可判时，竞争式细分无从谈起——但这个亚型本身
                    # 常常就是最关键的结论（1K panel 上肾脏只有 ccRCC 判得出来，
                    # 而「哪簇上皮是肿瘤」正是这份片子要回答的问题）。
                    # 单侧判定：该亚型的簇级 z 均值超过阈值就命名，不做相对竞争。
                    if len(ok) == 1:
                        sname, sgenes = next(iter(ok.items()))
                        parent_clusters = [str(c) for c in score.index
                                           if str(label_map.get(str(c), "")) == parent]
                        vals = pd.Series(
                            {c: float(z_gene[sgenes].loc[c].mean())
                             for c in parent_clusters if c in z_gene.index},
                            dtype=float)
                        hit = [c for c, v in vals.items()
                               if v >= args.single_subtype_z]
                        for c in hit:
                            # 只写命中的簇：没命中的留给下面的 _sub() 兜成
                            # 「父谱系_unspecified」，别新造一种 Unresolved_X 叫法，
                            # 否则同名细胞的亚型名会随版本漂移。
                            if c in sub_labels:
                                continue
                            sub_labels[c] = sname
                            subtype_info["assign"][c] = sname
                            subtype_info["margin"][c] = float(vals.get(c, 0.0))
                        subtype_info.setdefault("single_candidate", {})[parent] = {
                            "subtype": sname, "markers": list(sgenes),
                            "min_z": args.single_subtype_z,
                            "z_by_cluster": {c: round(float(v), 3)
                                             for c, v in vals.items()},
                            "assigned": hit}
                        print(f"[info] {parent} 只有 {sname} 可判，单侧判定："
                              f"{len(hit)}/{len(parent_clusters)} 簇命名为 {sname}"
                              f"（z≥{args.single_subtype_z}）")
                        continue
                    print(f"[warn] {parent} 的亚型可判定不足 2 个（{list(ok)}），不细分")
                    continue
                sub_score = pd.DataFrame(
                    {n: z_gene[g].mean(axis=1) for n, g in ok.items()})
                sa = sub_score.to_numpy(dtype=float)
                so = np.argsort(-sa, axis=1)
                s1 = sa[np.arange(len(sa)), so[:, 0]]
                s2 = sa[np.arange(len(sa)), so[:, 1]]
                smargin = s1 - s2
                stop = sub_score.columns.to_numpy()[so[:, 0]]
                parent_clusters = [str(c) for c in score.index
                                   if str(label_map.get(str(c), "")) == parent]
                for i, cid in enumerate(sub_score.index.astype(str)):
                    if cid not in parent_clusters:
                        continue
                    got = (str(stop[i]) if smargin[i] >= args.min_margin
                           else f"Unresolved_{parent}")
                    sub_labels[cid] = got
                    subtype_info["assign"][cid] = got
                    subtype_info["margin"][cid] = float(smargin[i])
                print(f"[info] {parent} 细分 {len(parent_clusters)} 簇 → "
                      f"{sorted({sub_labels[c] for c in parent_clusters if c in sub_labels})}")
        # 未细分的簇给「父谱系_unspecified」，不要把空值留成 NaN
        def _sub(cid: str) -> str:
            got = sub_labels.get(str(cid))
            if got:
                return got
            par = str(label_map.get(str(cid), "Unresolved"))
            return f"{par}_unspecified" if par != "Unresolved" else "Unresolved"
        adata.obs["celltype_subtype"] = pd.Categorical(
            [_sub(c) for c in adata.obs["leiden"].astype(str)])
        subtype_info["counts"] = {k: int(v) for k, v in
                                  adata.obs["celltype_subtype"].value_counts().items()}

    # ---------- 空间邻域平滑（CosMx 才有的能力：细胞带着坐标）
    # 为什么只平滑细胞级标签：簇级判定是可复核的结论，平滑是「给图好看/降噪」的
    # 后处理。两层分开，报告里的簇表不会被平滑悄悄改掉，读者也能看到改了多少。
    smooth_info: dict = {"enabled": False}
    if args.spatial_smooth and int(args.spatial_smooth) > 1:
        key = "spatial" if "spatial" in adata.obsm else (
            "X_spatial" if "X_spatial" in adata.obsm else "")
        if not key:
            print("[warn] 没有空间坐标（obsm['spatial']），跳过邻域平滑")
            smooth_info = {"enabled": False, "reason": "no spatial coords"}
        else:
            from sklearn.neighbors import NearestNeighbors
            k = int(args.spatial_smooth)
            xy = np.asarray(adata.obsm[key])[:, :2]
            lab = adata.obs["celltype"].astype(str).to_numpy()
            codes, uniq = pd.factorize(lab)
            nn = NearestNeighbors(n_neighbors=min(k, len(xy))).fit(xy)
            _, idx = nn.kneighbors(xy)
            nb = codes[idx]                       # (n, k)
            counts = np.stack([(nb == c).sum(axis=1) for c in range(len(uniq))], axis=1)
            top = counts.argmax(axis=1)
            share = counts[np.arange(len(top)), top] / nb.shape[1]
            new = np.where(share >= args.smooth_min_share, uniq[top], lab)
            changed = int((new != lab).sum())
            adata.obs["celltype_smoothed"] = pd.Categorical(new.tolist())
            smooth_info = {"enabled": True, "k": k, "coords": key,
                           "min_share": float(args.smooth_min_share),
                           "n_changed": changed,
                           "pct_changed": round(changed / max(len(new), 1) * 100, 2),
                           "counts_before": {str(k2): int(v) for k2, v in
                                             pd.Series(lab).value_counts().items()},
                           "counts_after": {str(k2): int(v) for k2, v in
                                            pd.Series(new).value_counts().items()}}
            print(f"[info] 空间平滑 k={k}：{changed} 个细胞改标签 "
                  f"({smooth_info['pct_changed']}%)")

    # ---------- 状态（增殖），与谱系独立
    state_info = {}
    for st, genes in state_table.items():
        usable = [g for g in genes
                  if g in adata.var_names and float(max_expr.get(g, 0.0)) >= args.min_marker_expr]
        if len(usable) < 2:
            state_info[st] = {"usable": usable, "skipped": True}
            continue
        zs = z_gene[usable].mean(axis=1)
        is_pos = zs >= args.min_state_z
        st_map = pd.Series(np.where(is_pos, st, "non_" + st.lower()), index=score.index.astype(str))
        adata.obs["state"] = adata.obs["leiden"].astype(str).map(st_map).astype("category")
        state_info[st] = {"usable": usable, "skipped": False,
                          # 用位置取值：zs 的索引就是簇编号（可能是字符串），
                          # pandas 4 已不再把整数标签当位置索引，zs[0] 会 KeyError
                          "cluster_z": {str(g): float(zs.iloc[i])
                                        for i, g in enumerate(score.index)},
                          "positive_clusters": [str(g) for g, v in zip(score.index, is_pos) if v]}

    # 单细胞打分（仅作噪声对照）。细胞数太少 / 可判定谱系不足 2 类时
    # score_genes 会直接抛错（bins 分不开），这类输入（子集试跑、小样测试）
    # 不该让整步失败——跳过并把结论标成「未评估」，而不是编一个数出来。
    concord = None
    p_margin = None
    null_median = None
    _can_score = len(assayable) >= 2 and len(adata) >= 200 and adata.n_vars >= 200
    if not _can_score:
        print(f"[warn] 跳过单细胞打分：可判定谱系 {len(assayable)} 类、"
              f"{len(adata)} 个细胞、{adata.n_vars} 个基因（需 ≥2 类、≥200 细胞、≥200 基因）")
    if _can_score:
        for ct, genes in assayable.items():
            sc.tl.score_genes(adata, genes, score_name=f"score_{ct}", ctrl_size=50, n_bins=25)
        cols = [f"score_{ct}" for ct in assayable]
        S = adata.obs[cols].to_numpy()
        zc = (S - S.mean(0)) / (S.std(0) + 1e-9)
        o2 = np.argsort(-zc, axis=1)
        idx = np.arange(len(zc))
        p_margin = zc[idx, o2[:, 0]] - zc[idx, o2[:, 1]]
        adata.obs["margin_percell"] = p_margin
        concord = float((np.array(list(assayable))[o2[:, 0]]
                         == adata.obs["celltype"].astype(str).to_numpy()).mean())

        if args.null_reps > 0:
            rng = np.random.default_rng(0)
            nulls = []
            for rep in range(args.null_reps):
                ncols = []
                for ct, genes in assayable.items():
                    rand = rng.choice(adata.var_names.to_numpy(), size=len(genes), replace=False)
                    name = f"_null{rep}_{ct}"
                    sc.tl.score_genes(adata, list(rand), score_name=name, ctrl_size=50, n_bins=25)
                    ncols.append(name)
                Sn = adata.obs[ncols].to_numpy()
                zn = (Sn - Sn.mean(0)) / (Sn.std(0) + 1e-9)
                on = np.argsort(-zn, axis=1)
                nulls.append(float(np.median(zn[idx, on[:, 0]] - zn[idx, on[:, 1]])))
                adata.obs.drop(columns=ncols, inplace=True)
            null_median = float(np.mean(nulls))

    counts = adata.obs["celltype"].value_counts()
    total = len(adata)
    print("[info] 最终分布（谱系）:")
    for k, v in counts.items():
        print(f"       {k:<24s} {v:>8,}  ({v / total * 100:5.1f}%)")
    if "state" in adata.obs:
        print("[info] 状态分布:")
        for k, v in adata.obs["state"].value_counts().items():
            print(f"       {k:<24s} {v:>8,}  ({v / total * 100:5.1f}%)")

    print("[info] 各簇判读:")
    for i, g in enumerate(score.index):
        srt = score.loc[g].sort_values(ascending=False)
        _t2 = (f"top2={srt.index[1]}({srt.iloc[1]:.2f})" if len(srt) > 1
               else "top2=(only one assayable lineage)")
        print(f"       {g:>3}  n={int(table.loc[g, 'n_cells']):>7,}  {label[i]:<22s} "
              f"{_t2} margin={margin[i]:.2f}")

    if concord is None:
        print("[info] 单细胞打分未评估（见上方警告）")
    else:
        print(f"[info] 单细胞 argmax 与簇标签一致率 {concord * 100:.1f}%")
        print(f"[info] 单细胞 margin 中位 {np.median(p_margin):.3f} | 零模型 "
              f"{null_median if null_median is None else round(null_median, 3)}")

    _expect_names = [x.strip() for x in str(args.expect_lineages or "").split(",") if x.strip()]
    expected_info = expected_lineages_check(
        _expect_names, lineage_table, assayable, detail,
        {str(k): str(v) for k, v in label_map.items()},
        {str(g): int(table.loc[g, "n_cells"]) for g in table.index},
        args.min_markers,
    )
    if _expect_names:
        _miss = [k for k, v in expected_info["items"].items() if v["status"] != "detected"]
        print(f"[info] 期望谱系核对：{len(_expect_names) - len(_miss)}/{len(_expect_names)} 检出"
              + (f"；未检出/需复核：{_miss}" if _miss else ""))

    summary = {
        "n_cells": int(total),
        "method": "cluster_mean_expression_gene_zscore + marker_detectability_filter",
        "species": species or "unspecified",
        "tissue": (_tm.canon_tissue(args.tissue) if (_tm and args.tissue) else ""),
        # 该组织专属的父谱系（按组织补的，通用八类里没有）——报告里要标注来源
        "tissue_lineages": (_tm.tissue_lineages(args.tissue) if _tm else []),
        # 自定义 marker 要留痕：报告里得说清「这几类的判定依据是用户给的，不是内置表」
        "custom_markers": ({
            "mode": args.markers_mode,
            "source": (str(Path(args.markers).name) if Path(args.markers).is_file()
                       else "inline"),
            "types": sorted(custom),
            "n_genes": {k: len(v) for k, v in sorted(custom.items())},
        } if custom else {}),
        "manual_override": override_info,
        "spatial_smoothing": smooth_info,
        "thresholds": {"min_markers": args.min_markers,
                       "min_marker_expr": args.min_marker_expr,
                       "min_margin": args.min_margin,
                       "single_subtype_z": args.single_subtype_z,
                       "min_marker_detect": (None if args.no_detect_rescue
                                             else args.min_marker_detect),
                       "min_contrast": (None if args.no_detect_rescue
                                        else args.min_contrast)},
        "detectability": {
            "criteria": ("absolute mean OR detection contrast"
                         if not args.no_detect_rescue else "absolute mean only"),
            "n_markers_rescued_by_detect": len(_rescued),
            "rescued": [f"{g}({ct})" for ct, g in _rescued],
        },
        "assayable_types": assayable,
        "not_assayable_types": {k: v for k, v in not_assayable.items()},
        "marker_detail": detail,
        # 覆盖诊断：每个谱系请求了多少 marker、panel 上有多少、多少可用、
        # 哪些根本不在 panel 里。报告据此解释「为什么某簇是 Unresolved」——
        # 缺 marker 与信号弱是两种原因，处置不同。
        "marker_coverage": {
            ct: {"requested": len(d.get("requested") or []),
                 "present": len(d.get("present") or []),
                 "usable": len(d.get("usable") or []),
                 "missing": list(d.get("missing_in_panel") or []),
                 # 被冻结白名单排除 ≠ panel 缺 marker：前者是用户/可比性约束，
                 # 后者是数据限制。混在一起读者会以为 panel 连内皮 marker 都没有。
                 "excluded": str(d.get("excluded") or "")}
            for ct, d in detail.items()
        },
        "counts": {k: int(v) for k, v in counts.items()},
        "state": state_info,
        "subtype": subtype_info,
        "expected_lineages": expected_info,
        "margin_sweep": margin_sweep,
        "cluster_labels": {str(g): str(label[i]) for i, g in enumerate(score.index)},
        "cluster_margins": {str(g): float(margin[i]) for i, g in enumerate(score.index)},
        "percell_vs_cluster_concordance": concord,
        "percell_median_margin": (float(np.median(p_margin))
                                  if p_margin is not None else None),
        "percell_margin_null": null_median,
        "percell_margin_excess": (float(np.median(p_margin) - null_median)
                                  if (p_margin is not None and null_median is not None)
                                  else None),
    }
    with open(out / "annotation_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    counts.to_frame("n_cells").to_csv(out / "celltype_counts.csv")
    if "celltype_subtype" in adata.obs:
        # 亚型计数表带上「父谱系」与「是否真细分到亚型」两列：下游（平台页面、
        # 报告）要按父谱系上色、并区分「亚型」与「父谱系_unspecified」。
        # 只写一列细胞数时，调用方只能靠名字后缀猜，换个命名就崩。
        _parent_of: dict[str, str] = {}
        for cid, sname in (subtype_info.get("assign") or {}).items():
            par = str(label_map.get(str(cid), ""))
            if par and str(sname) not in _parent_of:
                _parent_of[str(sname)] = par
        _rows = []
        for name, n in adata.obs["celltype_subtype"].value_counts().items():
            s = str(name)
            par = _parent_of.get(s, "")
            if not par:
                if s.endswith("_unspecified"):
                    par = s[: -len("_unspecified")]
                elif s.startswith("Unresolved_"):
                    par = s[len("Unresolved_"):]
            real = not (s == "Unresolved" or s.endswith("_unspecified")
                        or s.startswith("Unresolved_"))
            _rows.append({"celltype_subtype": s, "parent": par,
                          "n_cells": int(n), "is_subtype": int(real)})
        pd.DataFrame(_rows).to_csv(out / "subtype_counts.csv", index=False)

    # 第三个面板原来是「per-cell margin」，颜色几乎全同、读不出任何结论；
    # 换成每簇 margin 的条形图——它直接回答「哪些簇的注释不可靠」。
    n_types = int(adata.obs["celltype"].nunique())
    # Unresolved 是「没判出来」而不是一个细胞类型，给它灰色；用调色板轮转
    # 会让它拿到红色，读图时容易被误当成「判错的类型」。
    _cats = (list(adata.obs["celltype"].cat.categories)
             if hasattr(adata.obs["celltype"], "cat")
             else sorted(adata.obs["celltype"].astype(str).unique()))
    # 图例按固定生物学顺序排（上皮→成纤维→内皮→免疫→…），与网页端一致；
    # 不重排的话图例是字母序，同一个人在图文之间要来回找同一个类型。
    if hasattr(adata.obs["celltype"], "cat"):
        _order = sorted(_cats, key=lambda c: (lineage_rank(str(c)), str(c)))
        adata.obs["celltype"] = adata.obs["celltype"].cat.reorder_categories(_order)
        _cats = _order
    # 按谱系名取固定色（不再按类别顺序轮转）：同一类型在任何一张图、
    # 以及网页交互图里都是同一种颜色。
    # 先排序预热：未登记的类型从补充色池里按「先到先得」取色，
    # 预热后同一批名字在任何运行顺序下拿到的颜色都一样。
    warm_lineage_colors(_cats)
    adata.uns["celltype_colors"] = [lineage_color(str(c)) for c in _cats]
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2))
    sc.pl.umap(adata, color="celltype", ax=axes[0], show=False, size=7, alpha=.85,
               legend_loc="right margin", frameon=False,
               title=f"Lineage \u00b7 {n_types} types")
    if "state" in adata.obs:
        sc.pl.umap(adata, color="state", ax=axes[1], show=False, size=7, alpha=.85,
                   legend_loc="right margin", frameon=False,
                   title="State: proliferation")
    else:
        # 连续 margin 色阶铺在 UMAP 上几乎是一片浅色（中位 margin 0.77），读不出
        # 任何结论；改画「已判定 / 未解析」二分类——回答的是「不确定的细胞落在
        # 哪一块」，和第三面板的「哪个簇不可靠」互为补充而不是重复。
        unresolved = adata.obs["celltype"].astype(str).eq("Unresolved")
        adata.obs["_assign"] = pd.Categorical(
            np.where(unresolved, "Unresolved", "Assigned"),
            categories=["Assigned", "Unresolved"])
        adata.uns["_assign_colors"] = [PALETTE[0], MUTED]
        sc.pl.umap(adata, color="_assign", ax=axes[1], show=False, size=7,
                   alpha=.8, legend_loc="right margin", frameon=False,
                   title=f"Unresolved \u00b7 {int(unresolved.sum()):,} cells "
                         f"({unresolved.mean() * 100:.1f}%)")

    ax = axes[2]
    cm = (adata.obs.groupby("leiden", observed=True)["cluster_margin"]
          .median().sort_values())
    bad = cm <= 0.1
    ax.barh([str(i) for i in cm.index], cm.to_numpy(), height=.72, linewidth=0,
            color=[BAD if b else PALETTE[0] for b in bad])
    ax.axvline(0.1, color=BAD, ls=(0, (4, 3)), lw=1.2)
    ax.set_xlabel("Median cluster margin")
    ax.set_ylabel("Leiden cluster")
    ax.set_title(f"Assignment certainty \u00b7 {int(bad.sum())} of {len(cm)} "
                 "clusters at or below 0.1")
    ax.grid(False, axis="y")
    # 条末写数值：margin 彼此接近时，光看长度分不出高低
    for i, v in enumerate(cm.to_numpy()):
        ax.annotate(f"{v:.2f}", (v, i), xytext=(4, 0), textcoords="offset points",
                    va="center", fontsize=7.5, color=INK_2)
    ax.set_xlim(0, float(cm.max()) * 1.18 if len(cm) else 1.0)
    fig.tight_layout()
    _save(fig, out, "umap_annotation")
    plt.close(fig)
    # 辅助列只为画图，不留在交付的 h5ad 里
    adata.obs.drop(columns=["_assign"], inplace=True, errors="ignore")
    adata.uns.pop("_assign_colors", None)

    # ---------- 平滑对照图：平滑是后处理，必须能一眼看出「改了哪些细胞」
    # 只有数字（改了多少 %）时读者无法判断这是「边界上的噪声被抹平」还是
    # 「整片区域被换掉」——后者意味着平滑过头了。用空间图直接看效果与代价。
    if smooth_info.get("enabled") and "celltype_smoothed" in adata.obs:
        plot_smoothing(adata, smooth_info, _cats, out)

    # ---------- 亚型图：只有真的分出亚型才画（1K panel 上常常分不出）
    if "celltype_subtype" in adata.obs:
        _sub_cats = [c for c in adata.obs["celltype_subtype"].cat.categories
                     if not str(c).endswith("_unspecified") and str(c) != "Unresolved"]
        if _sub_cats:
            warm_lineage_colors([str(c) for c in adata.obs["celltype_subtype"].cat.categories])
            adata.uns["celltype_subtype_colors"] = [
                lineage_color(str(c)) for c in adata.obs["celltype_subtype"].cat.categories]
            fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.0),
                                     gridspec_kw={"width_ratios": [1.35, 1]})
            sc.pl.umap(adata, color="celltype_subtype", ax=axes[0], show=False, size=6,
                       alpha=.85, legend_loc="right margin", legend_fontsize=6.5,
                       legend_fontoutline=1.6, frameon=False,
                       title=f"Subtype \u00b7 {len(_sub_cats)} resolved")
            _vc = adata.obs["celltype_subtype"].value_counts().head(14)[::-1]
            axes[1].barh([str(i) for i in _vc.index], _vc.to_numpy(), height=.72,
                         linewidth=0, color=[lineage_color(str(i)) for i in _vc.index])
            axes[1].set_xlabel("Cells")
            axes[1].set_title("Subtype composition (top 14)")
            axes[1].grid(False, axis="y")
            for i, v in enumerate(_vc.to_numpy()):
                axes[1].annotate(f"{v:,}", (v, i), xytext=(4, 0),
                                 textcoords="offset points", va="center",
                                 fontsize=7, color=INK_2)
            axes[1].set_xlim(0, float(_vc.max()) * 1.2)
            fig.tight_layout()
            _save(fig, out, "umap_subtype")
            plt.close(fig)
            # 亚型 marker 点图：直接回答「这几个亚型是靠什么基因分开的」
            _subgenes = [g for rows in (subtype_info.get("marker_check") or {}).values()
                         for g, v in rows.items() if "none" not in str(v.get("via"))]
            _subgenes = list(dict.fromkeys(_subgenes))[:48]
            if len(_subgenes) >= 3:
                try:
                    dp2 = sc.pl.dotplot(adata, var_names=_subgenes,
                                        groupby="celltype_subtype", standard_scale="var",
                                        show=False, return_fig=True, cmap=SEQ_NAME,
                                        figsize=(10.5, max(2.6, 0.34 * len(_sub_cats) + 1.8)))
                    _save(dp2, out, "subtype_dotplot")
                except Exception as exc:  # noqa: BLE001
                    print(f"[warn] 亚型 dotplot 跳过: {type(exc).__name__}: {exc}")

    # 下游模块（lr_comm / niche_map / gene_export）优先读 celltype_cluster，
    # 但那一列是 p1 阶段粗 Marker 的预注释；最终谱系判定在 celltype 里。
    # 把最终簇级标签同步到 celltype_cluster（旧值留 celltype_preliminary），
    # 否则模块会拿走 p1 的旧标签（基准 Phase 0 实测：6K 脑 p1 预注释簇 0 为
    # Proliferating/Unassigned，最终是 Oligodendrocyte；两列一致率仅 7%）。
    if "celltype_cluster" in adata.obs:
        adata.obs["celltype_preliminary"] = adata.obs["celltype_cluster"]
    adata.obs["celltype_cluster"] = adata.obs["celltype"]
    adata.write_h5ad(out / "adata_annotated.h5ad", compression="gzip")

    try:
        sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon", n_genes=15)
        sc.get.rank_genes_groups_df(adata, group=None).to_csv(out / "cluster_top_markers.csv", index=False)
        flat = list(dict.fromkeys([g for genes in assayable.values() for g in genes]))
        # 行只写 0/1/2 时读图的人不知道那是什么簇，把谱系名拼进分组标签
        lab_map = adata.obs.groupby("leiden", observed=True)["celltype"].agg(
            lambda x: x.value_counts().idxmax())
        # 行的顺序：按簇号数值排（0,1,2,…,10），而不是 scanpy 默认的字符串序，
        # 否则会出现 0,1,10,11,2 这种看着像乱序的排列。
        raw = list(adata.obs["leiden"].cat.categories) \
            if hasattr(adata.obs["leiden"], "cat") else list(adata.obs["leiden"].unique())

        def _ord(g):
            try:
                return (0, float(g))
            except (TypeError, ValueError):
                return (1, 0.0)

        cats = sorted(raw, key=_ord)
        names_ = [f"{g} \u00b7 {lab_map.get(g, '')}" for g in cats]
        adata.obs["cluster_label"] = pd.Categorical(
            [f"{g} \u00b7 {lab_map.get(g, '')}" for g in adata.obs["leiden"]],
            categories=names_)

        # 列的顺序：按各簇平均表达做层次聚类，共表达的 marker 相邻，
        # 比按 marker 表里的原始顺序排更容易看出「这一组是这个谱系的证据」。
        # optimal_ordering=True 是关键：默认叶序只保证拓扑正确，同一谱系的
        # marker 会散落在两端（KRT8 和 KRT18 中间夹着 CD68）；按相邻距离
        # 最优重排后才会连成块。
        try:
            from scipy.cluster.hierarchy import leaves_list, linkage
            ex = adata[:, flat].to_df()
            ex["_c"] = adata.obs["cluster_label"].to_numpy()
            prof = ex.groupby("_c", observed=True).mean()
            prof = prof.loc[[n for n in names_ if n in prof.index]]
            if prof.shape[0] >= 3 and prof.shape[1] >= 3:
                order = leaves_list(linkage(prof.T.to_numpy(), method="average",
                                            metric="correlation",
                                            optimal_ordering=True))
                flat = [flat[i] for i in order]
        except Exception as exc:  # noqa: BLE001 - 排序失败不该让图出不来
            print(f"[warn] marker 列聚类跳过: {type(exc).__name__}: {exc}")

        dp = sc.pl.dotplot(adata, var_names=flat, groupby="cluster_label",
                           standard_scale="var", show=False, return_fig=True,
                           cmap=SEQ_NAME, figsize=(9.8, max(2.8, 0.42 * len(cats) + 1.6)))
        _save(dp, out, "marker_dotplot")
    except Exception as exc:
        print(f"[warn] marker 排序失败: {type(exc).__name__}: {exc}")

    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
