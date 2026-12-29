#!/usr/bin/env python3
"""参考图谱标签转移（CellTypist），作为 marker 注释的独立交叉校验。

关键设计：
  - 逐细胞取最高分细类后，在簇内按粗谱系**逐票汇总**得到 share；多模型再按粗谱系共识
  - CellTypist 的细分类与我们的粗谱系不同层级，做 coarse 映射后再比较
  - 模型按物种自动选：panel 基因名大写（``EPCAM``）判为人，否则按小鼠；
    ``--model`` 可显式覆盖。参考图谱的物种必须与数据一致——跨物种时
    基因名根本对不上（小鼠写 ``Epcam``，人写 ``EPCAM``），重叠数为 0，
    整步会直接报 "No features overlap"。

多模型（v2）：单张图谱只能提供一种视角，且 Organ-specific 图谱常常不存在
（CellTypist 没有肾脏）。``--model`` 现在接受**逗号分隔的多个模型**：
  - 逐个跑，得到每个簇在每个模型下的标签与 share；
  - 按**粗谱系**做多数投票出 ``consensus``，并记录一致度 ``agreement``；
  - ``--compartment-only`` 里的模型（如泛组织免疫图谱 Immune_All_*）只对
    免疫谱系的簇采信——免疫图谱给出的「上皮」标签是硬塞，必须排除。
这样「没有专属图谱」的组织仍然能拿到免疫区室的独立证据，而不会被一张
不相关的图谱污染整份结果。

输入应为带注释的 h5ad（含 leiden 与 celltype）。
"""
from __future__ import annotations

import argparse
import json
import os
import re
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
from plotstyle import INK_2, PALETTE, OK as _OK, WARN as _WARN  # noqa: E402
_setup()


import celltypist
from celltypist import models

# 按物种给的默认参考：人用泛癌图谱（上皮/间质/免疫三类齐全），小鼠用肠图谱。
DEFAULT_MODEL = {"human": "Human_Colorectal_Cancer.pkl",
                 "mouse": "Adult_Mouse_Gut.pkl"}

# 参考细类名 → 粗谱系。规则按顺序匹配（先空前缀），用「归一化文本 + 正则」而不是
# 裸子串：参考图谱的命名跨组织差异极大（`Endo CLDN5 SLC7A5`、`Oligo_4`、
# `Micro-PVM_2`、`LummHR-SCGB`），子串匹配既漏（`endo` 不是 `endothelial`）
# 又误伤（`unknown` 里有 `nk`）。粗谱系的取值必须与 MxScope 自己的谱系名一致，
# 因为一致率是拿它和 marker 标签直接比字符串。
# 未覆盖的标签落到 "Other"：不参与投票，也不算一致率的分母。
LINEAGE_RULES: list[tuple[str, str]] = [
    # 脑：PDGFRA 同时是成纤维 marker，OPC 只认 OLIG 系与 COP/PDGFRA 标签本身
    ("OPC", r"(?<![a-z])opc(?![a-z])|(?<![a-z])cop(?![a-z])|pdgfra|"
            r"oligodendrocyte precursor|polydendrocyte"),
    ("Oligodendrocyte", r"oligo"),
    ("Astrocyte", r"astro|bergmann"),
    ("Ependymal", r"ependym"),
    ("Neuron", r"neuron|(?<![a-z])inn(?![a-z])|(?<![a-z])exc(?![a-z])|"
               r"(?<![a-z])l\d[a-z]?(?![a-z0-9])|chandelier|pvalb|"
               r"(?<![a-z])sst(?![a-z])|(?<![a-z])vip(?![a-z])|lamp5|sncg|"
               r"pax6|l6b|cux2|rorb|fezf2|oprk1|granule|purkinje|mitral|"
               r"granule cell|inhibitory|excitatory"),
    ("Endothelial", r"endothel|(?<![a-z])endo(?![a-z])|(?<![a-z])endo[ ]|"
                    r"lymph|(?<![a-z])ecs?(?![a-z0-9])|capillar|arter|"
                    r"(?<![a-z])vein(?![a-z])|venous|vas[- ]|"
                    r"stalk like ecs|tip like ecs"),
    ("Cardiomyocyte", r"cardiomyocyte|cardio"),
    # Tonsil 图谱（Cells_Human_Tonsil）用缩写：PB=plasmablast、PC=plasma cell。
    # 不写裸 "pc"：脑图谱的 PC 是 pericyte、肾脏的 PC 是主细胞（principal cell），
    # 会误伤。plasma 后加否定环视：Plasmacytoid dendritic cell 是髓系 DC。
    ("Plasma", r"plasma(?!cytoid)|plasmablast|(?<![a-z])pb(?![a-z])|pc precursor|"
               r"(iga|igg|igm) pc|short lived igm pc"),
    # 裸 PC = 脑图谱的 pericyte；但紧跟 committed/precursor 的是浆细胞谱系
    # （Tonsil: "PC committed Light Zone GCBC" / "Early PC precursor"），
    # 交给后面的 B / Plasma 规则。
    ("SmoothMuscle_Pericyte", r"smoothmuscle|smooth muscle|pericyte|"
                              r"(?<![a-z])myocyte|(?<![a-z])smc(?![a-z])|vsmc|"
                              r"(?<![a-z])pc(?![a-z0-9])(?! (?:committed|precursor))|myoepi"),
    ("Keratinocyte", r"keratinocyt"),
    ("Melanocyte", r"melanocyt"),
    ("Hepatocyte", r"hepatocyt"),
    ("Fibroblast", r"stromal|fibroblast|fibro|myofibro|mesenchymal|"
                   r"(?<![a-z])vlmc(?![a-z])|(?<![a-z])([amd] )?fib(?![a-z])|afib|"
                   r"mf fib|(?<![a-z])frc(?![a-z])|(?<![a-z])fdc(?![a-z])"),
    # Tonsil 图谱：NBC=naive B、MBC=memory B、MRC=memory B subset、GCBC=GC B、
    # DZ/LZ=暗区/亮区（生发中心 B 细胞状态）。
    ("B", r"b cell|b[_ ]?naive|bmem|(?<![a-z])b[_ ]?(?!asal)[a-z]{2,}|"
          r"germinal|earlygc|pregc|igkc|cd19|ms4a1|(?<![a-z])b(?![a-z])|"
          r"nbc|mbc|(?<![a-z])mrc(?![a-z])|gcbc|(?<![a-z])preb(?![a-z])|"
          r"(?<![a-z])dz(?![a-z])|(?<![a-z])lz(?![a-z])|dz lz|gc commited"),
    # Tonsil 图谱的 T/NK 缩写：T-Eff-Mem / T-Trans-Mem / T-helper / Tfr / DN。
    ("T_NK", r"t cell|cd4|cd8|(?<![a-z])nk(?![a-z])|(?<![a-z])ilc|"
             r"gamma delta|(?<![a-z])gd(?![a-z])|treg|nkt|lti|"
             r"(?<![a-z])t(?![a-z])|skp1|cd3d|cd247|"
             r"t helper|t eff|t trans|tfh|(?<![a-z])tfr(?![a-z])|"
             r"(?<![a-z])dn(?![a-z])|(?<![a-z])pret(?![a-z])|mait|"
             r"(?<![a-z])naive(?![a-z])"),
    # Tonsil 图谱：aDC1-3 与 *-Slan-like（slanDC/单核来源 DC）是髓系。
    ("Myeloid", r"macro|(?<![a-z])mac(?![a-z])|mono|dendritic|slan|"
                r"(?<![a-z])dcs?(?![a-z0-9])|(?<![a-z])dc\d|adc\d|cdc\d?|"
                r"(?<![a-z])pdc(?![a-z])|(?<![a-z])mdc|"
                r"neutrophil|mast|myeloid|basophil|eosinophil|micro|pvm|"
                r"(?<![a-z])mye(?![a-z])|(?<![a-z])mnp(?![a-z])|"
                r"granulocyt|myelocyt|hofbauer|kupffer|osteoclast"),
    ("Epithelial", r"epithel|goblet|enterocyte|enteroendocrine|tuft|paneth|crypt|"
                   r"colonocyte|chief|absorptive|tubul|podocyte|"
                   r"collecting duct|loop of henle|hepatocyte|tumor|tumour|"
                   r"malignant|cancer|stem|lum|basal|secretory|endocrine|"
                   r"(?<![a-z])ta(?![a-z])|(?<![a-z])isc|keratinocyt|"
                   r"(?<![a-z])ep(?![a-z])|(?<![a-z])cms\d|(?<![a-z])eec(?![a-z])|"
                   r"(?<![a-z])(pt|dct|tal|dtl|cnt|imcd|ccd|pec|ic)(?![a-z])|"
                   r"(?<![a-z])[amd]?tal(?![a-z])|(?<![a-z])[amd]?pt(?![a-z])|"
                   r"pt s\d|ccd ic|at al|datl|tal"),
]


def coarse(label: str) -> str:
    """参考细类 → MxScope 粗谱系名；认不出返回 Other。"""
    s = str(label).strip().lower().replace("_", " ").replace(".", " ")
    s = re.sub(r"\s+", " ", re.sub(r"[^a-z0-9]+", " ", s)).strip()
    # Tfh/Tfr 永远是 T 细胞（"Tfh-LZ-GC" 里的 LZ 不能落到 B 的生发中心状态规则）
    if re.search(r"tfh|tfr", s):
        return "T_NK"
    probe = f" {s} "  # 两端补空格，方便用 (?<!...) / (?![a-z0-9]) 做词边界
    for lineage, pat in LINEAGE_RULES:
        if re.search(pat, s) or re.search(pat, probe):
            return lineage
    return "Other"


def guess_species(var_names) -> str:
    """按基因符号大小写猜物种：人全大写（EPCAM），小鼠首字母大写（Epcam）。"""
    names = [str(g) for g in var_names if any(c.isalpha() for c in str(g))]
    if not names:
        return "unknown"
    upper = sum(1 for g in names if g.isupper()) / len(names)
    return "human" if upper >= 0.6 else "mouse"


IMMUNE_LINEAGES = ("T_NK", "B", "Plasma", "Myeloid")


def run_one(base, model_name: str, leiden: np.ndarray, clusters: list[str]) -> dict:
    """跑一个参考图谱，返回该模型逐簇的标签与 share。

    每个模型单独复制一份数据再改基因名：不同图谱的 feature 集不一样，
    在原对象上反复改名会让第二个模型的 overlap 变成 0。
    """
    # 自定义模型：传的是本机 .pkl 路径时不做 download（那会拿路径去当模型名），
    # 直接按文件加载。平台侧已经把路径限制在受信目录里（celltypist_models）。
    # 本机 models 目录已有同名 pkl 时也直接按文件/名字加载，不走 download_models：
    # 远程服务器上 download_models 的模型清单校验会把已安装的成人肾图谱等判成
    # "No models match"（实测 k14_full_srv2 / f5：文件名在服务器目录里且
    # Model.load(name) 能加载，但先调 download_models 就报错）。
    label = os.path.basename(str(model_name))
    target = str(model_name)
    if not os.path.isfile(target):
        try:
            installed = Path(models.models_path) / target
        except Exception:  # noqa: BLE001 - 取不到 models_path 时保持原行为
            installed = None
        if installed is not None and installed.is_file():
            target = str(installed)
        else:
            models.download_models(model=target, force_update=False)
    m = models.Model.load(model=target)

    a = base.copy()
    model_low: dict[str, str] = {}
    for g in m.features:
        model_low.setdefault(str(g).lower(), str(g))
    ren = {v: model_low[str(v).lower()] for v in a.var_names
           if str(v).lower() in model_low}
    if ren:
        a.var_names = [ren.get(v, v) for v in a.var_names]
        a.var_names_make_unique()
    overlap = sorted(ren.values())

    info = {"model": label, "n_model_features": int(len(m.features)),
            "n_overlap": int(len(overlap)), "n_labels": 0,
            "median_cell_confidence": 0.0, "usable": bool(overlap), "rows": {}}
    if not overlap:
        info["error"] = "no feature overlap with this panel"
        return info

    pred = celltypist.annotate(a, model=m, majority_voting=False)
    prob = pred.probability_matrix
    info["n_labels"] = int(prob.shape[1])
    info["median_cell_confidence"] = float(np.median(prob.max(axis=1)))
    labs = pred.predicted_labels["predicted_labels"].astype(str).to_numpy()
    for g in clusters:
        mask = leiden == g
        if not mask.any():
            continue
        info["rows"][g] = aggregate(labs[mask])
    return info


def aggregate(labs: np.ndarray) -> dict:
    """单簇细胞的逐细胞 argmax 细类标签 → 粗谱系口径的标签与 share。

    为什么要逐细胞投票，而不是把概率按粗谱系求和：参考图谱的细类数分布极不均衡
    （脑图谱 113 类里 85 类都是神经元亚型），求和口径等于按类数加权——CosMx 6K
    上实测每个簇、连内皮簇都会被加成 76% 神经元。逐细胞取分数最高的细类再
    按粗谱系数票，每一票权重相同，不受类数影响。

    share 是粗谱系得票率（0–1）；label_share 是票数最高细类的得票率。
    """
    labs = np.asarray(labs, dtype=object)
    n = len(labs) or 1
    cl = pd.Series([coarse(str(x)) for x in labs])
    vc = cl.value_counts()
    ctop = str(vc.index[0])
    share = float(vc.iloc[0] / n)
    within = pd.Series([str(x) for x, c in zip(labs, cl) if c == ctop]).value_counts()
    top1 = str(within.index[0])
    second_label = ""
    second_share = 0.0
    if len(vc) > 1:
        c2 = str(vc.index[1])
        second_share = float(vc.iloc[1] / n)
        w2 = pd.Series([str(x) for x, c in zip(labs, cl) if c == c2]).value_counts()
        second_label = str(w2.index[0])
    return {
        "label": top1,
        "share": share,
        "label_share": float(within.iloc[0] / n),
        "second_label": second_label,
        "second_share": second_share,
        "coarse": ctop,
    }


def vote(per_model: dict[str, dict], cluster: str, marker_label: str,
         compartment_only: set[str], min_share: float = 0.10) -> dict:
    """多模型按粗谱系投票。

    - ``compartment_only`` 的模型（泛组织免疫图谱）只在簇的 marker 谱系本身
      是免疫时才计入：让免疫图谱去判上皮，得到的标签一定是硬塞的。
    - share 太低的模型算弃权，避免「每个标签 3% 概率」的噪声也参与投票。
    """
    ballots: list[tuple[str, str, float]] = []
    for name, info in per_model.items():
        row = (info.get("rows") or {}).get(cluster)
        if not row:
            continue
        if name in compartment_only and marker_label not in IMMUNE_LINEAGES:
            continue
        if row["share"] < min_share or row["coarse"] == "Other":
            continue
        ballots.append((name, row["coarse"], row["share"]))

    if not ballots:
        return {"consensus": "", "agreement": 0.0, "n_ballots": 0,
                "ballots": ballots, "primary": ""}
    tally: dict[str, list[float]] = {}
    for _n, c, s in ballots:
        tally.setdefault(c, []).append(s)
    # 严格多数：必须过半数的投票模型一致才算共识。两张图谱各投一票不同谱系时
    # 不硬挑一个——按 share 挑会系统性偏向过度自信的模型（6K 上 MTG 把 80% 的
    # 细胞都判成 Oligo_4、置信度 0.9997，却把内皮簇也判成少突），此时应该如实
    # 报「无共识/无证据」，而不是给一个看似可靠的错标签。
    majority = [c for c, votes in tally.items() if len(votes) * 2 > len(ballots)]
    if not majority:
        return {"consensus": "", "agreement": 0.0, "n_ballots": len(ballots),
                "ballots": [[n, c, round(s, 4)] for n, c, s in ballots],
                "primary": ""}
    best = max(majority, key=lambda k: float(np.mean(tally[k])))
    agreement = len(tally[best]) / len(ballots)
    primary = max((b for b in ballots if b[1] == best), key=lambda b: b[2])[0]
    return {"consensus": best, "agreement": agreement,
            "n_ballots": len(ballots), "primary": primary,
            "ballots": [[n, c, round(s, 4)] for n, c, s in ballots]}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--p1", required=True)
    ap.add_argument("--out", default="runs/labeltransfer")
    ap.add_argument("--model", default="",
                    help="留空=按物种自动选；可写逗号分隔的多个模型做共识")
    ap.add_argument("--compartment-only", default="",
                    help="逗号分隔：这些图谱只对免疫谱系簇采信（泛组织免疫图谱用）")
    ap.add_argument("--labels", default="",
                    help="簇级 marker 注释表（cluster_scores.csv，含 leiden/label 两列）；"
                         "缺省退回读 h5ad 的 celltype 列众数（那是逐细胞初步标签，"
                         "常与簇级最终结论不同）")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(args.p1)
    print(f"[info] {adata.shape[0]:,} cells × {adata.shape[1]:,} genes")

    species = guess_species(adata.var_names)
    requested = [x.strip() for x in str(args.model or "").split(",") if x.strip()]
    if not requested:
        requested = [DEFAULT_MODEL.get(species, DEFAULT_MODEL["mouse"])]
    comp_only = {x.strip() for x in str(args.compartment_only or "").split(",") if x.strip()}
    print(f"[info] panel 物种判定 {species} → 参考模型 {requested}"
          + (f"（区室专用：{sorted(comp_only)}）" if comp_only else ""))

    if "leiden" not in adata.obs.columns:
        print("[error] 输入 h5ad 缺少 leiden 列，无法按簇进行参考转移", flush=True)
        return 2
    leiden = adata.obs["leiden"].astype(str).to_numpy()
    clusters = sorted(pd.unique(leiden), key=int)
    marker_map: dict[str, str] = {}
    if args.labels and Path(args.labels).is_file():
        # 优先用注释阶段落盘的簇级最终标签：transfer 拿到的 h5ad 是 p1（只能带
        # 逐细胞初步标签），按它取众数会得到「Proliferating / Plasma」这类与
        # 注释章 cluster_scores.csv 不一致的对照列，一致率全被算成冲突。
        lab = pd.read_csv(args.labels)
        if {"leiden", "label"}.issubset(lab.columns):
            marker_map = {str(k): str(v) for k, v in
                          zip(lab["leiden"], lab["label"])}
    if not marker_map:
        # 输入 h5ad 可能只有 leiden（例如联合对象/集成对象或老产物没有写
        # celltype），此时参考转移仍可独立完成；只是没有 marker 对照列，
        # 不能因此让整个参考转移（以及后面的裁决/报告）崩掉。
        col = ("celltype_cluster" if "celltype_cluster" in adata.obs.columns
               else "celltype" if "celltype" in adata.obs.columns else "")
        if col:
            marker = (adata.obs.groupby("leiden", observed=True)[col]
                      .agg(lambda s: s.astype(str).mode().iloc[0]).rename("marker_label"))
            marker_map = {str(k): str(v) for k, v in marker.items()}
        else:
            print("[warn] 未找到 --labels 文件，且 h5ad 没有 celltype_cluster/celltype 列；"
                  "参考转移继续，但无法计算与 marker 的一致率", flush=True)

    per_model: dict[str, dict] = {}
    for name in requested:
        try:
            info = run_one(adata, name, leiden, clusters)
        except Exception as exc:  # noqa: BLE001
            # 单个图谱拉不下来/不存在不该毁掉整步：其余模型的结果仍然有用，
            # 这里如实记录并在 summary 里标 unavailable。
            print(f"[warn] 模型 {name} 不可用（{type(exc).__name__}: {exc}）")
            per_model[name] = {"model": name, "usable": False, "rows": {},
                               "error": f"{type(exc).__name__}: {exc}"}
            continue
        print(f"[info] {name}: overlap {info['n_overlap']}/{info['n_model_features']}"
              f"，候选标签 {info['n_labels']}，中位置信度 "
              f"{info['median_cell_confidence']:.3f}")
        per_model[name] = info

    usable_models = [k for k, v in per_model.items() if v.get("usable")]
    if not usable_models:
        print("[warn] 没有任何模型可用（基因零重叠），本步输出空结果")

    # 逐簇出结果：主标签取「共识粗谱系里 share 最高的那个模型」的细类，
    # 这样既有多模型投票，也保留了可直接读的参考细胞类型名。
    MIN_CONF = 0.20
    rows, long_rows = [], []
    for g in clusters:
        mask = leiden == g
        v = vote(per_model, g, marker_map.get(g, ""), comp_only)
        prim = (per_model.get(v["primary"], {}).get("rows", {}).get(g) or {})
        rows.append({
            "leiden": g,
            "n": int(mask.sum()),
            "label": prim.get("label", ""),
            "share": float(prim.get("share", 0.0)),
            "label_share": float(prim.get("label_share", 0.0)),
            "second_label": prim.get("second_label", ""),
            "second_share": float(prim.get("second_share", 0.0)),
            "coarse": v["consensus"],
            "n_models": v["n_ballots"],
            "consensus_agreement": float(v["agreement"]),
            "primary_model": v["primary"],
        })
        for mname, minfo in per_model.items():
            mrow = (minfo.get("rows") or {}).get(g)
            if not mrow:
                continue
            long_rows.append({"leiden": g, "model": mname, **mrow,
                              "compartment_only": int(mname in comp_only)})

    by_cluster = pd.DataFrame(rows)
    by_cluster["marker_label"] = by_cluster["leiden"].map(marker_map).fillna("")
    by_cluster["agree"] = by_cluster["coarse"] == by_cluster["marker_label"]

    # 质量门：CosMx panel 只有几百个基因与参考图谱重叠时，转移结果常常是
    # 「每簇 share 都在 20% 上下、中位置信度 0.08」的噪声。这种结果如果被下游
    # 当作注释证据，会把 Unresolved 簇硬判成某个参考细胞类型。达不到门槛时
    # 明确标成不可用，只把 share 留作参考。
    # 置信度门槛取「最强的一张图谱」，不是各模型平均：多挂一个弱图谱
    # （如 Immune_All_Low 中位 0.056）不该把整步判死——它只是补充视角，
    # 真正决定可信度的是最 decisive 的那一个。
    med_conf = (float(max(per_model[m]["median_cell_confidence"]
                          for m in usable_models)) if usable_models else 0.0)
    by_cluster["reliable"] = ((by_cluster["share"] >= 0.5)
                              & (by_cluster["coarse"] != "")
                              & (by_cluster["coarse"] != "Other")
                              & (med_conf >= MIN_CONF))
    informative = bool(by_cluster["reliable"].any())
    by_cluster.to_csv(out / "labeltransfer_by_cluster.csv", index=False)
    if long_rows:
        pd.DataFrame(long_rows).to_csv(out / "labeltransfer_by_model.csv", index=False)

    # 一致率只在「有共识标签」的簇上算：区室专用模型不给上皮簇出标签，
    # 把这些簇算成「不一致」会把一致率压成 0%，读起来像两法全面冲突。
    _has = by_cluster["coarse"].astype(str) != ""
    agree = float(by_cluster.loc[_has, "agree"].mean()) if _has.any() else None
    # 只有一个区室可用（如没有专属组织的图谱，只跑了免疫泛图谱）时，
    # 一致率只对免疫谱系有意义，必须写进 note，否则会被当成整体一致率。
    comp_only_all = bool(comp_only) and set(usable_models).issubset(comp_only)
    model_label = ", ".join(os.path.basename(x) for x in usable_models)
    summary = {
        "model": model_label,
        # 原始路径单独留一份：报告只该显示模型文件名（带盘符/用户名的绝对
        # 路径对读者没用），但复现时得知道当时加载的是哪个文件。
        "model_paths": list(usable_models),
        "models": [
            {k: v.get(k) for k in ("model", "n_model_features", "n_overlap",
                                   "n_labels", "median_cell_confidence",
                                   "usable", "error")}
            | {"compartment_only": int(k in comp_only)}
            for k, v in per_model.items()
        ],
        "panel_species": species,
        "model_note": ("reference atlas is not tissue-matched; labels are a "
                       "coarse cross-check only"),
        "compartment_only_models": sorted(comp_only),
        "compartment_only_run": comp_only_all,
        "n_models_used": len(usable_models),
        # n_overlap 取各模型的最大值（最强的那个），n_model_features 也必须取
        # 最大值而不是求和：求和会把分母翻倍，把 10.8% 的重叠算成 5.4%，
        # 报告里「重叠太少」的原因就说不准了。逐模型的重叠在各 models 项里。
        "n_model_features": int(max((per_model[m]["n_model_features"] for m in usable_models), default=0)),
        "n_overlap": int(max((per_model[m]["n_overlap"] for m in usable_models), default=0)),
        # panel 自身有多少基因：判断「参考能不能用」要看 panel 被覆盖了多少，
        # 而不是模型的基因有多少落在这块 panel 上（1k panel 永远覆盖不了
        # 1 万基因模型的 20%，那个比值只能说明模型大，不说明参考没用）。
        "n_panel_genes": int(getattr(adata, "n_vars", 0) or 0),
        "n_labels": int(max((per_model[m]["n_labels"] for m in usable_models), default=0)),
        "median_cell_confidence": med_conf,
        "confidence_gate": MIN_CONF,
        "informative": informative,
        "n_reliable_clusters": int(by_cluster["reliable"].sum()),
        "mean_consensus_agreement": float(by_cluster["consensus_agreement"].mean()),
        "n_clusters_total": int(len(by_cluster)),
        "n_clusters_with_evidence": int(_has.sum()),
        "cluster_level_agreement_coarse": agree,
        "by_cluster": by_cluster.to_dict(orient="records"),
    }
    # 一个模型都没跑起来时，把「为什么没有」写进 summary 并在画图前退出：
    # 以前这里会照常画一张全是「—」的空柱图，前端和报告都得靠猜是"没差异"
    # 还是"没跑成"。空图比没有图更误导。
    if not usable_models:
        summary["skipped_reason"] = "；".join(
            f"{m}：{str(v.get('error') or '不可用')[:160]}"
            for m, v in per_model.items()) or "没有指定可用的参考图谱"
        summary["informative"] = False
    with open(out / "labeltransfer_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    if not usable_models:
        print(f"[warn] 参考转移未产出图象：{summary['skipped_reason']}")
        return 0

    print(f"[info] 使用模型 {usable_models}"
          + (f"（其中 {sorted(comp_only & set(usable_models))} 仅免疫区室）"
             if comp_only else ""))
    print("[info] 各簇（多模型共识）:")
    for _, r in by_cluster.iterrows():
        flag = "OK  " if r["agree"] else "DIFF"
        if not r["reliable"]:
            flag = "n/a "
        votes = f"{int(r['n_models'])}票/{r['consensus_agreement'] * 100:.0f}%"
        print(f"   {flag} {r['leiden']:>3} n={r['n']:>7,}  {str(r['label'])[:30]:<30s} "
              f"share={r['share'] * 100:4.1f}%  -> {str(r['coarse']):<20s} "
              f"[{votes}] | marker={r['marker_label']}")
    print(f"[info] 簇级粗谱系一致率 "
          f"{(f'{agree * 100:.1f}%' if agree is not None else '未评估（无簇拿到共识标签）')}"
          f"  | 单细胞中位置信度 {med_conf:.3f}")
    if not informative:
        print(f"[warn] 转移结果不可用作注释证据：中位置信度 {med_conf:.2f} < {MIN_CONF}，"
              f"或每簇 share < 50%。这通常是 panel 与参考图谱重叠基因太少"
              f"（本次 {summary['n_overlap']:,} 个）或组织/物种不匹配所致。")
    else:
        print(f"[info] 可用簇 {int(by_cluster['reliable'].sum())}/{len(by_cluster)}")
    if comp_only_all:
        print("[info] 本次只用了泛组织免疫图谱：一致率仅在免疫谱系上有意义，"
              "上皮/间质列的参考标签请忽略")

    # 原来竖排柱 + 柱顶竖排标签：标签互相压、y 轴固定到 150 白占一半版面。
    # 换成横向条形：簇 ID 与细胞类型名放左侧一行读完，数值标在条末。
    from matplotlib.patches import Patch
    from plotstyle import MUTED
    n_c = len(by_cluster)
    fig, ax = plt.subplots(figsize=(8.6, max(2.8, 0.46 * n_c + 1.4)))
    y = np.arange(n_c)
    share = by_cluster["share"].to_numpy() * 100
    colors = [MUTED if not rel else (_OK if a else _WARN)
              for rel, a in zip(by_cluster["reliable"], by_cluster["agree"])]
    ax.barh(y, share, height=.66, linewidth=0, color=colors)
    ax.set_yticks(y)
    # 区室专用模型的运行里，非免疫簇没有共识标签：标成「no evidence」而不是
    # 留一个空白行——空白会被读成「忘了画」。
    ax.set_yticklabels([f"{int(r['leiden'])} \u00b7 {(str(r['label'])[:26] or 'no evidence')}"
                        for _, r in by_cluster.iterrows()], fontsize=8.5)
    ax.invert_yaxis()
    for i, v in enumerate(share):
        ax.annotate(f"{v:.1f}%" if v > 0 else "\u2014", (v, i), xytext=(4, 0),
                    textcoords="offset points", va="center",
                    fontsize=8, color=INK_2)
    ax.set_xlim(0, max(60.0, float(share.max()) * 1.2))
    ax.set_xlabel("Summed probability share (%)")
    ax.set_ylabel("Leiden cluster \u00b7 transferred cell type")
    ax.grid(False, axis="y")
    n_ok = int(by_cluster["agree"].sum())
    if informative:
        ax.set_title(f"CellTypist transfer \u00b7 {n_ok}/{n_c} clusters agree "
                     "with marker label")
        handles = [Patch(color=_OK), Patch(color=_WARN)]
        labels = ["agrees with marker label", "differs"]
    else:
        # 全部低于门槛时不能写「0/8 一致」——那会被读成「两法冲突」，
        # 实际是这套参考根本不适合当前 panel。
        ax.set_title(f"CellTypist transfer \u00b7 not informative "
                     f"(median confidence {med_conf:.2f} < {MIN_CONF})")
        handles = [Patch(color=MUTED)]
        labels = ["below confidence gate"]
    if comp_only_all:
        ax.set_title(f"Immune-compartment atlas only \u00b7 "
                     f"{len(usable_models)} model(s), immune clusters only")
    ax.legend(handles=handles, labels=labels,
              frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    _save(fig, out, "labeltransfer_bars")
    plt.close(fig)
    # 多模型对照图：一眼看出「两个图谱到底谁在说什么」，比读表快。
    # 关键是不能只画 share：区室专用模型（如 Immune_All_*）对上皮/间质簇本来就
    # 不该投票，这些簇的柱子看着有高度却没有共识标签。整行底色标灰、右侧写
    # 「not in consensus」，才不会把「有柱 = 有结论」读错。
    if len(usable_models) >= 2 and long_rows:
        ldf = pd.DataFrame(long_rows)
        _models = list(ldf["model"].unique())
        # 行底色要在柱子之前画，否则会盖住条形
        fig, ax = plt.subplots(figsize=(9.2, max(2.8, 0.46 * n_c + 1.4)))
        _h = 0.8 / max(1, len(_models))
        excluded = [i for i, c in enumerate(by_cluster["coarse"].astype(str)) if c == ""]
        for i in excluded:
            ax.axhspan(i - 0.5, i + 0.5, color=MUTED, alpha=0.12, zorder=0,
                       linewidth=0)
        for j, mname in enumerate(_models):
            sub = ldf[ldf["model"] == mname].set_index("leiden")
            vals = [float(sub.loc[c, "share"] * 100) if c in sub.index else 0.0
                    for c in by_cluster["leiden"]]
            ax.barh(np.arange(n_c) + (j - (len(_models) - 1) / 2) * _h, vals,
                    height=_h * 0.92, linewidth=0,
                    color=PALETTE[j % len(PALETTE)], zorder=2,
                    label=mname.replace(".pkl", ""))
        ax.set_yticks(np.arange(n_c))
        ax.set_yticklabels([f"{int(c)}" for c in by_cluster["leiden"]], fontsize=8.5)
        ax.invert_yaxis()
        ax.set_xlabel("Summed probability share (%)")
        ax.set_ylabel("Leiden cluster")
        ax.grid(False, axis="y")
        # 右侧一列写共识粗谱系；没有共识的写破折号。不写英文说明小字——
        # 那段话只对「区室专用图谱」这一种情形成立，换样本/换图谱就是错的。
        _xmax = max(20.0, float((ldf["share"].max() if len(ldf) else 0.0) * 100) * 1.55)
        ax.set_xlim(0, _xmax)
        for i, (_, r) in enumerate(by_cluster.iterrows()):
            txt = str(r["coarse"]) or "\u2014"
            ax.annotate(txt, (_xmax * 0.99, i), xycoords=("data", "data"),
                        ha="right", va="center", fontsize=7.6,
                        color=MUTED if txt == "\u2014" else INK_2)
        n_ex = len(excluded)
        _sub = (f"{n_ex}/{n_c} clusters without consensus" if n_ex
                else "all clusters in consensus")
        ax.set_title("Per-atlas top1 share \u00b7 consensus = coarse-lineage vote\n"
                     + _sub, fontsize=9.5)
        # 图例放轴外下方：放轴内会压在灰色行上，读起来像该行也进了共识
        ax.legend(frameon=False, fontsize=8, ncol=len(_models),
                  loc="upper center", bbox_to_anchor=(0.5, -0.11))
        fig.tight_layout()
        _save(fig, out, "labeltransfer_models")
        plt.close(fig)
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
