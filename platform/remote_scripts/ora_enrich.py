#!/usr/bin/env python3
"""通路富集（ORA）——给一份差异基因列表找「它属于哪些已知功能类别」。

为什么这里必须把背景锁死在 panel 内

* ORA 的超几何检验里，背景 N 必须是「这次真的测到的基因」，不是全基因组。
  CosMx 的 1K panel 只有 1000 个基因，拿 2 万基因做背景会把 p 值压到 1e-12
  这种量级——但那只是「panel 里没有这些基因」的另一种说法，不是生物学结论。
* 同理，一条通路如果在本 panel 里只有 3 个基因，即便全命中也不能算显著：
  它说明的是 panel 覆盖不足。这类通路标 ``undercovered``，不报 p 值。

输入二选一

* ``--de``：样本间差异（pseudobulk）的 ``de_between.csv``，按 q / logFC 筛；
* ``--genes``：直接给基因列表（逗号分隔），用于验证自己的候选集。

输出（前端与报告按文件名取）

    ora_results.csv     每条通路的 覆盖/命中/p/q/命中基因
    ora_bar.png/pdf     富集条形图（-log10 q）
    ora_matrix.png/pdf  通路 × 命中基因 的命中矩阵
    ora_summary.json    汇总（输入基因数、背景大小、不可评估通路清单、基因集来源）
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_SYS = sys
_SYS.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import (BAD, GRID, INK_2, MUTED, OK, PALETTE,  # noqa: E402
                       no_grid, save as _save, setup as _setup)

_setup()

# 内置参考集：**不是权威数据库**，是一组免疫/肿瘤微环境/常见组织的经典基因组合，
# 专门挑 CosMx 面板上大概率存在的基因。正式分析请用 --gmt 提供 MSigDB/KEGG
# 导出的 GMT（gseapy、GSEA、Enrichr 都认这个格式）。每条控制在 5–15 个基因：
# 大而全的通路在 1K panel 上几乎必然「覆盖不足」，报了也没有解释力。
BUILTIN_GMT: dict[str, list[str]] = {
    "T cell core": ["CD3D", "CD3E", "CD3G", "CD2", "LCK", "CD28"],
    "T cell cytotoxic": ["CD8A", "CD8B", "GZMA", "GZMB", "GZMK", "PRF1", "NKG7"],
    "T cell exhaustion": ["PDCD1", "CTLA4", "LAG3", "HAVCR2", "TIGIT", "TOX"],
    "Treg": ["FOXP3", "IL2RA", "CTLA4", "IKZF2", "TNFRSF4"],
    "NK cell": ["NKG7", "GNLY", "KLRD1", "KLRF1", "PRF1", "NCAM1"],
    "B cell": ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "IGHM"],
    "Plasma cell": ["MZB1", "JCHAIN", "IGHG1", "IGKC", "SDC1", "XBP1"],
    "Myeloid core": ["CD68", "CD14", "LYZ", "AIF1", "TYROBP", "FCER1G"],
    "Macrophage M2": ["CD163", "MRC1", "MSR1", "F13A1", "MAF"],
    "Monocyte": ["S100A8", "S100A9", "FCGR3A", "VCAN", "CD14"],
    "Neutrophil": ["S100A8", "S100A9", "MPO", "ELANE", "FCGR3B"],
    "Dendritic cell": ["ITGAX", "CD1C", "CLEC9A", "LAMP3", "HLA-DRA"],
    "MHC class II presentation": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "CD74",
                                  "B2M", "TAP1", "PSMB9"],
    "MHC class I presentation": ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1"],
    "IFN-gamma response": ["STAT1", "IRF1", "CXCL9", "CXCL10", "IDO1", "GBP1"],
    "IFN-alpha response": ["ISG15", "IFI6", "MX1", "OAS1", "STAT2"],
    "Inflammatory cytokines": ["IL1B", "TNF", "IL6", "CXCL8", "CCL3", "CCL4"],
    "Lymphocyte chemokines": ["CCL19", "CCL21", "CXCL12", "CXCL13", "CCL5"],
    "Complement": ["C3", "C7", "CFB", "C1QA", "C1QB", "SERPING1"],
    "Epithelial core": ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7"],
    "Epithelial mesenchymal transition": ["VIM", "FN1", "ZEB1", "SNAI2",
                                          "TWIST1", "CDH2"],
    "Keratinization": ["KRT5", "KRT14", "KRT1", "KRT10", "KRT6A"],
    "Fibroblast ECM": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FAP"],
    "Smooth muscle": ["ACTA2", "TAGLN", "MYH11", "DES", "CNN1"],
    "Endothelial": ["PECAM1", "VWF", "KDR", "CDH5", "CLDN5"],
    "Angiogenesis": ["VEGFA", "KDR", "FLT1", "ANGPT2", "HIF1A"],
    "Hypoxia": ["HIF1A", "CA9", "VEGFA", "SLC2A1", "LDHA"],
    "Proliferation": ["MKI67", "TOP2A", "CCNB1", "CDK1", "PCNA"],
    "Apoptosis": ["BAX", "BAK1", "CASP3", "CASP8", "BCL2"],
    "Kidney tubule": ["PAX8", "LRP2", "AQP1", "KRT8", "KRT18"],
    "Kidney podocyte": ["NPHS1", "NPHS2", "PODXL", "WT1"],
    "Intestinal epithelium": ["CDX2", "KRT20", "MUC2", "VIL1"],
    "Mucus secretion": ["MUC2", "MUC5AC", "TFF3", "SPDEF"],
    "Adipocyte": ["ADIPOQ", "FABP4", "PPARG", "PLIN1"],
    "Hepatocyte": ["ALB", "APOA1", "TTR", "HP"],
    # ---- 以下为「小而专」的补充集：4–6 个基因一组 ----
    # 1K panel 只有 1000 个基因，一条 10–15 基因的通路常常只剩 2–3 个在 panel 内，
    # 于是整条被判覆盖不足、连 p 都不报。把通路拆窄以后，同样的数据能多测出几条。
    "T cell naive/memory": ["IL7R", "CCR7", "SELL", "TCF7", "LTB"],
    "T cell activation": ["CD69", "IL2RA", "TNFRSF9", "ICOS"],
    "Th1": ["IFNG", "CXCR3", "TBX21"],
    "Th17": ["RORC", "IL17A", "IL23R", "CCR6"],
    "Tissue-resident T": ["ITGAE", "CD69", "ITGA1"],
    "B cell follicle": ["CXCL13", "CR2", "TNFSF13B"],
    "Germinal center": ["AICDA", "BCL6", "MEF2B"],
    "Immunoglobulin": ["IGHG1", "IGHA1", "IGKC", "JCHAIN"],
    "Mast cell": ["TPSAB1", "CPA3", "KIT", "MS4A2"],
    "pDC": ["LILRA4", "CLEC4C", "IRF7"],
    "cDC1": ["CLEC9A", "XCR1", "BATF3"],
    "cDC2": ["CD1C", "FCER1A", "CLEC10A"],
    "Neutrophil granule": ["ELANE", "MPO", "PRTN3", "CTSG"],
    "Macrophage M1": ["NOS2", "IL1B", "CXCL9", "SOCS3"],
    "Macrophage lipid": ["APOE", "APOC1", "TREM2", "GPNMB"],
    "Complement classical": ["C1QA", "C1QB", "C1QC", "C2"],
    "Coagulation": ["F2", "F5", "PLG", "SERPINE1"],
    "Wound healing": ["TGFB1", "TIMP1", "SERPINE1", "CCN2"],
    "Basement membrane": ["COL4A1", "COL4A2", "LAMA1", "HSPG2"],
    "Elastic fiber": ["ELN", "FBN1", "MFAP4", "LOX"],
    "Adhesion junction": ["CDH1", "CTNNB1", "ITGB1", "VCL"],
    "Glycolysis": ["GAPDH", "PGK1", "PKM", "ENO1", "LDHA"],
    "Oxidative phosphorylation": ["NDUFA1", "ATP5F1A", "COX5A", "SDHB"],
    "Cholesterol synthesis": ["HMGCR", "SQLE", "LDLR", "INSIG1"],
    "ER stress / UPR": ["HSPA5", "DDIT3", "ATF4", "XBP1"],
    "Heat shock": ["HSPA1A", "HSP90AA1", "HSPB1", "DNAJB1"],
    "Proteasome": ["PSMB8", "PSMB9", "PSMA6", "PSMF1"],
    "Senescence": ["CDKN1A", "CDKN2A", "GLB1", "TP53"],
    "Autophagy": ["MAP1LC3B", "BECN1", "ATG5", "SQSTM1"],
    "NF-kB": ["NFKB1", "RELA", "TNFAIP3", "NFKBIA"],
    "JAK/STAT": ["JAK1", "STAT1", "STAT3", "SOCS1"],
    "MAPK/ERK": ["MAPK1", "MAPK3", "EGFR", "ETV4"],
    "PI3K/AKT/mTOR": ["PIK3CA", "AKT1", "MTOR", "PTEN"],
    "TGF-beta signaling": ["TGFB1", "TGFBR1", "SMAD3", "SKIL"],
    "Wnt signaling": ["CTNNB1", "LEF1", "AXIN2", "LGR5"],
    "Kidney proximal tubule": ["LRP2", "CUBN", "SLC34A1", "SLC5A2"],
    "Kidney distal/loop": ["UMOD", "SLC12A1", "KCNJ1", "CALB1"],
    "Kidney collecting duct": ["AQP2", "AQP3", "SCNN1G"],
    "Kidney glomerulus": ["NPHS1", "NPHS2", "PODXL", "CD2AP"],
    "Kidney injury": ["HAVCR1", "LCN2", "SPP1", "SOX9"],
    "Lung alveolar": ["SFTPC", "AGER", "SFTPB", "NKX2-1"],
    "Lung airway": ["KRT5", "TP63", "SCGB1A1", "FOXJ1"],
    "Liver sinusoid": ["LYVE1", "STAB2", "CLEC4G", "OIT3"],
    "Pancreas islet": ["INS", "GCG", "SST", "PDX1"],
    "Neuron": ["RBFOX3", "SYT1", "NEFL", "MAP2"],
    "Astrocyte": ["GFAP", "AQP4", "SLC1A2", "ALDH1L1"],
    "Oligodendrocyte": ["MBP", "PLP1", "MOG", "MAG"],
    "Microglia": ["P2RY12", "TMEM119", "CX3CR1", "CSF1R"],
    "Melanocyte": ["MLANA", "PMEL", "TYR", "MITF"],
    "Mesothelium": ["MSLN", "CALB2", "UPK3B"],
    "Skeletal muscle": ["DES", "ACTN2", "CKM", "MYH1"],
    "Cardiac muscle": ["TNNT2", "MYH7", "NPPA", "ACTC1"],
    "Interferon stimulated": ["ISG15", "IFIT1", "IFIT3", "MX1", "OAS2"],
    "Cytotoxic granules": ["GZMA", "GZMB", "GZMH", "PRF1", "GNLY"],
    "Chemokine receptors": ["CCR2", "CCR5", "CXCR4", "CXCR3"],
    "Immune checkpoint ligands": ["CD274", "PDCD1LG2", "LGALS9", "IDO1"],
    "Prostaglandin": ["PTGS2", "PTGES", "HPGD", "PLA2G4A"],
    "Stemness": ["PROM1", "LGR5", "SOX2", "ALDH1A1"],
}
BUILTIN_NOTE = ("内置参考集（免疫/肿瘤微环境/常见组织的经典组合，非权威数据库）。"
                "正式分析请用 MSigDB/KEGG 导出的 GMT。")


def read_gmt(path: str) -> dict[str, list[str]]:
    """读标准 GMT：``通路名<TAB>描述<TAB>基因1<TAB>基因2…``。"""
    sets: dict[str, list[str]] = {}
    with open(path, encoding="utf-8-sig") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            row = [c.strip() for c in row if c and c.strip()]
            if len(row) < 3:
                continue
            name = row[0]
            genes = [g for g in row[1:] if g and not g.startswith("http")]
            # 第二列常是描述（URL）；不是基因就当描述跳过
            genes = [g for g in genes if g.upper() == g or "_" in g or g.isupper()]
            if genes:
                sets[name] = genes
    return sets


def bh(pvals: np.ndarray) -> np.ndarray:
    """Benjamini–Hochberg；NaN 原样保留（不计入检验数）。"""
    out = np.full(pvals.shape, np.nan, dtype=float)
    ok = ~np.isnan(pvals)
    p = pvals[ok]
    if p.size == 0:
        return out
    order = np.argsort(p)
    ranked = p[order]
    n = p.size
    adj = ranked * n / (np.arange(n) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out[ok] = np.clip(adj, 0, 1)[np.argsort(order)]
    return out


def hypergeom_sf(k: int, N: int, K: int, n: int) -> float:
    """P(X >= k)：从 N 个里抽 n 个，其中 K 个是「通路基因」。"""
    from scipy.stats import hypergeom

    if k <= 0 or N <= 0 or K <= 0 or n <= 0:
        return 1.0
    return float(hypergeom.sf(k - 1, N, K, n))


def pick_genes(de_path: str, direction: str, q_cut: float, lfc_cut: float,
               top: int) -> tuple[list[str], dict]:
    """从样本间差异表里挑基因；显著不足时退回 top，并如实标注。"""
    df = pd.read_csv(de_path)
    if "gene" not in df.columns:
        raise SystemExit("[error] --de 需要含 gene 列的 CSV")
    if "logFC" in df.columns:
        df["_abs"] = df["logFC"].abs()
    else:
        df["_abs"] = 0.0
    sig = pd.Series(True, index=df.index)
    if "qval" in df.columns:
        sig &= df["qval"].fillna(1) < q_cut
    else:
        sig &= df.get("pval", pd.Series(1, index=df.index)).fillna(1) < q_cut
    sig &= df["_abs"] >= lfc_cut
    sub = df[sig]
    mode = "significant"
    if sub.empty:
        # 样本量不足时（3 vs 3）根本不会有显著基因：退回效应量最大的 top，
        # 但必须标出来，否则读者会把它当成「显著富集的基因」。
        sub = df.sort_values("_abs", ascending=False).head(top)
        mode = "fallback_top_effect"
    if direction == "up":
        sub = sub[sub["logFC"] > 0] if "logFC" in sub.columns else sub
    elif direction == "down":
        sub = sub[sub["logFC"] < 0] if "logFC" in sub.columns else sub
    sub = sub.sort_values("_abs", ascending=False).head(top)
    genes = [str(g).strip() for g in sub["gene"].tolist() if str(g).strip()]
    return genes, {"mode": mode, "n_rows_total": int(len(df)),
                   "q_cut": q_cut, "lfc_cut": lfc_cut, "top": top,
                   "direction": direction}


def panel_genes(h5ad: str) -> list[str]:
    """背景 = 本次真实测到的基因（panel）。"""
    import anndata as ad

    a = ad.read_h5ad(h5ad, backed="r")
    return [str(g) for g in a.var_names]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True, help="当前任务的 p1 h5ad（取 panel 基因做背景）")
    ap.add_argument("--de", default="", help="de_between.csv；与 --genes 二选一")
    ap.add_argument("--genes", default="", help="逗号分隔的基因列表")
    ap.add_argument("--direction", default="both", choices=("up", "down", "both"))
    ap.add_argument("--q", type=float, default=0.05)
    ap.add_argument("--lfc", type=float, default=1.0)
    ap.add_argument("--top", type=int, default=200)
    ap.add_argument("--gmt", default="", help="自定义 GMT；留空用内置参考集")
    ap.add_argument("--min-overlap", type=int, default=3,
                    help="命中基因少于该值的通路不报 p 值")
    ap.add_argument("--min-cover", type=int, default=0,
                    help="通路在 panel 内少于该基因数视为覆盖不足，不报 p 值；"
                         "0 = 按 panel 大小自适应（≥5000 用 5，否则 3）")
    ap.add_argument("--out", default="runs/ora")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    panel = panel_genes(args.h5ad)
    panel_up = {g.upper(): g for g in panel}
    N = len(panel_up)
    print(f"[info] 背景（panel 内基因）：{N}")

    # 覆盖门槛随 panel 自适应：1K panel 只有 1000 个基因，一条 10 基因的通路
    # 往往只剩 2–3 个在 panel 内，硬卡 5 会让整块结果一条都报不出来。
    # 门槛改变会影响「哪些通路有资格报 p」，所以必须写进 summary 让人看见。
    min_cover_auto = not int(args.min_cover or 0)
    min_cover = int(args.min_cover or 0) or (5 if N >= 5000 else 3)
    if min_cover_auto:
        print(f"[info] 覆盖门槛按 panel 自适应：panel 内至少 {min_cover} 个基因"
              f"（{N} 个基因的 panel）")

    gmt_src, gmt_note = "builtin", BUILTIN_NOTE
    if args.gmt:
        sets = read_gmt(args.gmt)
        gmt_src, gmt_note = Path(args.gmt).name, "用户提供的 GMT"
        print(f"[info] 基因集：{Path(args.gmt).name}（{len(sets)} 条）")
    else:
        sets = {k: list(v) for k, v in BUILTIN_GMT.items()}
        print(f"[info] 基因集：内置参考集（{len(sets)} 条）")

    # 输入基因
    meta: dict = {"source": "", "mode": ""}
    if args.genes.strip():
        raw = [g.strip() for g in args.genes.replace(";", ",").split(",") if g.strip()]
        meta.update({"source": "custom", "mode": "custom_list"})
        print(f"[info] 输入：自定义列表 {len(raw)} 个")
    elif args.de:
        raw, m = pick_genes(args.de, args.direction, args.q, args.lfc, args.top)
        meta.update({"source": Path(args.de).name, **m})
        print(f"[info] 输入：{Path(args.de).name} → {len(raw)} 个基因（{m['mode']}）")
        if m["mode"] == "fallback_top_effect":
            print("[warn] 没有通过阈值（q/logFC）的基因，退回效应量最大的 top——"
                  "这不是「显著富集」的输入", flush=True)
    else:
        raise SystemExit("[error] 需要 --de 或 --genes 之一")

    # 只保留在 panel 里的基因：不在 panel 的基因无法被检验，算进分母只会稀释
    genes = sorted({g for g in raw if g.upper() in panel_up})
    dropped = [g for g in raw if g.upper() not in panel_up]
    if len(genes) < 3:
        print(f"[error] 只有 {len(genes)} 个输入基因在 panel 内，无法做富集",
              file=sys.stderr)
        return 3
    gset = set(genes)
    n_input = len(gset)
    print(f"[info] 进入检验的基因：{n_input}（panel 外丢弃 {len(dropped)}）")

    rows: list[dict] = []
    for name, members in sets.items():
        in_panel = {g for g in (panel_up.get(str(x).upper()) for x in members) if g}
        hits = sorted(in_panel & gset)
        K, k = len(in_panel), len(hits)
        under = K < min_cover
        low_hit = k < args.min_overlap
        p = float("nan") if (under or low_hit) else hypergeom_sf(k, N, K, n_input)
        rows.append({
            "set": name, "n_set": len(members), "n_panel": K, "n_hit": k,
            "pval": p,
            "hits": ", ".join(hits[:20]),
            "status": ("undercovered" if under else
                       "low_hit" if low_hit else "tested"),
        })
    res = pd.DataFrame(rows)
    res["qval"] = bh(res["pval"].to_numpy())
    res["neg_log10_q"] = -np.log10(res["qval"].clip(lower=1e-300))
    res = res.sort_values(["qval", "n_hit"], ascending=[True, False],
                          na_position="last")
    res.to_csv(out / "ora_results.csv", index=False)

    tested = res[res["status"] == "tested"]
    sig = tested[tested["qval"].fillna(1) < 0.05]
    print(f"[info] 可检验 {len(tested)} 条，FDR<0.05 命中 {len(sig)} 条")

    # ---- 图 1：富集条形图（优先画显著，没有就画可检验里 q 最小的） ----------
    show = sig if len(sig) else tested.head(12)
    if len(show):
        d = show.sort_values("qval", ascending=False).tail(15)
        fig, ax = plt.subplots(figsize=(7.2, max(2.4, 0.42 * len(d) + 1.1)))
        colors = [BAD if q < 0.05 else MUTED for q in d["qval"].fillna(1)]
        ax.barh(range(len(d)), d["neg_log10_q"].fillna(0), color=colors, height=.68)
        ax.set_yticks(range(len(d)))
        ax.set_yticklabels([f"{s}" for s in d["set"]], fontsize=8)
        ax.axvline(-np.log10(0.05), color=GRID, ls="--", lw=1)
        for i, (_, r) in enumerate(d.iterrows()):
            ax.text(max(r["neg_log10_q"], 0) + .05, i,
                    f"{int(r['n_hit'])}/{int(r['n_panel'])}", va="center",
                    fontsize=7, color=INK_2)
        ax.set_xlabel("-log10 FDR", fontsize=8.5)
        ax.set_title("ORA enrichment  (label: hits / genes on panel)",
                     fontsize=10, loc="left")
        no_grid(ax)
        _save(fig, out, "ora_bar")
        plt.close(fig)

    # ---- 图 2：命中矩阵（通路 × 命中基因） ---------------------------------
    top_sets = (sig if len(sig) else tested.head(10))
    mat_sets = [s for s in top_sets["set"].tolist() if s][:12]
    hit_genes: list[str] = []
    for name in mat_sets:
        row = res[res["set"] == name].iloc[0]
        hit_genes += [g for g in str(row["hits"]).split(", ") if g]
    # 按出现次数排序，只留前 40 个，避免矩阵宽到看不清
    order = pd.Series(hit_genes).value_counts().index.tolist()[:40]
    if mat_sets and order:
        M = np.zeros((len(mat_sets), len(order)))
        for i, name in enumerate(mat_sets):
            hits = set(str(res[res["set"] == name].iloc[0]["hits"]).split(", "))
            for j, g in enumerate(order):
                M[i, j] = 1.0 if g in hits else 0.0
        fig, ax = plt.subplots(figsize=(max(5.0, 0.24 * len(order) + 2.2),
                                        max(2.2, 0.36 * len(mat_sets) + 1.2)))
        ax.imshow(M, aspect="auto", cmap="Purples", vmin=0, vmax=1.25)
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(order, rotation=90, fontsize=6.5)
        ax.set_yticks(range(len(mat_sets)))
        ax.set_yticklabels(mat_sets, fontsize=8)
        ax.set_title("Hit matrix (filled = gene in set ∩ input)",
                     fontsize=10, loc="left")
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0)
        _save(fig, out, "ora_matrix")
        plt.close(fig)

    # top 列表要给前端 JSON.parse，必须把 NaN 变成 null——直接 json.dumps(np.nan)
    # 会写出裸 NaN，JS 侧解析直接报错。
    top_rows: list[dict] = []
    for _, r in res.head(12).iterrows():
        q = r["qval"]
        top_rows.append({
            "set": str(r["set"]),
            "n_panel": int(r["n_panel"]),
            "n_hit": int(r["n_hit"]),
            "qval": None if pd.isna(q) else float(q),
            "status": str(r["status"]),
        })

    summary = {
        "gmt_source": gmt_src,
        "gmt_note": gmt_note,
        "n_sets": len(sets),
        "background": {"n_panel": N, "source": Path(args.h5ad).name},
        "input": {**meta, "n_input": n_input, "n_dropped_not_in_panel": len(dropped),
                  "dropped_examples": dropped[:20]},
        "thresholds": {"q": args.q, "lfc": args.lfc, "min_overlap": args.min_overlap,
                       "min_cover": min_cover, "min_cover_auto": min_cover_auto},
        "n_tested": int(len(tested)), "n_significant": int(len(sig)),
        "n_undercovered": int((res["status"] == "undercovered").sum()),
        "n_low_hit": int((res["status"] == "low_hit").sum()),
        "undercovered": res[res["status"] == "undercovered"]["set"].tolist(),
        "low_hit": res[res["status"] == "low_hit"]["set"].tolist(),
        "significant": sig["set"].tolist(),
        "top": top_rows,
        # 覆盖体检：这块 panel 上到底有多少通路「测得了」。测不了不等于没有，
        # 也不等于没有差异——这类结论必须由数字直接支撑，交给读者自己判断。
        "coverage": {
            "n_sets": len(sets),
            "n_testable": int(len(tested)),
            "n_undercovered": int((res["status"] == "undercovered").sum()),
            "testable_frac": (round(len(tested) / len(sets), 3) if sets else 0.0),
            "median_panel_genes": (float(res["n_panel"].median()) if len(res) else 0.0),
            "hint": ("panel 内可测通路偏少：多数基因集在这块 panel 上凑不够基因，"
                     "富集结果只能看方向。正式分析请提供与本 panel 匹配的 GMT。"
                     if sets and len(tested) / len(sets) < 0.5 else ""),
        },
        "files": [n for n in ("ora_results.csv", "ora_bar.png", "ora_bar.pdf",
                              "ora_matrix.png", "ora_matrix.pdf")
                  if (out / n).exists()],
    }
    (out / "ora_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    print("\n===== 富集结果（可检验通路） =====")
    for _, r in tested.head(15).iterrows():
        q = "  nan" if pd.isna(r["qval"]) else f"{r['qval']:.3g}"
        print(f"  {r['set']:<34s} hits={int(r['n_hit']):>2}/{int(r['n_panel']):<2} q={q}")
    if summary["undercovered"]:
        print(f"\n[info] 覆盖不足（panel 内 <{min_cover} 个基因）："
              f"{len(summary['undercovered'])} 条，未报 p 值")
    print(f"\n[done] {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
