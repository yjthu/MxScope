#!/usr/bin/env python3
"""谱系与组织特异的 marker 面板（人 / 鼠共用一个骨架）。

为什么单独一个文件：
  1. 原来的 ``cosmx_annotate.LINEAGES`` 混着鼠特异符号（``Ccl6``、``Lyz2``、
     ``H2-Ab1``），在人 panel 上一个都命中不了——不是数据没信号，是名字对不上；
  2. 「上皮」在肾、肠、肺里是三种完全不同的细胞。只判到 ``Epithelial`` 会丢掉
     全部分辨率，而 CosMx 论文级结果基本都要求到亚型（近端小管 / 肺泡 II 型 …）。

实现上的取巧：``cosmx_reader.resolve_genes`` 是**大小写不敏感**的，所以
``NPHS1`` 能匹配 ``Nphs1``。人鼠大多数基因符号只差大小写，因此面板只写一份，
靠 ``SPECIES_FIX`` 处理真正改名的少数（``Lyz2``↔``LYZ``、``Cyp3a11``↔``CYP3A4``…）。
这样人鼠双份不会变成两份要同步维护的表。

每个亚型都挂了 ``parent``（父谱系）：亚型只在父谱系已判定的簇里细分，
避免「肾小球内皮」抢走整个内皮谱系——亚型是细分，不是重新定类。
"""
from __future__ import annotations

from typing import Any

# ---------------------------------------------------------------- 谱系（粗分类）
# 符号写两侧都存在的那个（大小写由 resolve_genes 兜住）。
LINEAGES: dict[str, list[str]] = {
    "Epithelial": ["EPCAM", "CDH1", "KRT8", "KRT18", "KRT19", "KRT20", "PIGR", "OLFM4"],
    "Fibroblast": ["COL1A1", "COL1A2", "COL3A1", "PDGFRA", "DCN", "LUM", "WIF1", "SPOCK2"],
    "Endothelial": ["PECAM1", "CDH5", "FLT1", "EMCN", "VWF"],
    "T_NK": ["CD3E", "CD3D", "CD3G", "CD2", "NKG7", "GZMA", "TRAC", "IL7R"],
    "B": ["CD19", "MS4A1", "CD79A", "CD79B", "BANK1"],
    "Plasma": ["JCHAIN", "MZB1", "SDC1", "DERL3", "IGKC", "IGHG1"],
    "Myeloid": ["LYZ", "CD68", "ITGAM", "CSF1R", "FCGR3A", "CD74", "C1QA", "AIF1"],
    "SmoothMuscle_Pericyte": ["ACTA2", "TAGLN", "DES", "RGS5", "MYH11", "TPM2", "MYL9"],
}

# 真正的物种改名（只列符号确实不同的，纯大小写差异不用管）
SPECIES_FIX: dict[str, dict[str, str]] = {
    "human": {
        "LYZ2": "LYZ", "H2-AB1": "HLA-DRA", "H2-EB1": "HLA-DRB1", "CCL6": "",
        "FCGR3": "FCGR3A", "ITGAM": "ITGAM",
    },
    "mouse": {
        "LYZ": "Lyz2", "HLA-DRA": "H2-Ab1", "HLA-DRB1": "H2-Eb1", "FCGR3A": "Fcgr3",
        "C1QA": "C1qa", "BANK1": "Bank1",
    },
}

STATES: dict[str, list[str]] = {
    "Proliferating": ["MKI67", "TOP2A", "STMN1", "BIRC5", "TYMS", "HMGB2"],
}

# ------------------------------------------------- 组织级父谱系（tissue-only lineages）
# 粗谱系表只收跨组织通用的八类。脑、心、肌肉这些组织的实质细胞不在这八类里，
# 以前只能被硬塞进最接近的一类（星形胶质细胞被判成 Fibroblast、神经元无处可去），
# 那是**错标**，不是「不够精确」。所以按组织补父谱系：只有组织确定时才启用，
# 判不出来的样本行为与以前完全一致。
TISSUE_LINEAGES: dict[str, dict[str, list[str]]] = {
    "brain": {
        "Astrocyte": ["AQP4", "GFAP", "SLC1A2", "SLC1A3", "ALDH1L1", "GJA1"],
        "Oligodendrocyte": ["MBP", "PLP1", "MOG", "MAG", "CNP", "MOBP"],
        # OPC 刻意不用 PDGFRA：它同时是成纤维细胞的 marker，混进来会把血管周细胞判成 OPC
        "OPC": ["CSPG4", "OLIG1", "OLIG2", "SOX10", "VCAN"],
        "Neuron": ["SYT1", "SNAP25", "RBFOX3", "NEFL", "NEFM", "MAP2"],
        "Ependymal": ["FOXJ1", "TPPP3", "CAPS", "DNAI1"],
    },
    "heart": {
        "Cardiomyocyte": ["TNNT2", "MYH7", "NPPA", "TNNI3", "MYBPC3", "ACTC1"],
        "Adipocyte": ["ADIPOQ", "PLIN1", "LEP", "FABP4", "CFD"],
    },
    "skeletal_muscle": {
        "Myocyte": ["DES", "CKM", "MYH1", "MYH2", "ACTN2", "TNNT3"],
    },
    "skin": {
        "Keratinocyte": ["KRT14", "KRT5", "KRT1", "KRT10", "KRTDAP", "SBSN"],
        "Melanocyte": ["PMEL", "MLANA", "TYR", "DCT", "MITF"],
    },
    "liver": {
        "Hepatocyte": ["ALB", "APOA1", "APOB", "TTR", "HP", "SERPINA1"],
    },
}

# 组织特异覆盖：某些组织里同一个父谱系的主力 marker 与通用表不同，用这里的
# 基因集**整体替换**通用表（不是追加）——否则通用表里在该组织几乎不表达的
# marker（如淋巴结里 EPCAM、生发中心的 CD19/MS4A1 偏低）会把分数拖平。
# 只写「该组织公认的 canonical marker」：不按任何参照标签反推。
TISSUE_LINEAGE_OVERRIDES: dict[str, dict[str, list[str]]] = {
    "lymph_node": {
        # 生发中心 B：BCL6/AICDA/MME/RGS13 在 GC B 上高、CD19/MS4A1 反而下降
        "B": ["CD19", "MS4A1", "CD79A", "CD79B", "BANK1",
              "BCL6", "AICDA", "MME", "RGS13"],
        # 淋巴结髓系含大量巨噬细胞（APOE/SELENOP/MMP9/C1Q）与 pDC
        # （CLEC4C/IL3RA/GZMB/IRF7/IRF8/PTGDS）
        "Myeloid": ["LYZ", "CD68", "ITGAM", "CSF1R", "FCGR3A", "CD74",
                    "C1QA", "C1QB", "C1QC", "AIF1", "APOE", "SELENOP",
                    "MMP9", "CLEC4C", "IL3RA", "GZMB", "IRF7", "IRF8",
                    "PTGDS"],
        # 血管周细胞：取 pericyte 特异性 marker（RGS5/NOTCH3/PDGFRB/KCNJ8/ABCC9/
        # CSPG4）；ACTA2/TAGLN/TPM2/MYL9 与平滑肌/成纤维共享，在淋巴结里会把
        # pericyte 簇和血管内皮簇的分数拉平。
        "SmoothMuscle_Pericyte": ["RGS5", "NOTCH3", "PDGFRB", "CSPG4",
                                  "KCNJ8", "ABCC9"],
    },
}

# ------------------------------------------------------------------ 组织亚型面板
# 结构：组织 → 父谱系 → {亚型: [marker]}
# 只登记「在该组织里能靠 3–6 个基因分开」的亚型；分不开的宁可不写。
TISSUE_PANELS: dict[str, dict[str, dict[str, list[str]]]] = {
    "kidney": {
        "Epithelial": {
            "Podocyte": ["NPHS1", "NPHS2", "PODXL", "WT1", "PLA2R1"],
            "PT_proximal_tubule": ["SLC34A1", "LRP2", "CUBN", "SLC5A2", "AQP1",
                                   "SLC22A6", "SLC22A8", "ALDOB", "PCK1"],
            "TAL_loop_of_henle": ["UMOD", "SLC12A1", "KCNJ1", "CASR"],
            "DCT_distal_tubule": ["SLC12A3", "CALB1", "PVALB", "TRPM6"],
            "CD_principal": ["AQP2", "AQP3", "SCNN1G", "AVPR2"],
            "CD_intercalated": ["SLC4A1", "SLC26A3", "ATP6V1G3", "SLC26A7"],
            "ccRCC_tumor": ["CA9", "NDUFA4L2", "VEGFA", "HIF1A", "ENO2"],
        },
        "SmoothMuscle_Pericyte": {
            "Mesangial": ["PDGFRB", "ITGA8", "ACTA2", "MYH11", "DES"],
        },
        "Endothelial": {
            "Glomerular_endothelial": ["PLVAP", "EMCN", "ESAM"],
        },
        "Myeloid": {
            "Macrophage_C1Q": ["C1QA", "C1QB", "CD163", "MRC1"],
        },
    },
    "colon": {
        "Epithelial": {
            "Colonocyte": ["KRT20", "CEACAM7", "CA2", "SLC26A3", "MS4A12"],
            "Goblet": ["MUC2", "TFF3", "SPDEF", "CLCA1", "ATOH1"],
            "Enteroendocrine": ["CHGA", "CHGB", "PYY", "SCG3", "NEUROD1"],
            "Tuft": ["DCLK1", "POU2F3", "TRPM5", "IL25"],
            "Stem_TA": ["LGR5", "OLFM4", "ASCL2", "SMOC2"],
            "Paneth_like": ["DEFA5", "DEFA6", "REG4", "LYZ"],
        },
        "Myeloid": {
            "Macrophage_C1Q": ["C1QA", "C1QB", "CD163", "MRC1"],
        },
    },
    "stomach": {
        "Epithelial": {
            "Mucous_surface": ["MUC5AC", "TFF1", "GKN1", "MUC17"],
            "Mucous_neck": ["MUC6", "TFF2", "PGC"],
            "Parietal": ["ATP4A", "ATP4B", "GIF", "SLC4A2"],
            "Chief": ["LIPF", "PGA3", "PGA4", "PGA5"],
            "Enteroendocrine": ["CHGA", "SST", "GAST", "MLN"],
        },
    },
    "lung": {
        "Epithelial": {
            "AT1_alveolar": ["AGER", "PDPN", "HOPX", "RTKN2", "CAV1"],
            "AT2_alveolar": ["SFTPC", "SFTPA1", "SFTPA2", "SFTPB", "ABCA3", "NKX2-1"],
            "Ciliated": ["FOXJ1", "TPPP3", "CAPS", "PCDH"],
            "Club": ["SCGB1A1", "SCGB3A1", "CYP2F1"],
            "Basal": ["KRT5", "KRT14", "TP63", "KRT17"],
        },
        "Endothelial": {
            "Capillary_endothelial": ["CA4", "RGCC", "SLC6A4"],
        },
    },
    "liver": {
        "Epithelial": {
            "Hepatocyte": ["ALB", "APOA1", "TTR", "HNF4A", "APOB", "CYP3A4"],
            "Cholangiocyte": ["KRT19", "KRT7", "SOX9", "CFTR", "EPCAM"],
        },
        "Myeloid": {
            "Kupffer": ["CLEC4F", "MARCO", "CD68", "C1QA"],
        },
        "Endothelial": {
            "LSEC_sinusoid": ["CLEC4G", "STAB2", "LYVE1", "FCGR2B"],
        },
        "Fibroblast": {
            "HSC_stellate": ["LRAT", "ACTA2", "COL1A1", "DES"],
        },
    },
    "brain": {
        # 星形胶质/少突/OPC 现在是**独立父谱系**（见 TISSUE_LINEAGES），
        # 不再挂在 Fibroblast 下面细分——把它们当「成纤维的亚型」是错标。
        "Myeloid": {
            "Microglia": ["P2RY12", "TMEM119", "CX3CR1", "AIF1"],
            "Border_macrophage": ["CD163", "MRC1", "LYVE1"],
        },
        "Astrocyte": {
            "Reactive_astrocyte": ["GFAP", "VIM", "CD44", "SERPINA3"],
        },
        "Neuron": {
            "Excitatory_neuron": ["SLC17A7", "SATB2", "CAMK2A"],
            "Inhibitory_neuron": ["GAD1", "GAD2", "SLC32A1"],
        },
    },
    "breast": {
        "Epithelial": {
            "Luminal_HR": ["ESR1", "PGR", "GATA3", "FOXA1", "KRT19"],
            "Luminal_secretory": ["LTF", "CSN2", "ELF5"],
            "Basal_myoepithelial": ["KRT14", "KRT5", "TP63", "OXTR"],
        },
        "Fibroblast": {
            "Adipocyte": ["ADIPOQ", "PLIN1", "FABP4", "LEP"],
        },
    },
    "pancreas": {
        "Epithelial": {
            "Acinar": ["PRSS1", "CTRB1", "CELA3A", "CPA1", "PNLIP"],
            "Ductal": ["KRT19", "SOX9", "CFTR", "MUC1"],
            "Endocrine_beta": ["INS", "IAPP", "MAFA"],
            "Endocrine_alpha": ["GCG", "IRX2"],
            "Endocrine_delta": ["SST", "HHEX"],
        },
        "Fibroblast": {
            "Stellate": ["ACTA2", "COL1A1", "LRAT"],
        },
    },
}

# P1 补齐 CosMx 常见组织：皮肤 / 淋巴结 / 外周血 / 心肌 / 骨骼肌
TISSUE_PANELS.update({
    "skin": {
        "Keratinocyte": {
            "Basal_KC": ["KRT14", "KRT5", "KRT15", "COL17A1"],
            "Suprabasal_KC": ["KRT1", "KRT10", "KRTDAP", "SBSN"],
        },
        "Fibroblast": {
            "Dermal_fibroblast": ["DCN", "LUM", "PDGFRA", "COL1A1"],
        },
        "Myeloid": {
            "Langerhans": ["CD207", "CD1A", "CD1C"],
            "Macrophage_C1Q": ["C1QA", "C1QB", "CD163", "MRC1"],
        },
    },
    "lymph_node": {
        "B": {
            "Naive_B": ["MS4A1", "CD19", "IGHM", "IGHD", "TCL1A"],
            "Germinal_center_B": ["BCL6", "AICDA", "MME", "MKI67", "RGS13"],
            "Memory_B": ["CD27", "MS4A1", "IGHG1", "SERPINA9"],
        },
        "T_NK": {
            "CD4_T": ["CD4", "IL7R", "CD40LG", "CD3D"],
            "CD8_T": ["CD8A", "CD8B", "GZMK", "CD3D"],
            "Tfh": ["CXCR5", "PDCD1", "BCL6", "ICOS"],
            "Treg": ["FOXP3", "IL2RA", "CTLA4", "TNFRSF4"],
        },
        "Myeloid": {
            "DC": ["FCER1A", "CD1C", "CLEC9A", "BATF3"],
            "Macrophage_C1Q": ["C1QA", "C1QB", "CD163", "MRC1"],
        },
        "Endothelial": {
            "HEV_endothelial": ["ACKR1", "PLVAP", "SELP", "SELE"],
        },
    },
    "blood": {
        "T_NK": {
            "CD4_T": ["CD4", "IL7R", "CD40LG", "CD3D"],
            "CD8_T": ["CD8A", "CD8B", "GZMK", "CD3D"],
            "NK": ["NKG7", "GNLY", "KLRD1", "NCAM1"],
            "Treg": ["FOXP3", "IL2RA", "CTLA4", "TNFRSF4"],
        },
        "B": {
            "Naive_B": ["MS4A1", "CD19", "IGHM", "IGHD", "TCL1A"],
            "Memory_B": ["CD27", "MS4A1", "IGHG1", "SERPINA9"],
        },
        "Myeloid": {
            "Monocyte_classical": ["S100A8", "S100A9", "CD14", "FCN1", "VCAN"],
            "Monocyte_nonclassical": ["FCGR3A", "MS4A7", "CDKN1C", "LST1"],
            "DC": ["FCER1A", "CD1C", "CLEC9A", "BATF3"],
        },
    },
    "heart": {
        "Fibroblast": {
            "Cardiac_fibroblast": ["DCN", "LUM", "POSTN", "COL1A1"],
        },
        "Myeloid": {
            "Macrophage_C1Q": ["C1QA", "C1QB", "CD163", "MRC1"],
        },
    },
})

# 物种改名对组织面板同样适用（写在这里，避免每个基因都要在面板里写两遍）
TISSUE_SPECIES_FIX: dict[str, dict[str, str]] = {
    "mouse": {"CYP3A4": "Cyp3a11", "CYP2F1": "Cyp2f2", "DEFA5": "Defa5",
              "DEFA6": "Defa6", "PGA3": "Pga", "PGA4": "Pga", "PGA5": "Pga",
              "CSN2": "Csn2", "LEP": "Lep", "GKN1": "Gkn1", "MUC17": "Muc17"},
}

# 组织同义词（与 platform/services/atlases.py 的 TISSUE_ALIASES 保持一致）
TISSUE_ALIASES: dict[str, set[str]] = {
    "colon": {"colon", "colorectal", "crc", "large intestine", "结肠", "结直肠"},
    "intestine": {"intestine", "ileum", "jejunum", "duodenum", "gut", "小肠", "肠"},
    "stomach": {"stomach", "gastric", "胃"},
    "lung": {"lung", "pulmonary", "airway", "nsclc", "肺"},
    "liver": {"liver", "hepatic", "hcc", "肝", "肝脏"},
    "kidney": {"kidney", "renal", "nephro", "kirc", "kirp", "kich", "肾", "肾脏"},
    "brain": {"brain", "cortex", "glioblastoma", "gbm", "脑"},
    "breast": {"breast", "mammary", "brca", "乳腺"},
    "pancreas": {"pancreas", "pancreatic", "islet", "pdac", "胰", "胰腺"},
    "skin": {"skin", "melanoma", "皮肤"},
    "blood": {"blood", "pbmc", "peripheral blood", "血", "外周血"},
    "lymph_node": {"lymph node", "tonsil", "淋巴结", "扁桃体"},
    "heart": {"heart", "cardiac", "myocardium", "心肌", "心脏"},
    "skeletal_muscle": {"skeletal muscle", "muscle", "myotube", "骨骼肌", "肌肉"},
}


def canon_tissue(raw: str) -> str:
    s = str(raw or "").strip().lower().replace("_", " ").replace("-", " ")
    if not s:
        return ""
    for key, names in TISSUE_ALIASES.items():
        if s == key or s in names:
            return key
    best, best_len = "", 0
    for key, names in TISSUE_ALIASES.items():
        for n in names | {key}:
            if n and n in s and len(n) > best_len:
                best, best_len = key, len(n)
    return best


def _fix_genes(genes: list[str], species: str, table: dict[str, str]) -> list[str]:
    out: list[str] = []
    for g in genes:
        v = table.get(g.upper(), g)
        if v:  # 空串表示该物种没有这个基因
            out.append(v)
    return out


def lineages_for(species: str, tissue: str = "") -> dict[str, list[str]]:
    """谱系 marker（按物种替换改名基因）。

    给了 ``tissue`` 时并入该组织的额外父谱系（脑的星形胶质/少突/神经元等）。
    没给组织就只用通用八类：宁可少判，也不要在不确定组织时凭空多出几类，
    把本来判得对的谱系挤掉。
    """
    fix = SPECIES_FIX.get(species, {})
    table = dict(LINEAGES)
    tk = canon_tissue(tissue) or str(tissue or "").strip().lower()
    for ct, genes in (TISSUE_LINEAGES.get(tk) or {}).items():
        table.setdefault(ct, genes)   # 同名不覆盖：通用表里的定义更保守
    # 组织特异覆盖只在该组织明确时生效；整体替换同名父谱系的 marker 集
    for ct, genes in (TISSUE_LINEAGE_OVERRIDES.get(tk) or {}).items():
        table[ct] = list(genes)
    return {ct: _fix_genes(genes, species, fix) for ct, genes in table.items()}


def tissue_lineages(tissue: str) -> list[str]:
    """该组织专属的父谱系名（报告里要说明「这几类是按组织补的」）。"""
    tk = canon_tissue(tissue) or str(tissue or "").strip().lower()
    return list((TISSUE_LINEAGES.get(tk) or {}).keys())


def states_for(species: str) -> dict[str, list[str]]:
    fix = SPECIES_FIX.get(species, {})
    return {st: _fix_genes(genes, species, fix) for st, genes in STATES.items()}


def panel_for(tissue: str, species: str = "human",
              lineages: dict[str, list[str]] | None = None
              ) -> dict[str, dict[str, list[str]]]:
    """取某组织的亚型面板。

    传了 ``lineages`` 时，只保留「父谱系在本 panel 上确实可判定」的亚型——
    父谱系都判不出来时细分没有意义，还会在下游制造空列。
    """
    tk = canon_tissue(tissue) or str(tissue or "").strip().lower()
    panel = TISSUE_PANELS.get(tk) or {}
    fix = {**SPECIES_FIX.get(species, {}), **TISSUE_SPECIES_FIX.get(species, {})}
    out: dict[str, dict[str, list[str]]] = {}
    for parent, subs in panel.items():
        if lineages is not None and parent not in lineages:
            continue
        if not subs:
            continue
        out[parent] = {name: _fix_genes(genes, species, fix) for name, genes in subs.items()}
    return out


def coverage(tissue: str, species: str, var_names,
             lineages: dict[str, list[str]] | None = None,
             resolve=None) -> dict[str, Any]:
    """本 panel 对某组织的亚型覆盖度。

    CosMx 1K panel 上肾脏亚型几乎一个 marker 都没有——不先算这个数，
    用户会以为「亚型没判出来是算法不行」，实际是基因没测。报告里要写清。
    """
    panel = panel_for(tissue, species, lineages)
    if not panel:
        return {"tissue": canon_tissue(tissue) or tissue, "parents": {},
                "n_subtypes": 0, "n_measurable": 0, "note": "no panel"}
    uni = [str(g) for g in var_names]
    parents: dict[str, Any] = {}
    n_sub = n_ok = 0
    for parent, subs in panel.items():
        rows = {}
        for name, genes in subs.items():
            present = (list(resolve(genes, uni).values()) if resolve
                       else [g for g in genes if g.upper() in {u.upper() for u in uni}])
            ok = len(present) >= 2   # 少于 2 个 marker 不足以判定
            rows[name] = {"n_markers": len(genes), "present": present,
                          "measurable": ok}
            n_sub += 1
            n_ok += int(ok)
        parents[parent] = rows
    return {"tissue": canon_tissue(tissue) or tissue, "species": species,
            "parents": parents, "n_subtypes": n_sub, "n_measurable": n_ok,
            "note": "" if n_ok else "none of the subtype markers are on this panel"}
