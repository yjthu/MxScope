"""参考图谱（CellTypist）目录，以及「按样本情况匹配参考图谱」的解析器。

为什么要单独一层：CellTypist 有 60+ 个模型，但只有极少数与某个具体组织
匹配。原先平台用两张手写小表兜底（组织→模型、物种→模型），未知组织一律
落到 ``Human_Colorectal_Cancer``——肾、胃、肺的样本都会拿到结直肠癌图谱，
产出中位置信度 0.08、跨簇一致率 12% 的结果，却仍在页面上标成「参考转移」。

这里把「匹配」显式化，输出三件事：
  * 匹配等级（同组织 / 同器官系统 / 仅免疫区室 / 无匹配）
  * 判断理由（人话，能直接贴进报告）
  * 候选清单（同等级与降级候选，带是否已下载）

没有匹配图谱时如实返回 ``level=0``，由调用方决定跳过还是降级到免疫区室
图谱——绝不静默挑一个不相关的组织。
"""
from __future__ import annotations

import os
from functools import lru_cache
from pathlib import Path
from typing import Any

# 匹配等级：数字越小越可信。0 = 没有可用图谱。
LEVELS = {1: "tissue_matched", 2: "organ_system", 3: "immune_compartment", 0: "none"}
LEVEL_ZH = {1: "同组织匹配", 2: "同器官系统", 3: "仅免疫区室", 0: "无匹配"}
LEVEL_EN = {1: "Tissue-matched", 2: "Same organ system", 3: "Immune compartment only", 0: "No match"}
# 低于这个等级的结果只能当交叉核对，不能作为裁决证据
EVIDENCE_MIN_LEVEL = 2

# 组织同义词 → 规范键。样本注册表里 tissue 是自由文本（"kidney"、"Kidney Tumor"、
# "胃"…），不归一化就没法匹配。
TISSUE_ALIASES: dict[str, set[str]] = {
    "colon": {"colon", "colorectal", "crc", "large intestine", "large_intestine",
              "结肠", "结直肠", "大肠"},
    "intestine": {"intestine", "intestinal", "ileum", "jejunum", "duodenum", "gut",
                  "small intestine", "小肠", "肠"},
    "stomach": {"stomach", "gastric", "胃", "胃部"},
    "esophagus": {"esophagus", "oesophagus", "食管"},
    "lung": {"lung", "pulmonary", "nsclc", "luad", "lusc", "airway", "肺"},
    "liver": {"liver", "hepatic", "hcc", "肝", "肝脏"},
    "kidney": {"kidney", "renal", "nephro", "kirc", "kirp", "kich", "肾", "肾脏"},
    "bladder": {"bladder", "urothelial", "膀胱"},
    "prostate": {"prostate", "前列腺"},
    "breast": {"breast", "mammary", "brca", "乳腺"},
    "skin": {"skin", "cutaneous", "melanoma", "皮肤"},
    "pancreas": {"pancreas", "pancreatic", "islet", "pdac", "胰", "胰腺"},
    "brain": {"brain", "cortex", "cerebr", "glioblastoma", "gbm", "hippocampus",
              "脑", "脑组织"},
    "heart": {"heart", "cardiac", "myocard", "心", "心脏"},
    "muscle": {"muscle", "skeletal muscle", "smooth muscle", "肌肉"},
    "vessel": {"vessel", "vascular", "artery", "vein", "血管"},
    "blood": {"blood", "pbmc", "pbl", "peripheral blood", "血", "外周血"},
    "marrow": {"bone marrow", "marrow", "bm", "骨髓"},
    "tonsil": {"tonsil", "扁桃体"},
    "lymph_node": {"lymph node", "lymphnode", "ln", "淋巴结"},
    "thymus": {"thymus", "胸腺"},
    "endometrium": {"endometrium", "uterine", "uterus", "endometrial", "子宫内膜", "子宫"},
    "placenta": {"placenta", "decidua", "胎盘"},
    "ovary": {"ovary", "ovarian", "卵巢"},
    "retina": {"retina", "retinal", "视网膜"},
    "adrenal": {"adrenal", "肾上腺"},
    "pituitary": {"pituitary", "垂体"},
    "ear": {"inner ear", "cochlea", "耳"},
    "thyroid": {"thyroid", "甲状腺"},
    "gonad": {"gonad", "testis", "testicular", "性腺", "睾丸"},
    "fetus": {"fetal", "foetal", "embryo", "embryonic", "胎儿"},
    "tumor": {"tumor", "tumour", "cancer", "carcinoma", "肿瘤"},
}

# 相近器官系统：本组织没有专属图谱时，这些组织的图谱可作「同系统」候选。
# 只登记生物学上说得通的近邻（胃→肠、肌肉→血管），不为了凑数把不相干
# 的组织连起来。
SYSTEM: dict[str, set[str]] = {
    "stomach": {"intestine", "colon"},
    "colon": {"intestine", "stomach"},
    "intestine": {"colon", "stomach"},
    "esophagus": {"stomach", "intestine"},
    "bladder": {"kidney"},
    "kidney": {"bladder"},
    "lung": {"airway"},
    "airway": {"lung"},
    "muscle": {"vessel", "heart"},
    "heart": {"vessel", "muscle"},
    "vessel": {"heart", "muscle"},
    "blood": {"marrow", "lymph_node"},
    "marrow": {"blood"},
    "tonsil": {"lymph_node"},
    "lymph_node": {"tonsil"},
    "thymus": {"lymph_node"},
}

# (模型, 覆盖组织, 区室, 同等级内的优先序, 备注)
# 区室 all = 含上皮/间质/免疫全谱系；immune = 只有免疫细胞
# 备注会直接出现在报告的「图谱选择」一行里，写具体一点。
_RAW: list[tuple[str, tuple[str, ...], str, int, str]] = [
    # ---- 人：消化道
    ("Human_Colorectal_Cancer.pkl", ("colon", "intestine"), "all", 0,
     "结直肠癌，含肿瘤上皮状态（CMS1-4）"),
    ("Cells_Intestinal_Tract.pkl", ("intestine", "colon"), "all", 1,
     "胎儿/儿童/成人肠道，上皮亚型较全"),
    # ---- 人：肺与气道
    ("Human_Lung_Atlas.pkl", ("lung",), "all", 0, "HLCA 健康呼吸道整合图谱"),
    ("Cells_Lung_Airway.pkl", ("lung", "airway"), "all", 1, "肺与气道五个部位 scRNA-seq"),
    ("Nuclei_Lung_Airway.pkl", ("lung", "airway"), "all", 2, "同上的 snRNA-seq 版本"),
    ("Human_IPF_Lung.pkl", ("lung",), "all", 3, "IPF/COPD 肺"),
    ("Human_PF_Lung.pkl", ("lung",), "all", 4, "肺纤维化"),
    ("Autopsy_COVID19_Lung.pkl", ("lung",), "all", 5, "COVID-19 尸检肺"),
    ("Lethal_COVID19_Lung.pkl", ("lung",), "all", 6, "COVID-19 死亡病例肺"),
    ("Cells_Fetal_Lung.pkl", ("lung",), "all", 7, "胚胎/胎儿肺（发育期）"),
    ("PaediatricAdult_COVID19_Airway.pkl", ("lung", "airway"), "all", 8,
     "儿童与成人 COVID-19 气道"),
    # ---- 人：实质器官
    ("Healthy_Human_Liver.pkl", ("liver",), "all", 0, "健康成人肝 sc/snRNA-seq"),
    ("Adult_Human_PancreaticIslet.pkl", ("pancreas",), "all", 0, "健康成人胰岛"),
    ("Fetal_Human_Pancreas.pkl", ("pancreas",), "all", 1, "9-19 周胎儿胰腺"),
    ("Healthy_Adult_Heart.pkl", ("heart", "muscle"), "all", 0, "成人心脏八个解剖区域"),
    ("Adult_Human_Vascular.pkl", ("vessel", "muscle"), "all", 0,
     "多器官血管（内皮/周细胞/平滑肌）"),
    ("Adult_Human_Skin.pkl", ("skin",), "all", 0, "健康成人皮肤"),
    ("Fetal_Human_Skin.pkl", ("skin",), "all", 1, "胎儿期皮肤（发育期）"),
    ("Cells_Adult_Breast.pkl", ("breast",), "all", 0, "成人乳腺"),
    ("Human_Endometrium_Atlas.pkl", ("endometrium",), "all", 0, "月经周期多数据集整合"),
    ("Human_Placenta_Decidua.pkl", ("placenta",), "all", 0, "早孕期胎盘与蜕膜"),
    ("Fetal_Human_AdrenalGlands.pkl", ("adrenal",), "all", 0, "8-14 周胎儿肾上腺"),
    ("Fetal_Human_Pituitary.pkl", ("pituitary",), "all", 0, "7-25 周胎儿垂体"),
    ("Nuclei_Human_InnerEar.pkl", ("ear",), "all", 0, "人内耳 snRNA-seq"),
    # ---- 人：神经
    ("Adult_Human_MTG.pkl", ("brain",), "all", 0, "成人颞中回，含细胞亚型"),
    ("Adult_Human_PrefrontalCortex.pkl", ("brain",), "all", 1, "成人前额叶皮层"),
    ("Human_AdultAged_Hippocampus.pkl", ("brain",), "all", 2, "成人/老年海马"),
    ("Human_Longitudinal_Hippocampus.pkl", ("brain",), "all", 3, "海马前后轴"),
    ("Developing_Human_Brain.pkl", ("brain",), "all", 4, "孕早期发育脑"),
    ("Developing_Human_Hippocampus.pkl", ("brain",), "all", 5, "发育期海马"),
    # ---- 人：免疫与血液
    ("Healthy_COVID19_PBMC.pkl", ("blood",), "all", 0, "健康与 COVID-19 外周血单个核细胞"),
    ("Adult_COVID19_PBMC.pkl", ("blood",), "all", 1, "成人 COVID-19 与健康 PBMC"),
    ("PaediatricAdult_COVID19_PBMC.pkl", ("blood",), "all", 2, "儿童与成人 PBMC"),
    ("COVID19_HumanChallenge_Blood.pkl", ("blood",), "all", 3, "COVID 攻毒试验血细胞状态"),
    ("Adult_cHSPCs_Illumina.pkl", ("blood", "marrow"), "all", 4, "循环造血干/祖细胞"),
    ("Adult_cHSPCs_Ultima.pkl", ("blood", "marrow"), "all", 5, "同上的 Ultima 平台版本"),
    ("Cells_Human_Tonsil.pkl", ("tonsil", "lymph_node"), "all", 0, "人扁桃体（3-65 岁）"),
    ("Thymus_Allograft_PBMC.pkl", ("thymus",), "all", 0, "胸腺移植与 PBMC"),
    ("Developing_Human_Thymus.pkl", ("thymus",), "all", 1, "胚胎至成人胸腺"),
    ("COVID19_Immune_Landscape.pkl", ("lung", "blood"), "immune", 2,
     "COVID-19 肺与血免疫亚型"),
    # ---- 人：泛组织免疫（只能覆盖免疫区室）
    ("Immune_All_High.pkl", (), "immune", 0, "20 组织免疫大类（粗）"),
    ("Immune_All_Low.pkl", (), "immune", 1, "20 组织免疫亚群（细）"),
    # ---- 人：生殖与发育
    ("Human_Developmental_Retina.pkl", ("retina",), "all", 0, "胎儿视网膜"),
    ("Fetal_Human_Retina.pkl", ("retina",), "all", 1, "胎儿神经视网膜与 RPE"),
    ("Developing_Human_Gonads.pkl", ("gonad",), "all", 0, "孕早中期性腺及性腺外组织"),
    ("Human_Embryonic_YolkSac.pkl", ("fetus",), "all", 0, "4-8 周卵黄囊"),
    ("Pan_Fetal_Human.pkl", ("fetus",), "all", 1, "人胎儿间质与免疫"),
    ("Developing_Human_Organs.pkl", ("fetus",), "all", 2, "五个内胚层来源器官"),
    # ---- 小鼠
    ("Adult_Mouse_Gut.pkl", ("colon", "intestine"), "all", 0, "八个数据集的小鼠肠道"),
    ("Healthy_Mouse_Liver.pkl", ("liver",), "all", 0, "健康小鼠肝 sc/snRNA-seq"),
    ("Mouse_Whole_Brain.pkl", ("brain",), "all", 0, "全脑"),
    ("Mouse_Isocortex_Hippocampus.pkl", ("brain",), "all", 1, "新皮层与海马"),
    ("Mouse_Dentate_Gyrus.pkl", ("brain",), "all", 2, "齿状回（围产期至成年）"),
    ("Mouse_Postnatal_DentateGyrus.pkl", ("brain",), "all", 3, "出生后 12-35 天齿状回"),
    ("Developing_Mouse_Brain.pkl", ("brain",), "all", 4, "胚胎期脑"),
    ("Developing_Mouse_Hippocampus.pkl", ("brain",), "all", 5, "出生后 7 天海马"),
    ("Adult_Mouse_OlfactoryBulb.pkl", ("brain",), "all", 6, "嗅球"),
    ("Mouse_Dendritic_Subtypes.pkl", (), "immune", 0, "九个数据集的树突状细胞亚型"),
    # ---- 其他物种（只为目录完整；人/鼠样本不会选中）
    ("Adult_CynomolgusMacaque_Hippocampus.pkl", ("brain",), "all", 0, "食蟹猕猴海马"),
    ("Adult_RhesusMacaque_Hippocampus.pkl", ("brain",), "all", 0, "恒河猴海马"),
    ("Adult_Pig_Hippocampus.pkl", ("brain",), "all", 0, "猪海马"),
]


def _species_of(model: str) -> str:
    low = model.lower()
    if "mouse" in low:
        return "mouse"
    if any(k in low for k in ("macaque", "cynomolgus", "rhesus", "pig", "rat")):
        return "other"
    return "human"


ATLASES: dict[str, dict[str, Any]] = {}
for _m, _t, _c, _r, _n in _RAW:
    ATLASES[_m] = {"model": _m, "tissues": set(_t), "compartment": _c,
                   "rank": _r, "note": _n, "species": _species_of(_m)}


def canon_tissue(raw: str) -> str:
    """把自由文本的 tissue 归一化成规范键；认不出返回空串。"""
    s = str(raw or "").strip().lower().replace("_", " ").replace("-", " ")
    if not s:
        return ""
    for key, names in TISSUE_ALIASES.items():
        if s == key or s in names:
            return key
    # 复合词（"kidney tumour 6"、"human gastric")：按词命中，取最长匹配
    best, best_len = "", 0
    for key, names in TISSUE_ALIASES.items():
        for n in names | {key}:
            if len(n) > best_len and n and n in s:
                best, best_len = key, len(n)
    return best


def models_dir() -> Path:
    return Path.home() / ".celltypist" / "data" / "models"


def downloaded() -> set[str] | None:
    """本机已缓存的模型名。目录不存在时返回 None（表示「不知道」，
    远程计算主机上的缓存平台看不到，不能据此判定不可用）。"""
    d = models_dir()
    if not d.is_dir():
        return None
    return {p.name for p in d.glob("*.pkl")}


def _level_of(atlas: dict[str, Any], tk: str) -> int:
    """单个图谱对某个规范组织的匹配等级；0 表示不适用。"""
    if not tk:
        return 0
    if tk in atlas["tissues"]:
        return 1
    if atlas["tissues"] & SYSTEM.get(tk, set()):
        return 2
    if atlas["compartment"] == "immune":
        return 3
    return 0


def lookup(model: str) -> dict[str, Any] | None:
    reg = ATLASES.get(model)
    if reg:
        return reg
    return next((a for a in local_models() if a["model"] == model), None)


@lru_cache(maxsize=8)
def local_models() -> tuple[dict[str, Any], ...]:
    """本机已安装、但不在本平台目录里的模型（官方清单之外的名字也算）。

    为什么需要：``published()`` 只认 CellTypist 官方清单，而官方清单并不覆盖
    所有组织（例如 kidney 就没有条目），用户从别处装的 ``Adult_Human_Kidney.pkl``
    明明在盘上、跑起来也有结果，却会被判成「库里没有该组织的图谱」而整章为空。
    这里对这类**未登记但已下载**的模型做保守解析：组织与物种只按文件名认，
    认不出就留空——宁可让它只作粗核对，也不要猜成别的组织。
    """
    d = models_dir()
    if not d.is_dir():
        return ()
    out: list[dict[str, Any]] = []
    for p in sorted(d.glob("*.pkl")):
        name = p.name
        if name in ATLASES:
            continue
        low = name.lower()
        species = ("mouse" if "mouse" in low
                   else "human" if "human" in low or "kidney" in low or "colon" in low
                   else "")
        tissue = canon_tissue(low.replace("adult_", "").replace(".pkl", ""))
        out.append({"model": name,
                    "tissues": {tissue} if tissue else set(),
                    "compartment": "immune" if "immune" in low else "all",
                    "rank": 90, "species": species,
                    "note": "本机安装，未在 CellTypist 官方清单中；组织与物种按文件名解析",
                    "local": True})
    return tuple(out)


@lru_cache(maxsize=1)
def published() -> set[str] | None:
    """CellTypist **实际发布**的模型名；拿不到（未装/离线）返回 None。

    为什么要这道校验：平台目录里登记的图谱来自多个版本的 CellTypist，
    其中 ``Adult_Human_Kidney.pkl`` 这类名字从未发布过。配置里一旦写死它，
    转移阶段会抛 ``No models match the celltypist model repertoire``，
    整章变成一张 0.0% 的空表——看起来像「跑完了但没结果」，实际是模型名
    根本不存在。这里先把不存在的名字拦下来，再按组织重新匹配。
    """
    try:
        from celltypist import models as _models
        return set(_models.models_description()["model"].astype(str))
    except Exception:  # noqa: BLE001 - 未装 celltypist / 离线
        return None


def confident_species(model: str) -> str:
    """这张图谱的物种，只在「确定」时返回；判断不了返回空串。

    不能默认成 human：未登记的模型名（用户自己下的 pkl）里既没有 Human
    也没有 Mouse，默认成 human 会把小鼠图谱当人类图谱放行。也正因如此，
    不能仅凭「模型名里没有 Human」就判定它不兼容人类数据——``Cells_Intestinal_Tract``
    是货真价实的人类图谱，按名字否掉会白白丢掉一张好图谱。
    """
    a = ATLASES.get(model)
    if a:
        return a["species"]
    low = str(model or "").lower()
    if "mouse" in low:
        return "mouse"
    if "human" in low:
        return "human"
    return ""


def filter_compatible(models: list[str], organism: str) -> list[str]:
    """剔除与本份数据物种不符的图谱；判断不出物种的一律保留。"""
    org = str(organism or "").lower()
    if org not in ("human", "mouse"):
        return list(models or [])
    return [m for m in (models or []) if confident_species(m) in ("", org)]


def rank_candidates(tissue: str, organism: str) -> list[dict[str, Any]]:
    """按样本组织+物种排出候选图谱（等级优先，其次同等级内的粗排）。

    只返回 level>0 的条目：完全不相关的组织不进候选，免得 UI 上看起来
    「还有很多可选」其实全是错的。
    """
    tk = canon_tissue(tissue)
    species = (organism or "").lower()
    if species not in ("human", "mouse"):
        species = "human"
    cos = downloaded()
    out: list[dict[str, Any]] = []
    for m, a in ATLASES.items():
        if a["species"] != species:
            continue
        lv = _level_of(a, tk)
        if lv == 0:
            continue
        out.append({"model": m, "level": lv, "level_label": LEVEL_ZH[lv],
                    "rank": a["rank"], "compartment": a["compartment"],
                    "note": a["note"],
                    "downloaded": (None if cos is None else m in cos)})
    # 本机安装、官方清单里没有的模型也进候选（组织/物种来自文件名）。
    # 它们的 rank=90，同等级里排在官方目录之后；外推到别的组织不做。
    for a in local_models():
        if a["species"] and a["species"] != species:
            continue
        lv = _level_of(a, tk)
        if lv == 0:
            continue
        out.append({"model": a["model"], "level": lv, "level_label": LEVEL_ZH[lv],
                    "rank": a["rank"], "compartment": a["compartment"],
                    "note": a["note"], "downloaded": True, "local": True})
    out.sort(key=lambda c: (c["level"], c["rank"], c["model"]))
    return out


def model_ref(model: str) -> str:
    """给脚本用的模型引用：官方清单内的用名字，清单外但本机已装的用绝对路径。

    CellTypist ``annotate`` 按名字解析时只认自己的清册；把本机 pkl 的名字传进去
    会直接抛 "No models match the celltypist model repertoire"。脚本对
    「是文件就按文件加载」，所以这类模型换绝对路径。
    """
    s = str(model or "").strip()
    if not s or os.path.isfile(s):
        return s
    f = models_dir() / s
    if not f.is_file():
        return s
    pub = published()
    return str(f) if (pub is None or s not in pub) else s


def _split_models(raw: str) -> list[str]:
    """把配置里的模型字段拆成列表；"auto"/空 返回空列表（= 走自动匹配）。"""
    out = []
    for x in str(raw or "").split(","):
        x = x.strip()
        if x and x.lower() != "auto":
            out.append(x)
    return out


def resolve(
    tissue: str = "",
    organism: str = "",
    *,
    explicit: str = "",
    by_tissue: dict[str, str] | None = None,
    by_organism: dict[str, str] | None = None,
    panel_species: str = "",
    on_no_match: str = "skip",
    multi: str = "auto",
    max_models: int = 2,
) -> dict[str, Any]:
    """决定这次样本该用哪个（或哪几个）参考图谱。

    Args:
        tissue: 样本注册表里的组织（自由文本）。
        organism: 注册表里的物种。
        explicit: 用户在配置里显式指定的模型；"auto"/空 表示走自动匹配。
            支持逗号分隔的多个模型。
        by_tissue / by_organism: 用户自定义的组织/物种映射，优先于内置目录。
        panel_species: 注释阶段从基因符号判出的物种——数据本身比注册表可信。
        on_no_match: 没有同组织/同系统图谱时怎么办。
            ``skip``（默认）= 不做参考转移，裁决只用 marker 证据；
            ``compartment`` = 降级用泛组织免疫图谱（只对免疫谱系有意义）。
        multi: 多模型共识开关。``auto``（默认）= 首选图谱之外，再补同组织
            同等级的次选图谱做交叉核对；``off`` = 只用首选。显式指定多个
            模型时按指定执行，不受此开关影响。
        max_models: 自动模式下最多用几张图谱。

    Returns:
        决策字典，含 model（首选）/ models（本次实际使用的全部）/
        compartment_only（其中只覆盖免疫区室、需限定投票范围的）/ level /
        reason / candidates / evidence_ok。
    """
    species = (panel_species or organism or "").lower()
    if species not in ("human", "mouse"):
        species = (organism or "").lower()
    if species not in ("human", "mouse"):
        species = "human"
    tk = canon_tissue(tissue)
    cands = rank_candidates(tissue, species)
    multi_mode = str(multi or "auto").strip().lower()
    try:
        cap = max(1, int(max_models or 1))
    except (TypeError, ValueError):
        cap = 1

    def _with_multi(primary: str, level: int) -> list[str]:
        """同级候选补齐到 cap 张。

        只补「同一匹配等级」的图谱：同组织有两张时多一张做交叉核对是加分，
        而把同器官系统、甚至泛组织图谱混进来投票，等于让一张不匹配的图谱
        参与决定结论——正是先前肾样本被结直肠癌图谱带偏的原因。
        """
        if not primary:
            return []
        if multi_mode == "off":
            return [primary]
        out = [primary]
        for c in cands:
            if len(out) >= cap:
                break
            if c["model"] != primary and c["level"] == level:
                out.append(c["model"])
        return out

    def _pack(model: str, level: int, source: str, reason: str,
              note: str = "", models: list[str] | None = None,
              reason_en: str = "") -> dict[str, Any]:
        cos = downloaded()
        ms = [m for m in (models if models is not None
                          else _with_multi(model, level)) if m]
        comp = [m for m in ms
                if (lookup(m) or {}).get("compartment") == "immune"]
        return {
            "model": model,
            "models": ms,
            "compartment_only": comp,
            # 哪些是「本机安装、官方清单外」的模型：报告与界面要能一句话说明，
            # 否则读者不知道这张图谱的来源与可信度。
            "local_models": [m for m in ms if (lookup(m) or {}).get("local")],
            "level": level,
            "level_label": LEVEL_ZH.get(level, "无匹配"),
            "level_label_en": LEVEL_EN.get(level, "No match"),
            "level_key": LEVELS.get(level, "none"),
            "source": source,
            "reason": reason,
            "reason_en": reason_en or reason,
            "note": note or ((lookup(model) or {}).get("note", "") if model else ""),
            "tissue": str(tissue or ""),
            "tissue_key": tk,
            "species": species,
            # 配置里写了但 CellTypist 根本没发布的名字：要暴露出去，
            # 否则读者只看到「没有结果」，不知道是名字写错了。
            "unavailable": list(unavail),
            "downloaded": (None if cos is None or not model else model in cos),
            "models_downloaded": (None if cos is None
                                  else {m: m in cos for m in ms}),
            "evidence_ok": level in (1, 2),
            "candidates": cands[:8],
        }

    # 1) 显式指定（含用户自定义映射）优先：用户说用哪个就用哪个，
    #    但等级仍按目录如实计算，别把不匹配的说成匹配。
    chosen = ""
    source = ""
    unavail: list[str] = []
    expl = _split_models(explicit)
    if expl:
        chosen, source = expl[0], "explicit"
    else:
        mt = ((by_tissue or {}).get(tissue)
              or (by_tissue or {}).get(tk or "") or "")
        # 物种级映射只在「样本没登记组织」时才用。它是历史遗留的兜底配置，
        # 一旦对有组织的样本生效，就会把「human → 结直肠癌」套到肾/肺/胃上，
        # 正是之前 0.08 置信度结果的来源。
        mo = "" if tk else ((by_organism or {}).get(organism)
                            or (by_organism or {}).get(species) or "")
        if mt:
            chosen, source = str(mt), "config_tissue"
        elif mo:
            chosen, source = str(mo), "config_organism"

    if chosen:
        pub = published()
        if pub is not None and chosen not in pub:
            # 官方清单之外但本机确实装着（用户自装/别处下载）：按文件名解析后
            # 继续，来源标 local。以前一律当成「名字不存在」丢掉，结果是肾这类
            # 官方没有条目的组织永远跑不了参考转移。
            if (models_dir() / chosen).is_file():
                print(f"[info] {chosen} 不在 CellTypist 官方清单中，"
                      f"但本机已安装，按文件名解析组织/物种")
                source = "local"
            else:
                # 名字不在发布库、盘上也没有：直接跑只会拿回 "No models match"，
                # 白跑一趟还留下一张空表。
                unavail.append(chosen)
                print(f"[warn] 配置指定的 {chosen} 不在 CellTypist 已发布的图谱里"
                      f"（共 {len(pub)} 张），改按组织重新匹配")
                chosen, source = "", ""
    if chosen:
        a = lookup(chosen)
        lv = _level_of(a, tk) if a else 0
        # 显式写了多个就按显式列表执行；只写一个时仍可按 multi 补同级候选
        explicit_models = expl or None
        if a and lv:
            return _pack(chosen, lv, source,
                         f"按配置指定 {chosen}（{LEVEL_ZH[lv]}）",
                         models=explicit_models,
                         reason_en=f"Specified in config: {chosen} ({LEVEL_EN[lv]})")
        if a:
            return _pack(chosen, 0, source,
                         f"按配置指定 {chosen}，但该图谱不覆盖 {tissue or '未知组织'}"
                         "——结果只能当粗核对，不能作注释证据",
                         models=explicit_models,
                         reason_en=(f"Specified in config: {chosen}, but this atlas does not cover "
                                    f"{tissue or 'unknown tissue'} — usable only as a coarse "
                                    "cross-check, not as annotation evidence"))
        return _pack(chosen, 0, source,
                     f"按配置指定 {chosen}，该模型未登记在本平台图谱目录内，"
                     "无法判断组织匹配度", models=explicit_models,
                     reason_en=(f"Specified in config: {chosen}, but this model is not "
                                "registered in the platform atlas catalog, so tissue "
                                "compatibility cannot be assessed"))

    # 2) 自动匹配
    top = cands[0] if cands else None
    if top and top["level"] in (1, 2):
        rel = "该组织的参考图谱" if top["level"] == 1 else "同器官系统的接近图谱"
        rel_en = ("the reference atlas for this tissue" if top["level"] == 1
                  else "a close atlas from the same organ system")
        return _pack(top["model"], top["level"], "auto",
                     f"按样本组织 {tissue or '未填写'} + {species} 匹配到{rel}",
                     reason_en=(f"Matched tissue {tissue or 'not provided'} + {species} to "
                                f"{rel_en}"))

    # 3) 没有同组织/同系统图谱
    comp = next((c for c in cands if c["level"] == 3
                 and c["compartment"] == "immune"), None)
    if on_no_match == "compartment" and comp:
        return _pack(comp["model"], 3, "auto_fallback_compartment",
                     f"没有 {tissue or '该组织'} 的参考图谱，降级使用泛组织免疫图谱；"
                     "只对免疫谱系有解释力，非免疫细胞会被硬塞进免疫标签",
                     reason_en=(f"No reference atlas for {tissue or 'this tissue'}; falling back "
                                "to a pan-tissue immune atlas — informative only for immune "
                                "lineages, non-immune cells would be forced into immune labels"))
    miss = (f"CellTypist 参考库中没有 {tissue or '该组织'}（{species}）的图谱"
            if tk else "样本未登记组织，无法匹配参考图谱")
    miss_en = (f"CellTypist's reference library has no atlas for {tissue or 'this tissue'} "
               f"({species})" if tk else
               "No tissue was registered for the sample, so no reference atlas could be matched")
    # 「为什么没有」要能指导下一步：官方没有 ≠ 本机没有 ≠ 装了但组织不匹配。
    # 原本文案只有一句「库里没有」，读者分不清是该下模型、该改配置，还是数据本身
    # 就不适合参考注释。
    _local = local_models()
    if tk:
        if _local:
            miss += (f"；本机另有 {len(_local)} 个未在官方清单中的模型，"
                     "按文件名解析后仍与本组织不匹配")
            miss_en += (f"; {len(_local)} local model(s) are not in the official catalog and "
                        "still do not match this tissue by filename parsing")
        else:
            miss += ("；本机也未安装该组织的模型（可从 CellTypist 模型库下载，"
                     "或自备 .pkl 放入 ~/.celltypist/data/models/ 后重跑）")
            miss_en += ("; no atlas for this tissue is installed locally either (download one "
                        "from the CellTypist model library, or place your own .pkl under "
                        "~/.celltypist/data/models/ and rerun)")
    pub = published()
    if pub is not None:
        miss += f"（该库当前共发布 {len(pub)} 张图谱）"
        miss_en += f" ({len(pub)} atlases are currently published in the library)"
    if unavail:
        miss = (f"配置里指定的 {unavail[0]} 不在 CellTypist 已发布的图谱中，"
                f"已忽略；" + miss)
        miss_en = (f"The configured {unavail[0]} is not a published CellTypist atlas and was "
                   "ignored; " + miss_en)
    return _pack("", 0, "auto", miss + "；参考转移不参与裁决，注释以 marker 证据为准",
                 reason_en=miss_en + "; reference transfer does not enter adjudication and "
                                     "annotation rests on marker evidence only")


def resolve_for_config(cfg_transfer: dict[str, Any] | None,
                       tissue: str, organism: str, *,
                       panel_species: str = "") -> dict[str, Any]:
    """从分析配置的 transfer 段解析图谱。worker 与 stage 参数构造都用它，
    避免两处各写一套映射——历史上正是两处不一致导致选了错图谱。"""
    t = dict(cfg_transfer or {})
    on_no = str(t.get("on_no_match") or "").strip().lower()
    if on_no not in ("skip", "compartment"):
        on_no = "compartment" if t.get("allow_compartment_atlas") else "skip"
    return resolve(
        tissue=tissue, organism=organism,
        explicit=str(t.get("model") or ""),
        by_tissue=t.get("model_by_tissue") or {},
        by_organism=t.get("model_by_organism") or {},
        panel_species=panel_species,
        on_no_match=on_no,
        multi=str(t.get("multi_model") or "auto"),
        max_models=t.get("max_models") or 2,
    )


def catalog(species: str = "") -> list[dict[str, Any]]:
    """给前端/文档用的图谱目录（不含候选排序，原样列出）。"""
    cos = downloaded()
    out = []
    for m, a in ATLASES.items():
        if species and a["species"] != species:
            continue
        out.append({"model": m, "species": a["species"],
                    "tissues": sorted(a["tissues"]),
                    "compartment": a["compartment"], "note": a["note"],
                    "downloaded": (None if cos is None else m in cos)})
    out.sort(key=lambda d: (d["species"] != "human", d["tissues"], d["model"]))
    return out
