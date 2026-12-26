# -*- coding: utf-8 -*-
"""细类 → 粗谱系的唯一映射，以及「多方法证据」的合并规则。

为什么单独一层：这份映射原先在 `scripts/ref_check.py`、`scripts/posterior_typing.py`
里各写一份，改了一处漏另一处——`Plasmacytoid dendritic cell` 名字里含 "plasma"
被归成浆细胞，就是这么来的。映射一旦分散，一致率就不可比。

合并规则（报告里的「谱系可信度」）：

    supported    marker 有明确结论，且所有可用的参考方法粗谱系都与它一致
    conflict     marker 有明确结论，但参考方法都指向另一个谱系
    mixed        marker 有结论，参考方法之间不一致（一对一错）
    unassigned   marker 未定类（Unresolved），无从核对
    unverified   marker 有结论，但没有任何参考方法可用（没装模型/profile）

没有「多数投票」这一档：三种方法的证据强度不同，票数相等不代表可信。
"""
from __future__ import annotations

# 顺序即优先级：先判特例，再按关键词。plasmacytoid 必须在 plasma 之前。
COARSE: list[tuple[str, tuple[str, ...]]] = [
    ("Plasma", ("plasma cell", "iga plasma", "igg plasma", "plasma")),
    ("B", ("b cell", "cd19", "cd20")),
    ("Myeloid", ("dendritic", "macrophage", "monocyte", "mast", "neutrophil",
                 "myeloid", "mnp", "spp1", "cd68")),
    ("Endothelial", ("endotheli", "vasa recta", "vascular", "capillary")),
    ("T_NK", ("t cell", "nk cell", "lymphoid", "ilc", "nkt")),
    ("Fibroblast", ("fibroblast", "pericyte", "mesangial", "smooth muscle",
                    "stromal", "myofib", "vsmc")),
    ("Epithelial", ("proximal tubule", "tubule", "podocyte", "parietal",
                    "loop of henle", "connecting tubule", "collecting duct",
                    "epithelial", "distal", "principal cell", "intercalated",
                    "urothelium", "hepatocyte", "enterocyte", "keratinocyte")),
]

UNDECIDED = ("", "unresolved", "unassigned", "none", "nan", "unknown")


def is_undecided(label: str) -> bool:
    return str(label or "").strip().lower() in UNDECIDED


def coarse(label: str) -> str:
    """细类名 → 粗谱系；认不出返回 "Other"。"""
    s = str(label or "").strip().lower()
    if not s:
        return "Other"
    # plasmacytoid DC 的名字里含 "plasma"，按顺序匹配会被归成浆细胞——先拦掉
    if "plasmacytoid" in s:
        return "Myeloid"
    for name, keys in COARSE:
        if any(k in s for k in keys):
            return name
    if "plasma" in s:
        return "Plasma"
    return "Other"


def combine(marker: str, references: list[str]) -> str:
    """合并 marker 结论与若干参考粗谱系，返回 supported/conflict/mixed/... 之一。

    Args:
        marker: 裁决后的最终标签（细类）。
        references: 各参考方法给出的**粗谱系**（已 coarse 过的字符串）。
    """
    if is_undecided(marker):
        return "unassigned"
    refs = [r for r in references if r and r != "Other"]
    if not refs:
        return "unverified"
    want = coarse(marker)
    same = sum(1 for r in refs if r == want)
    if same == len(refs):
        return "supported"
    if same == 0:
        return "conflict"
    return "mixed"
