"""Panel 档位与质控阈值是否匹配：只看比值，不给「推荐阈值」。

为什么不能给固定推荐值：同一档位的两个样本，单细胞 counts 中位可以差几倍
（我们自己的 1K 数据中位从 40 到 60，WTx 文献报道从 965 到 2,249）。把某个
样本标定出来的数写成「推荐」，换个样本就是错的。

所以这里做三件事：
  1. 按 panel 基因数分档，给出**公开参照区间**（并写明出处，没出处就说没有）；
  2. 用**本任务自己的分布**算比值：阈值 ÷ 本任务中位 counts；
  3. 用比值判「偏松 / 相当 / 偏严」——1K 面板的通行做法是阈值≈中位的 2 倍，
     这个比值跨样本稳定，绝对数值不稳定。

判定结论一律附带「按本任务分布算的」，读者换样本时知道自己要重算。
"""
from __future__ import annotations

from typing import Any

# 参照区间都带出处：没有出处的档位宁可留空，也不拿一个数糊上去。
PANEL_CLASSES: list[dict[str, Any]] = [
    {
        "key": "1k", "label": "1000-plex", "lo": 500, "hi": 3000,
        # 本平台 5 份真实 1K 数据（kidney_tumor6/14、mouse_colon、gastric、audit_rna）
        "median_counts": (40, 60), "median_genes": (30, 50),
        "floor_counts": None,
        "source": "本平台 5 份 1K 真实数据的实测分布",
    },
    {
        "key": "mid", "label": "中 panel（数千基因，如 6K）", "lo": 3000, "hi": 10000,
        "median_counts": None, "median_genes": None, "floor_counts": None,
        "source": "该档位没有可引用的公开基准",
    },
    {
        "key": "wtx", "label": "全转录组 WTx（约 19k 基因）", "lo": 10000, "hi": 25000,
        # 皮肤 SCC：中位 2,249 / 25% 分位 1,041；六组织：中位 1,556（965–2,248）
        "median_counts": (965, 2249), "median_genes": (627, 1441),
        "floor_counts": 256,
        "source": "Bruker 公开材料（AACR 2025 海报、bioRxiv 预印本），含 25% 分位 1,041 "
                  "与官方「counts 大于 256 时通过率 96%」的口径",
    },
]

# 1K 面板的通行做法：阈值 ≈ 本样本质控前 counts 中位的 2 倍。
# 这是平台经验参照，不是官方标准，也不构成任何“最优阈值”的证明。
HABIT_RATIO = 2.0
LOOSE_BELOW = 0.5      # 低于中位的一半 → 一定放进大量低质量细胞
TIGHT_ABOVE = 6.0      # 高于中位的 6 倍 → 大概率丢掉真实浅测细胞


def classify(n_genes: Any) -> dict[str, Any] | None:
    try:
        n = int(n_genes)
    except (TypeError, ValueError):
        return None
    for c in PANEL_CLASSES:
        if c["lo"] <= n <= c["hi"]:
            return c
    return None


def _fmt(v: Any) -> Any:
    """整数就按整数显示：报告里出现 min_counts = 50.0 会显得像另一套参数。"""
    if v is None:
        return None
    f = float(v)
    return int(f) if float(f).is_integer() else round(f, 1)


def _num(v: Any) -> float | None:
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if f > 0 else None


def assess(n_genes: Any, median_counts: Any, median_genes: Any,
           min_counts: Any, min_genes: Any) -> dict[str, Any]:
    """返回给报告直接用的字段；数据不足时返回空字典（报告就不写这段）。"""
    cls = classify(n_genes)
    mc = _num(min_counts)
    if not cls or mc is None:
        return {}
    med = _num(median_counts)
    ratio = (mc / med) if med else None

    notes: list[str] = []
    floor = cls["floor_counts"]
    if floor:
        # 有厂商官方口径时**以官方为准**：WTx 的 2^8=256 是通过率 96% 实测来的，
        # 比「中位 2 倍」这种从 1K 推来的习惯更可信（2 倍中位在 WTx 上会把
        # 25% 分位以下的真实细胞也砍掉）。
        if mc < floor:
            verdict, tone = "below_official", "warn"
            notes.append(f"Bruker 对 WTx 的官方口径是 counts 大于 {floor}"
                         f"（通过率 96%），本次阈值低于该口径")
        else:
            verdict, tone = "official", "ok"
    elif ratio is None:
        verdict, tone = "unknown", "muted"
    elif ratio < LOOSE_BELOW:
        verdict, tone = "loose", "warn"
    elif ratio > TIGHT_ABOVE:
        verdict, tone = "tight", "warn"
    else:
        verdict, tone = "habit", "ok"

    # 官方口径之外，比值仍可作为「过严」的旁证（过松已由官方口径覆盖）
    if floor and verdict == "official" and ratio and ratio > TIGHT_ABOVE:
        verdict, tone = "tight", "warn"

    if verdict == "loose" and med:
        notes.append(f"阈值只到中位的 {ratio:.1f} 倍，低于 1K 面板常见的约 "
                     f"{HABIT_RATIO:g} 倍——会保留较多低质量细胞；按本任务的分布，"
                     f"中位 2 倍约 {med * HABIT_RATIO:,.0f} counts")
    if verdict == "tight" and ratio:
        notes.append(f"阈值是中位的 {ratio:.1f} 倍，高于常见的约 {HABIT_RATIO:g} 倍"
                     f"——会丢掉真实但偏浅的细胞，先确认它们只是深度低而非质量差")

    return {
        "panel_key": cls["key"],
        "panel_label": cls["label"],
        "n_genes": int(float(n_genes)),
        "ref_median_counts": cls["median_counts"],
        "ref_median_genes": cls["median_genes"],
        "ref_floor_counts": cls["floor_counts"],
        "source": cls["source"],
        "median_counts": _fmt(med),
        "median_genes": _fmt(_num(median_genes)),
        "min_counts": _fmt(mc),
        "min_genes": _fmt(_num(min_genes)),
        "ratio": round(ratio, 2) if ratio else None,
        "habit_ratio": HABIT_RATIO,
        # 只有「没有厂商官方口径」的档位才给 2 倍中位的参照：WTx 上把它当
        # 参照会误导（会把 25% 分位以下的真实细胞砍掉）
        "habit_counts": (round(med * HABIT_RATIO) if (med and not floor) else None),
        "verdict": verdict,
        "tone": tone,
        "notes": notes,
        # 仅当判定异常时给一句短提示，供第 7 章「评估口径」段引用；
        # 正常时留空，避免两章重复讲同一件事。
        "warn": ("；".join(notes) if tone == "warn" else ""),
    }
