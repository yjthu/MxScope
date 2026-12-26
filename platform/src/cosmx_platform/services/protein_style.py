"""蛋白分析统一的图形风格（深青 + 哑金 + 石墨），离线 PNG/PDF 与网页同源。

为什么要单独一份样式

蛋白在页面上用深青主题（`#v-protein` 的 CSS 变量），如果导出的 PNG/PDF 仍是
matplotlib 默认的蓝橙配色，同一份结果在屏幕上和报告里会是两种气质。这里把
颜色、字体、栅格、边框都收在一处，脚本只调用 ``apply()`` 与取色函数——
以后改配色只改这个文件，图和页面不会各改各的。

取值原则：低饱和、高对比（深青底 + 哑金强调），网格与边框极浅，避免
「默认 matplotlib 味」。
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

# 主色
INK = "#17302C"          # 文字
TEAL = "#0E6E62"         # 主色（有信号 / 正类）
TEAL_DARK = "#0B5A50"
TEAL_LIGHT = "#9CC9C0"
TEAL_PALE = "#E6F3F0"
GOLD = "#B5761B"         # 强调（边缘 / 次要）
GOLD_LIGHT = "#E3C58A"
GRAY = "#B4B2A9"         # 未定类
GRID = "#E6F0ED"
LINE = "#DCE7E4"
MUTED = "#5E7A75"
RED = "#A32D2D"          # 不高于背景

# 谱系配色：与前端 PROT_COLORS **同序同值**，保证网页与离线图一致。
# 取色原则：先保证前 6 个互相分得开（多数切片只有 4–6 类），再补足到 12；
# 不用「低饱和高级灰」那种方案——它会牺牲可辨识度，谱系图读不出来就没有意义。
PALETTE = ["#0E6E62", "#C9761D", "#3F6FB5", "#8A4FA8", "#B44B7C", "#6E8C3A",
           "#2F8F8F", "#9A5A2B", "#5B6B7A", "#7D4E8C", "#2E7D32", "#C2410C"]

# 热图发散色：负=深青，0=白，正=哑金
HEAT = LinearSegmentedColormap.from_list(
    "protein_heat", [(0.0, TEAL_DARK), (0.5, "#FFFFFF"), (1.0, GOLD)])


def lineage_color(name: str, names: list[str]) -> str:
    """按谱系在给定顺序里的位置取色；未定类固定灰。"""
    if name in ("Unresolved", "unresolved", ""):
        return GRAY
    try:
        i = names.index(name)
    except ValueError:
        i = len(names)
    return PALETTE[i % len(PALETTE)]


def apply(font_size: float = 8.0) -> None:
    """统一 rcParams：字体、栅格、边框、图例。"""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Segoe UI", "Helvetica Neue", "Arial", "DejaVu Sans"],
        "font.size": font_size,
        "axes.titlesize": font_size + 1.5,
        "axes.titleweight": "semibold",
        "axes.titlecolor": INK,
        "axes.labelsize": font_size,
        "axes.labelcolor": MUTED,
        "axes.edgecolor": LINE,
        "axes.linewidth": 0.6,
        "axes.facecolor": "#FFFFFF",
        "axes.grid": True,
        "axes.axisbelow": True,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.labelsize": font_size - 0.5,
        "ytick.labelsize": font_size - 0.5,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "legend.frameon": False,
        "legend.fontsize": font_size - 1,
        "legend.labelcolor": INK,
        "figure.facecolor": "#FFFFFF",
        "savefig.facecolor": "#FFFFFF",
        "savefig.dpi": 170,
        "figure.dpi": 100,
        "text.color": INK,
    })
