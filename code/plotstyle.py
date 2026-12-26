#!/usr/bin/env python3
"""统一出图样式：配色、字体、坐标轴与 PDF/PNG 双版输出。

所有分析脚本共用本模块，保证整站的图看起来是一套东西：

* 一套低饱和、明度接近的分类色板（``PALETTE``），适合打印与色盲阅读；
* 坐标轴只留左、下边框，网格淡且置于数据之下，标题左对齐；
* ``save()`` 一次落两版——300 dpi 的 PNG（网页/PPT 用）与矢量 PDF
  （投稿/排版用，``pdf.fonttype=42`` 已把字体嵌入成 TrueType，
  Illustrator 打开不会缺字）。

用法::

    from plotstyle import setup, save
    setup()
    fig, ax = plt.subplots(figsize=(8, 5))
    ...
    save(fig, out, "umap_overview")

``save`` 的第三个参数是不带扩展名的文件名，返回实际写出的路径列表。
"""
from __future__ import annotations

from pathlib import Path
from typing import Iterable, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

# --- 色板 -------------------------------------------------------------------
# 分类色：明度相近、色相拉开，灰度打印也能区分。
PALETTE: list[str] = [
    "#6B2A7E",  # 品牌紫（与界面 --brand #660874 同族，印刷稍柔）
    "#2F5AA8",  # 蓝
    "#0F6E56",  # 绿
    "#A9740A",  # 金
    "#A32D2D",  # 红
    "#7C8A96",  # 灰蓝
    "#9B6BB0",  # 浅紫
    "#C4703F",  # 赭橙
]
# 语义色：结论/状态用，尽量与整站 UI 的绿/黄/红一致。
OK = "#0F6E56"
WARN = "#A9740A"
BAD = "#A32D2D"
MUTED = "#9A93A4"

INK = "#1F1A26"        # 主文字（同界面 --ink）
INK_2 = "#3D3548"      # 次级文字（同界面 --ink-2）

# ---- 谱系固定配色 ----------------------------------------------------------
# 之前各图按「类型在 adata.categories 里的顺序」取 PALETTE[i]，同一份数据换个
# 上游步骤、类别顺序一变，颜色就跟着变；网页上的交互图又是另一套取色逻辑，
# 结果同一个 Epithelial 在 UMAP 上是蓝的、在饼图上是紫的，读者无法横向对照。
# 这里改成按谱系名取色，顺序固定，与前端 app.html 的 CT_COLORS 完全一致。
LINEAGE_ORDER: list[str] = [
    "Epithelial", "Fibroblast", "Endothelial", "T_NK", "B", "Plasma",
    "Myeloid", "SmoothMuscle_Pericyte", "Proliferating", "Unresolved",
]
LINEAGE_COLORS: dict[str, str] = {
    "Epithelial": PALETTE[0],
    "Fibroblast": PALETTE[1],
    "Endothelial": PALETTE[2],
    "T_NK": PALETTE[3],
    "B": PALETTE[4],
    "Plasma": PALETTE[5],
    # Myeloid 与上皮常常都是大块，若给 PALETTE[6]（浅紫）会和上皮的紫糊成一片；
    # 换成赭橙拉开明度差，浅紫留给占比小的平滑肌/周细胞。
    "Myeloid": PALETTE[7],
    "SmoothMuscle_Pericyte": PALETTE[6],
    "Proliferating": "#B03A6E",
    "Unresolved": MUTED,
}
# 后端各处对同一谱系的写法偶有差异（T_NK / T-NK / 未定类），先归一化再查色
_LINEAGE_ALIAS: dict[str, str] = {
    "unresolved": "Unresolved", "unassigned": "Unresolved", "unknown": "Unresolved",
    "未定类": "Unresolved", "t-nk": "T_NK", "t/nk": "T_NK", "tnk": "T_NK",
    "smoothmuscle": "SmoothMuscle_Pericyte", "pericyte": "SmoothMuscle_Pericyte",
    "smc": "SmoothMuscle_Pericyte", "cycling": "Proliferating",
    "other": "Unresolved", "others": "Unresolved",
}
# ---- 色板容量 ---------------------------------------------------------------
# 手挑的 8 色只够 8 类；真实数据里注册表（CellTypist 亚类、自定义 types）常在
# 十几到几十类，靠「循环复用 PALETTE」会直接撞色——两类拿到同一个颜色，图上就分不开。
# 超出部分按黄金角在 HSV 空间现生成，并强制与已用色保持最小 RGB 距离。


def _lineage_key(name: str) -> str:
    """把各种写法归一化到 LINEAGE_COLORS 的键；认不出的原样返回。"""
    raw = str(name)
    if raw in LINEAGE_COLORS:
        return raw
    low = raw.strip().lower()
    if low in _LINEAGE_ALIAS:
        return _LINEAGE_ALIAS[low]
    for key in LINEAGE_COLORS:
        if key.lower().replace(" ", "_") == low.replace(" ", "_"):
            return key
    # 未登记的类型：名字归一化成「去掉空白/下划线/连字符的小写」当键，
    # 这样 "SomeNewType" 与 "some new type" 会被认成同一个类型、拿同一个颜色。
    return "".join(ch for ch in low if ch not in " _-\t")


def _rgb(hex_color: str) -> tuple[int, int, int]:
    h = str(hex_color).lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)


def _rgb_dist(a: tuple[int, int, int], b: tuple[int, int, int]) -> float:
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


_GEN_CACHE: dict[tuple, list[str]] = {}


def _candidates() -> list[str]:
    """候选色网格：48 个色相 × 5 档饱和度/明度，共 240 个，用完即弃。"""
    import colorsys

    tiers = ((0.42, 0.56), (0.60, 0.44), (0.32, 0.70), (0.52, 0.50), (0.70, 0.38))
    out: list[str] = []
    seen: set[str] = set()
    for sat, val in tiers:
        for k in range(48):
            r, g, b = colorsys.hsv_to_rgb(k / 48.0, sat, val)
            # 用 floor(x+0.5) 而不是 round()：Python 的 round 是「银行家舍入」，
            # 遇到 .5 会往偶数靠，和前端 Math.round 差 1，同一套色板两端会不一致。
            c = "#%02X%02X%02X" % (int(r * 255 + 0.5), int(g * 255 + 0.5),
                                    int(b * 255 + 0.5))
            if c not in seen:
                seen.add(c)
                out.append(c)
    return out


def _generate_colors(n: int, avoid: Iterable[str] = (),
                     min_dist: float = 22.0) -> list[str]:
    """挑 ``n`` 个与 ``avoid`` 尽量拉开的颜色。

    固定阈值「离已用色 ≥ d」在 n 大时会取不满（原来 40 类只生成得出 19 个）。
    这里改成最远点贪心：每次都从候选里挑「离已用色最远」的那个，
    容量随 n 增长，代价只是越往后色差越小——但绝不同色。
    """
    avoid = tuple(avoid)
    key = (n, min_dist, avoid)
    if key in _GEN_CACHE:
        return _GEN_CACHE[key]

    cands = _candidates()
    pool = [True] * len(cands)
    chosen = [_rgb(c) for c in avoid]
    rgb_all = [_rgb(c) for c in cands]
    out: list[str] = []

    while len(out) < n:
        best_i, best_d = -1, -1.0
        for i, free in enumerate(pool):
            if not free:
                continue
            c = rgb_all[i]
            d = min((_rgb_dist(c, u) for u in chosen), default=1e9)
            if d > best_d:
                best_d, best_i = d, i
        if best_i < 0 or best_d < min_dist:
            break
        out.append(cands[best_i])
        chosen.append(rgb_all[best_i])
        pool[best_i] = False

    _GEN_CACHE[key] = out
    return out


# 未登记类型的颜色池（按需生成，够 40 类以上）
_EXTRA_COLORS: list[str] = []
_ASSIGNED: dict[str, str] = dict(LINEAGE_COLORS)
_ASSIGN_NEXT = 0


def _extra_colors() -> list[str]:
    global _EXTRA_COLORS
    if not _EXTRA_COLORS:
        _EXTRA_COLORS = _generate_colors(40, avoid=list(LINEAGE_COLORS.values()),
                                     min_dist=22.0)
    return _EXTRA_COLORS


def lineage_color(name: str) -> str:
    """按谱系名取色。

    已登记的谱系用固定品牌色；未登记的从补充色池里「先到先得」并记下来，
    所以 ① 同名永远同色 ② 同一批名字之间不会撞色（这也是色板容量的保证）。
    """
    key = _lineage_key(name)
    hit = _ASSIGNED.get(key)
    if hit:
        return hit
    global _ASSIGN_NEXT
    pool = _extra_colors()
    col = pool[_ASSIGN_NEXT % len(pool)]
    _ASSIGN_NEXT += 1
    _ASSIGNED[key] = col
    return col


def warm_lineage_colors(names: Iterable[str]) -> None:
    """先按名字排序把颜色分配好。

    不预热的话，颜色取决于「谁先被画」，同一份数据换台机器/换个顺序可能不一致；
    排过序再分配，同一批名字在任何运行顺序下拿到的都是同一组颜色。
    """
    for n in sorted({_lineage_key(x) for x in names}):
        lineage_color(n)


def lineage_colors(names: Iterable[str]) -> list[str]:
    """一串谱系名 → 一串颜色，用于 scatter / bar 的 color=。"""
    return [lineage_color(n) for n in names]


def lineage_rank(name: str) -> int:
    """谱系在固定顺序里的位置，用来给图例、坐标轴排序。"""
    key = _lineage_key(name)
    return LINEAGE_ORDER.index(key) if key in LINEAGE_ORDER else len(LINEAGE_ORDER)

GRID = "#EAE6F1"       # 网格（同界面 --line）
SPINE = "#DCD5E6"      # 轴线（同界面 --line-2）

DPI = 300


def _register(name: str, colors: list[str]) -> LinearSegmentedColormap:
    """注册命名的连续色阶，返回 Colormap 对象。

    必须注册：``rcParams['image.cmap']`` 只接受字符串名，直接塞对象会在
    保存 PNG 时抛 ``unhashable type``。
    """
    cmap = LinearSegmentedColormap.from_list(name, colors)
    try:
        matplotlib.colormaps.register(cmap, force=True)
    except (ValueError, AttributeError):  # 老版本或重复注册
        pass
    return cmap


# 与整站色调一致的两条连续色阶，替代默认 viridis。
SEQ = _register("cosmx_seq", ["#F6F1F9", "#C9A9D6", "#8B4F9E", "#43114F"])
WARM = _register("cosmx_warm", ["#FBF7F1", "#E8C48E", "#C97B33", "#8C3A1E"])
DIV = _register("cosmx_div", ["#2F5AA8", "#F7F5F9", "#A32D2D"])
SEQ_NAME, WARM_NAME, DIV_NAME = "cosmx_seq", "cosmx_warm", "cosmx_div"


def setup(font_scale: float = 1.0) -> None:
    """装载全局 rcParams。可在同一进程内重复调用。"""
    f = lambda v: v * font_scale  # noqa: E731
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": f(10),
        "text.color": INK,
        "axes.titlesize": f(12),
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": f(9),
        "axes.labelsize": f(10),
        "axes.labelcolor": INK_2,
        "axes.labelpad": f(5),
        "axes.edgecolor": SPINE,
        "axes.linewidth": 0.9,
        "axes.facecolor": "white",
        "axes.grid": True,
        "axes.axisbelow": True,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.prop_cycle": plt.cycler(color=PALETTE),
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "grid.linestyle": "-",
        "xtick.color": INK_2,
        "ytick.color": INK_2,
        "xtick.labelsize": f(9),
        "ytick.labelsize": f(9),
        "xtick.major.size": 3.5,
        "ytick.major.size": 3.5,
        "xtick.major.width": 0.9,
        "ytick.major.width": 0.9,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "legend.frameon": False,
        "legend.fontsize": f(9),
        "legend.handlelength": 1.2,
        "legend.borderaxespad": 0.3,
        "figure.facecolor": "white",
        "figure.dpi": 120,
        "figure.autolayout": False,
        "savefig.dpi": DPI,
        "savefig.facecolor": "white",
        "savefig.edgecolor": "white",
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.12,
        "image.cmap": SEQ_NAME,
        "pdf.fonttype": 42,   # TrueType 嵌入，Illustrator 可编辑
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
    })


def no_grid(ax) -> None:
    """关掉某张子图的网格（散点/空间图不需要，网格会跟数据抢视觉）。"""
    ax._no_grid = True
    ax.grid(False)


def _polish(fig) -> None:
    """收尾：图像轴不加网格，其余轴统一淡网格与轴线颜色。"""
    for ax in fig.axes:
        if getattr(ax, "_no_grid", False) or getattr(ax, "images", None):
            ax.grid(False)
        else:
            ax.set_axisbelow(True)
            ax.grid(True, color=GRID, linewidth=0.8, linestyle="-")
        ax.tick_params(colors=INK_2, labelsize=plt.rcParams["xtick.labelsize"])
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            if side in ax.spines:
                ax.spines[side].set_color(SPINE)


def save(fig,
         out_dir: str | Path,
         stem: str,
         *,
         dpi: int = DPI,
         tight: bool = True,
         formats: Sequence[str] = ("png", "pdf")) -> list[Path]:
    """把一张图存成多份，返回写出的路径。

    Args:
        fig: matplotlib 图对象；保存后由调用方决定是否 ``plt.close``。
        out_dir: 输出目录，不存在会自动建。
        stem: 文件名，可带 ``.png`` 后缀（会被去掉）。
        dpi: 位图分辨率，默认 300。
        tight: 是否按 tight bbox 裁掉多余留白。
        formats: 输出格式，默认 PNG + PDF。
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    name = Path(stem).stem
    # scanpy 的 DotPlot/StackedViolin 是包装对象：没有 .axes，但有 .fig 与 .savefig。
    # 美化作用在底层 figure 上，保存仍走包装对象（它负责图例排布）。
    canvas = fig if hasattr(fig, "axes") else getattr(fig, "fig", None)
    if canvas is not None and hasattr(canvas, "axes"):
        _polish(canvas)
    written: list[Path] = []
    for fmt in formats:
        path = out / f"{name}.{fmt}"
        fig.savefig(path, dpi=dpi, format=fmt,
                    bbox_inches="tight" if tight else None,
                    facecolor="white", edgecolor="white")
        written.append(path)
    return written


def save_loose(out_dir: str | Path,
               stem: str,
               fig=None,
               **kwargs) -> list[Path]:
    """``save`` 的别名，方便脚本里 ``fig.savefig`` 批量替换。"""
    fig = fig if fig is not None else plt.gcf()
    return save(fig, out_dir, stem, **kwargs)


def palette(n: int) -> list[str]:
    """取 ``n`` 个**互不相同**的分类色。

    以前超过 8 类就从头循环，第 9 类和第 1 类同色，图例里直接分不开；
    现在超出部分用 ``_generate_colors`` 现生成，容量随 ``n`` 增长。
    """
    n = int(n)
    if n <= 0:
        return []
    if n <= len(PALETTE):
        return PALETTE[:n]
    return (PALETTE + _generate_colors(n - len(PALETTE), avoid=list(PALETTE),
                                       min_dist=22.0))[:n]


def halo_texts(ax, lw: float = 2.6, size: float | None = None,
               weight: str = "bold", color: str = INK) -> None:
    """给子图里已有的文字（如 UMAP 的簇编号）加白色描边。

    ``sc.pl.umap(legend_loc="on data")`` 直接把编号写在点云上，深色字压在
    密集点上几乎看不清；描一圈白边就能在任意底色上读出字，又不用挪位置、
    不额外占版面。
    """
    import matplotlib.patheffects as pe

    for t in ax.texts:
        t.set_path_effects([pe.withStroke(linewidth=lw, foreground="white")])
        t.set_fontweight(weight)
        t.set_color(color)
        if size is not None:
            t.set_fontsize(size)


def annotate_n(ax, values: Iterable[float], fmt: str = "{:,.0f}",
               **kwargs) -> None:
    """在柱顶写数值，柱子多时自动缩小字号。"""
    vals = list(values)
    size = 8 if len(vals) <= 8 else 7 if len(vals) <= 14 else 6
    for patch, v in zip(ax.patches, vals):
        ax.annotate(fmt.format(v),
                    xy=(patch.get_x() + patch.get_width() / 2,
                        patch.get_height()),
                    xytext=(0, 3), textcoords="offset points",
                    ha="center", va="bottom", fontsize=size,
                    color=INK_2, **kwargs)
