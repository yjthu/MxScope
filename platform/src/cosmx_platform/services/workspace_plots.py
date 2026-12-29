"""工作区出图：把任意一张表按给定参数画成图（PNG + 矢量 PDF）。

为什么放在工作区而不是给每个模块加参数：模块图是各自脚本画的，样式藏在脚本里；
用户「对这张图的细节不满意」时，真正想要的是**用同一份数据换一套画法**——
换排序、换取前几条、换配色、换字号、换成横向条形。这些都不需要重算分析，
只需要重画，所以统一由这里承担。

样式复用 ``remote_scripts/plotstyle``，保证与报告和模块图是同一套视觉
（同一色板、同一轴线、同样 300 dpi + 嵌入字体的 PDF）。
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

import pandas as pd

KINDS = {
    "bar": "竖向条形：x 分类、y 数值",
    "barh": "横向条形：x 分类、y 数值（条目名长时更好读，默认按 y 降序取前 N）",
    "scatter": "散点：x、y 均为数值，可选 color_by 分色",
    "line": "折线：x、y",
    "box": "箱线：x 分类、y 数值",
    "heatmap": "热图：x 作列、y 作行、value 作色值（缺的格子留白）",
}

MAX_POINTS = 2000


def _plotstyle():
    """把 remote_scripts 加进 sys.path 后导入共享样式。

    平台进程与脚本目录是两个位置，但配色必须来自同一份定义——否则同一份数据
    在报告里和工作区里画出来是两个色调。
    """
    root = Path(__file__).resolve().parents[3] / "remote_scripts"
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    import plotstyle  # noqa: PLC0415

    return plotstyle


def _num(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s, errors="coerce")


def plot(run_id: str, req: dict[str, Any]) -> dict[str, Any]:
    """按参数重画一张图，返回落盘文件名与所用行数。

    参数（``req``）：
      ``table`` 表格相对路径；``kind`` 图型；``x``/``y`` 列名；
      ``value`` 热图色值列；``color_by`` 散点分色列；
      ``top`` 取前 N 行（按 y 或 ``sort_by`` 排序）；``sort`` "y"/"x"/""；
      ``ascending`` 升/降序；``width``/``height`` 英寸；``font_scale`` 字号倍数；
      ``title``/``xlabel``/``ylabel`` 文本；``stem`` 输出文件名。
    """
    from cosmx_platform.services import workspace

    kind = str(req.get("kind") or "bar").strip()
    if kind not in KINDS:
        raise ValueError(f"不支持的图型：{kind}（可用：{', '.join(KINDS)}）")
    p = workspace._safe(run_id, str(req.get("table") or ""))  # noqa: SLF001
    df = workspace._read(p)  # noqa: SLF001
    if df.empty:
        raise ValueError("这张表是空的，画不出图")

    def col(name: str) -> str:
        return workspace._pick_column(df, name)  # noqa: SLF001

    x = col(str(req.get("x") or "")) if req.get("x") else ""
    y = col(str(req.get("y") or "")) if req.get("y") else ""
    if kind != "heatmap" and not (x and y):
        raise ValueError(f"{kind} 需要同时给 x 与 y（分类列 + 数值列）")
    if kind == "heatmap":
        if not (x and y and req.get("value")):
            raise ValueError("heatmap 需要 x（列）、y（行）、value（色值列）三个参数")

    d = df.copy()
    notes: list[str] = []
    if y and y != x:
        d[y] = _num(d[y])
        d = d[d[y].notna()]
    if req.get("value") and kind == "heatmap":
        d[str(req["value"])] = _num(d[col(str(req["value"]))])

    # 排序与截断：条形图最常被要求的就是「只画前 N 条、按大小排」
    sort_key = str(req.get("sort") or ("y" if kind in ("bar", "barh") else "")).strip()
    ascending = bool(req.get("ascending", False))
    if sort_key in ("x", "y"):
        key = x if sort_key == "x" else y
        if key:
            d = d.sort_values(key, ascending=ascending, kind="mergesort")
    top = int(req.get("top") or 0)
    if top > 0:
        d = d.head(top)
    if len(d) > MAX_POINTS:
        raise ValueError(f"选中的行太多（{len(d)}）。先用 top 截断，或换一张更小的表。")

    style = _plotstyle()
    style.setup(float(req.get("font_scale") or 1.0))
    import matplotlib.pyplot as plt  # noqa: PLC0415

    w = float(req.get("width") or (7.4 if kind == "barh" else 6.6))
    h = float(req.get("height") or max(2.6, min(9.0, 0.34 * len(d) + 1.4)
                                       if kind in ("bar", "barh") else 4.2))
    fig, ax = plt.subplots(figsize=(w, h))
    palette = style.PALETTE
    color = str(req.get("color") or "").strip()

    def pick_default_color() -> str:
        return palette[0]

    if kind in ("bar", "barh"):
        # 同一个分类出现多行时（如 lineage_a 相同、lineage_b 不同），
        # 直接画会出现「Epithelial 三根柱」这种没有意义的图，
        # 因此按分类取均值并说明——想保留每一行就该用散点或热图。
        if d[x].duplicated().any():
            before = len(d)
            d = (d.groupby(x, dropna=False, as_index=False)[y].mean()
                 .sort_values(y, ascending=ascending, kind="mergesort"))
            notes.append(f"x 列有重复分类（{before} 行 → {len(d)} 类），已按 {y} 取均值合并；"
                         "要保留每一行请改用散点或热图。")
        labels = d[x].astype(str).tolist()
        vals = d[y].tolist()
        colors = [color or pick_default_color()] * len(vals)
        # 条件着色：按另一列的正负/阈值分色，比单色更容易读出结论
        hl = req.get("color_by")
        if hl:
            hcol = col(str(hl))
            hv = d[hcol]
            num = _num(hv) if not pd.api.types.is_numeric_dtype(hv) else hv
            if num.notna().any():
                colors = [(style.BAD if (v is not None and v > 0) else style.OK)
                          if v is not None and not (isinstance(v, float) and math.isnan(v))
                          else style.MUTED for v in num]
            else:
                uniq = {k: palette[i % len(palette)] for i, k in enumerate(hv.astype(str).unique())}
                colors = [uniq[v] for v in hv.astype(str)]
        if kind == "bar":
            ax.bar(range(len(vals)), vals, color=colors, width=.68)
            ax.set_xticks(range(len(vals)))
            # 旋转按标签长度定：FOV 号「14」竖排很难读，长通路名才需要竖排
            longest = max((len(s) for s in labels), default=0)
            rot = 0 if (longest <= 6 and len(labels) <= 16) else (45 if longest <= 12 else 90)
            ax.set_xticklabels(labels, rotation=rot,
                               ha="right" if rot else "center",
                               fontsize=8.5 if len(labels) > 8 else 9)
        else:
            ax.barh(range(len(vals)), vals, color=colors, height=.68)
            ax.set_yticks(range(len(vals)))
            ax.set_yticklabels(labels, fontsize=8.5)
            if len(labels) > 12:
                ax.tick_params(axis="y", labelsize=7)
    elif kind in ("scatter", "line"):
        cb = str(req.get("color_by") or "").strip()
        if cb:
            ccol = col(cb)
            uniq = list(pd.unique(d[ccol].astype(str)))
            for i, u in enumerate(uniq):
                sub = d[d[ccol].astype(str) == u]
                ax.scatter(sub[x], sub[y], s=22, alpha=.85,
                           color=palette[i % len(palette)], label=u,
                           edgecolors="none")
            ax.legend(frameon=False, fontsize=8, loc="best")
            style.no_grid(ax)
        elif kind == "scatter":
            ax.scatter(d[x], d[y], s=22, alpha=.85, color=color or pick_default_color(),
                       edgecolors="none")
            style.no_grid(ax)
        else:
            ax.plot(d[x], d[y], color=color or pick_default_color(), lw=1.6,
                    marker="o", ms=3.2)
    elif kind == "box":
        groups = [str(g) for g in pd.unique(d[x].astype(str))]
        data = [d[d[x].astype(str) == g][y].tolist() for g in groups]
        bp = ax.boxplot(data, patch_artist=True, widths=.6,
                        medianprops={"color": style.INK, "lw": 1.2},
                        flierprops={"marker": "o", "ms": 2.6, "alpha": .5,
                                    "markerfacecolor": style.MUTED,
                                    "markeredgecolor": "none"})
        for i, patch in enumerate(bp["boxes"]):
            patch.set_facecolor(palette[i % len(palette)] + "55")
            patch.set_edgecolor(palette[i % len(palette)])
        ax.set_xticks(range(1, len(groups) + 1))
        longest = max((len(s) for s in groups), default=0)
        ax.set_xticklabels(groups, rotation=0 if (longest <= 6 and len(groups) <= 16)
                           else 90, fontsize=8.5)
    else:  # heatmap
        vcol = col(str(req["value"]))
        mat = d.pivot_table(index=y, columns=x, values=vcol, aggfunc="mean")
        im = ax.imshow(mat.to_numpy(), aspect="auto", cmap=style.SEQ)
        ax.set_xticks(range(mat.shape[1]))
        ax.set_xticklabels([str(c) for c in mat.columns], rotation=90, fontsize=8)
        ax.set_yticks(range(mat.shape[0]))
        ax.set_yticklabels([str(i) for i in mat.index], fontsize=8.5)
        cb = fig.colorbar(im, ax=ax, shrink=.85, pad=.02)
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=7.5)
        style.no_grid(ax)

    # 默认标题给「谁随谁变」，比「列名 · bar」更像图题
    default_title = (f"{y or req.get('value') or ''} by {x}".strip()
                     if x else str(y or req.get("value") or kind))
    ax.set_title(str(req.get("title") or default_title))
    # 横向条形里数值在 x 轴上，轴名要对调，否则会出现「x 轴写着分类列名」这种图
    ax_x, ax_y = (y, x) if kind == "barh" else (x, y)
    if ax_x:
        ax.set_xlabel(str(req.get("xlabel") or ax_x))
    if ax_y:
        ax.set_ylabel(str(req.get("ylabel") or ax_y))
    # 计数/命中数这类列全是整数：0.0/0.5/1.0 的刻度读起来很别扭
    num_col = y if kind in ("bar", "barh") else ""
    if num_col and len(d) and (d[num_col].dropna() % 1 == 0).all():
        from matplotlib.ticker import MaxNLocator  # noqa: PLC0415

        (ax.yaxis if kind == "bar" else ax.xaxis).set_major_locator(
            MaxNLocator(integer=True))
    if kind in ("scatter", "heatmap"):
        style.no_grid(ax)

    stem = str(req.get("stem") or f"plot_{kind}").strip() or f"plot_{kind}"
    out_dir = workspace.run_root(run_id) / "workspace"
    files = style.save(fig, out_dir, stem)
    plt.close(fig)

    return {
        "kind": kind, "table": str(req.get("table")), "n_rows": int(len(d)),
        "files": [{"name": Path(f).name, "rel": f"workspace/{Path(f).name}",
                   "kind": Path(f).suffix.lstrip('.').lower()} for f in files],
        "note": " ".join(notes + [
            ("图已写到 workspace/ 下；不满意就改 width/height/font_scale/"
             "color/top/sort 再画一次，原表不会被改动。" if files else "没有产出文件")]),
    }
