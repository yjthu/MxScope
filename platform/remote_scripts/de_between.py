#!/usr/bin/env python3
"""样本间差异表达（pseudobulk）——跨样本比较，不是跨细胞。

为什么必须换一种算法

* 「群 vs 其余」和「界面 vs 内部」都是在**一个样本内部**比细胞。这类比较里同一批
  细胞既出现在组内、又出现在对照组里，细胞数再多也只等于一个样本的重复，
  p 值不能当推断结论用（Squair 2021；Murphy &amp; Skene 2022）。
* 要做有推断意义的组间比较，统计单位必须是**样本/供体**：先把每个样本里
  同一细胞类型的原始 counts 求和（pseudobulk），得到一个「样本 × 类型」的表达
  谱，再在样本层面比。这样 n 就是样本数，而不是细胞数。

口径

* pseudobulk：对每个 (样本, 细胞类型) 把该类型所有细胞的 counts 按基因相加，
  再 CPM 归一化 + log1p（`log1p(1e6 * count / total)`）。
* 检验：两个条件之间逐基因做双侧 Wilcoxon 秩和检验。
  **每组样本数 < 3 时不报 p 值**，只报 logFC——3 vs 3 是能给出 p 值的最低配置，
  低于此的 p 值完全是噪声。样本数 ≥3 时做 BH 校正。
* 检出率闸门：某基因在任一侧的平均检出率（该类型中表达该基因的细胞占比）
  低于 `--min-pct` 就不参与检验，避免「只有一个细胞测到」的基因撑起一个大 logFC。
* logFC = 条件内均值 − 其余样本均值（log CPM 尺度）。多于两个条件时按
  「每个条件 vs 其余」逐个比，与报告里 marker 证据的口径一致。

⚠️ 前提：各样本的细胞类型标签必须已经统一（同一套注释体系）。没做过整合/统一
注释就跨样本比类型，比的是标签差异而不是生物学差异。

输出（前端与报告都按文件名取）

    de_between.csv          逐基因结果（每行一个 基因 × 类型 × 条件）
    de_between_samples.csv  参与统计的样本清单（样本 × 类型 的细胞数与条件）
    de_between_heatmap.png/pdf  top 基因 × 样本 的表达热图（行内 z-score）
    de_between_dots.png/pdf     每个比较的最强基因：一个点一个样本
    de_between_volcano.png/pdf  火山图（只在能算 p 值时出）
    de_summary.json         汇总（前端 KPI 与报告用）
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_SYS = sys
_SYS.path.insert(0, str(Path(__file__).resolve().parent))
from plotstyle import (BAD, GRID, INK_2, MUTED, OK, PALETTE, SEQ,  # noqa: E402
                       no_grid, palette, save as _save, setup as _setup)

_setup()

UP_COLOR = BAD
DOWN_COLOR = "#2F5AA8"
SKIP_LABELS = {"", "Unassigned", "Unresolved", "Unknown", "nan", "None"}
# 发散色阶：蓝（低）— 近白（中）— 红（高），与全站「涨=红」一致
DIV = matplotlib.colors.LinearSegmentedColormap.from_list(
    "cosmx_div2", ["#2F5AA8", "#F6F1F9", "#A32D2D"])


def _bh(p: np.ndarray) -> np.ndarray:
    """Benjamini–Hochberg 校正（与 diff_expr / spatial_genes 同一套实现）。"""
    n = p.size
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.clip(q, 0, 1)
    return out


def _wilcox(x: np.ndarray, y: np.ndarray) -> float:
    """双侧 Wilcoxon 秩和 p 值；样本不足或全同值时返回 1。"""
    from scipy.stats import mannwhitneyu
    if x.size < 3 or y.size < 3:
        return float("nan")
    if np.allclose(x, x[0]) and np.allclose(y, y[0]) and np.isclose(x[0], y[0]):
        return 1.0
    try:
        return float(mannwhitneyu(x, y, alternative="two-sided",
                                  method="asymptotic").pvalue)
    except ValueError:
        return 1.0


def min_attainable_p(n1: int, n2: int) -> float:
    """两组完全分开时秩和检验能达到的最小双侧 p。

    只有一种排列能做到「一组的每个值都比另一组大」，所以单侧最小 p 是
    1 / C(n1+n2, n1)，双侧翻倍。这个数决定了**在当前样本量下这件事有没可能显著**：
    3 vs 3 时最小 p = 0.10，再多基因也不可能 q < 0.05；配合 BH 还要再除以基因数，
    真正能过线的样本量比直觉大得多。提前算出来告诉读者，比事后报一个「0 个显著」
    诚实——那个 0 是样本量的产物，不是「没有差异」的证据。
    """
    if n1 < 3 or n2 < 3:
        return float("nan")
    return float(min(1.0, 2.0 / math.comb(n1 + n2, n1)))


def suggested_n(n_tests: int, alpha: float = 0.05) -> int | None:
    """让「最小可能 q」刚好过线的每组样本数（平衡设计）。

    秩和检验的 p 下限随样本数急降，而 BH 又把它乘以检验个数：1000-plex panel
    动辄一百多个基因参与检验，每组 3–4 个样本根本不可能出显著结果。与其让读者
    去猜，不如直接算出「每组至少几个样本」。
    """
    for n in range(3, 200):
        if 2.0 / math.comb(2 * n, n) * max(n_tests, 1) < alpha:
            return n
    return None


def _sample_name(path: str) -> str:
    """样本显示名：跳过 annot / p1 这类流水线中间目录，取真正的一层。"""
    p = Path(path)
    for parent in p.parents:
        if parent.name.lower() not in ("annot", "p1", "p2", "q1", "runs", ""):
            return parent.name or p.stem
    return p.stem


def _clip(g: str, n: int = 22) -> str:
    return g if len(g) <= n else g[: n - 1] + "…"


def parse_samples(specs: list[str]) -> list[tuple[str, str]]:
    """``--sample path::condition`` → [(path, condition), …]。

    用 ``::`` 而不是 ``:``：Windows 盘符和路径里都会出现单个冒号。
    """
    out: list[tuple[str, str]] = []
    for raw in specs:
        s = str(raw or "").strip()
        if not s:
            continue
        if "::" not in s:
            raise SystemExit(f"--sample 需要写成 '路径::条件'，收到：{s}")
        path, cond = s.rsplit("::", 1)
        path, cond = path.strip(), cond.strip()
        if not path or not cond:
            raise SystemExit(f"--sample 的条件不能为空：{s}")
        out.append((path, cond))
    return out


def pseudobulk(path: str, key: str, min_cells: int,
               block: int = 20000) -> tuple[dict[str, np.ndarray],
                                             dict[str, np.ndarray],
                                             dict[str, int], list[str]]:
    """把一个样本按细胞类型聚合成 pseudobulk。

    Returns:
        (sums, det, counts, genes)：每个类型一个「逐基因 counts 总和」向量、
        一个「表达该基因的细胞数」向量、该类型的细胞数，以及基因名。
    """
    import anndata as ad

    a = ad.read_h5ad(path, backed="r")
    genes = [str(g) for g in np.asarray(a.var_names)]
    labels = np.asarray(a.obs[key].astype(str), dtype=object)
    types = [t for t in sorted(set(labels.tolist()))
             if t not in SKIP_LABELS and int((labels == t).sum()) >= min_cells]
    if not types:
        return {}, {}, {}, genes

    sums = {t: np.zeros(len(genes), dtype=np.float64) for t in types}
    det = {t: np.zeros(len(genes), dtype=np.float64) for t in types}
    counts = {t: int((labels == t).sum()) for t in types}
    n = a.n_obs
    # pseudobulk 的口径是「把每个样本里某类型的原始 counts 按基因相加」。
    # p1 主对象的 X 是 log1p(CP10K)，直接求和得到的是对数平均值而非计数：
    # 优先用 counts 层；老产物没有该层时退回 X，并在 stderr 明确警告口径。
    use_counts = "counts" in a.layers
    mat = a.layers["counts"] if use_counts else a.X
    if not use_counts:
        print(f"[warn] {Path(path).name} 没有 counts 层，pseudobulk 退回用 X 求和"
              f"（若 X 为 log 归一化表达，结果不是严格意义上的 logCPM）", file=sys.stderr)
    for s in range(0, n, block):
        e = min(n, s + block)
        blk = mat[s:e]
        arr = np.asarray(blk.todense(), dtype=np.float32) \
            if not isinstance(blk, np.ndarray) else np.asarray(blk, dtype=np.float32)
        sub = labels[s:e]
        for t in types:
            m = sub == t
            if not m.any():
                continue
            part = arr[m]
            sums[t] += part.sum(axis=0, dtype=np.float64)
            det[t] += (part > 0).sum(axis=0).astype(np.float64)
    return sums, det, counts, genes


def main() -> int:  # noqa: C901 - 分析主线，按步骤读下来比拆碎好
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", action="append", default=[],
                    help="一个样本：'h5ad路径::条件'，可重复")
    ap.add_argument("--out", default="runs/de_between")
    ap.add_argument("--key", default="",
                    help="分组列；留空依次找 celltype / celltype_smoothed / leiden")
    ap.add_argument("--min-cells", type=int, default=20,
                    help="某个样本里该类型少于这个细胞数就不参与")
    ap.add_argument("--min-pct", type=float, default=10.0,
                    help="任一侧平均检出率低于该值(%%)的基因不参与检验")
    ap.add_argument("--lfc", type=float, default=1.0,
                    help="|logFC| 阈值（log CPM 尺度）")
    ap.add_argument("--top", type=int, default=10, help="表与图每侧列出前多少基因")
    args = ap.parse_args()

    samples = parse_samples(args.sample)
    if len(samples) < 2:
        print("[error] 样本间差异至少需要 2 个样本（--sample path::cond）",
              file=sys.stderr)
        return 3
    conds: dict[str, list[int]] = {}
    for i, (_p, c) in enumerate(samples):
        conds.setdefault(c, []).append(i)
    names = [_sample_name(p) for p, _ in samples]
    # 同目录下的多个样本（如 ctrl_1/ctrl_2 放在一起）会得到同一个名字，
    # 热图和散点图上就分不清是哪一份——重名时退回文件名。
    if len(set(names)) < len(names):
        names = [Path(p).stem if names.count(_sample_name(p)) > 1 else _sample_name(p)
                 for p, _ in samples]
    print(f"[info] {len(samples)} 个样本 → {len(conds)} 个条件："
          + "、".join(f"{c}={len(v)}" for c, v in conds.items()))

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    # ---- 1. 逐样本 pseudobulk ------------------------------------------------
    bulk: dict[tuple[int, str], np.ndarray] = {}   # log CPM
    rate: dict[tuple[int, str], np.ndarray] = {}   # 检出率
    ncells: dict[tuple[int, str], int] = {}
    genes: list[str] = []
    key_used = ""
    for i, (path, _c) in enumerate(samples):
        if not key_used:
            import anndata as ad
            a = ad.read_h5ad(path, backed="r")
            key_used = args.key or next(
                (c for c in ("celltype", "celltype_smoothed", "leiden")
                 if c in a.obs), "")
            del a
            if not key_used:
                print(f"[error] {path} 里没有 celltype/celltype_smoothed/leiden",
                      file=sys.stderr)
                return 3
        sums, det, counts, g = pseudobulk(path, key_used, args.min_cells)
        if not genes:
            genes = g
        for t, v in sums.items():
            tot = float(v.sum()) or 1.0
            bulk[(i, t)] = np.log1p(1e6 * v / tot).astype(np.float32)
            rate[(i, t)] = det[t] / max(counts[t], 1)
            ncells[(i, t)] = counts[t]
        print(f"[info] {names[i]:<28} 条件={samples[i][1]:<10} "
              f"{len(sums)} 个类型通过 min_cells={args.min_cells}")

    if len(conds) < 2:
        print("[error] 至少要有两个不同的条件才能做样本间比较", file=sys.stderr)
        return 3
    types = sorted({t for (_i, t) in bulk})
    print(f"[info] 分组字段 {key_used}；参与比较的类型 {len(types)} 个："
          + "、".join(types))

    gidx = {g: k for k, g in enumerate(genes)}
    rows: list[dict] = []
    group_rows: list[dict] = []
    warnings: list[str] = []
    fig_rows: list[dict] = []

    for cond, members in conds.items():
        others = [i for i in range(len(samples)) if i not in set(members)]
        for t in types:
            has = [i for i in members if (i, t) in bulk]
            ctl = [i for i in others if (i, t) in bulk]
            if not has or not ctl:
                continue
            # 矩阵：样本 × 基因
            A = np.vstack([bulk[(i, t)] for i in has])
            B = np.vstack([bulk[(i, t)] for i in ctl])
            Ra = np.vstack([rate[(i, t)] for i in has])
            Rb = np.vstack([rate[(i, t)] for i in ctl])
            det_ok = np.maximum(Ra.mean(0), Rb.mean(0)) * 100 >= args.min_pct
            keep = np.where(det_ok)[0]
            if keep.size == 0:
                continue
            ma, mb = A.mean(0), B.mean(0)
            lfc = ma - mb
            p = np.ones(keep.size, dtype=float)
            can_test = A.shape[0] >= 3 and B.shape[0] >= 3
            pmin = min_attainable_p(int(A.shape[0]), int(B.shape[0]))
            # BH 后最小可能 q：最小 p 除以 1（最有利的位次），再乘检验个数
            q_floor = min(1.0, pmin * keep.size) if np.isfinite(pmin) else float("nan")
            attainable = bool(np.isfinite(q_floor) and q_floor < 0.05)
            if can_test:
                for j, gi in enumerate(keep):
                    p[j] = _wilcox(A[:, gi], B[:, gi])
                q = _bh(np.nan_to_num(p, nan=1.0))
            else:
                q = np.full(keep.size, np.nan)
            sub = pd.DataFrame({
                "gene": [genes[gi] for gi in keep],
                "group": t, "condition": cond,
                "logFC": lfc[keep],
                "mean_cond": ma[keep], "mean_rest": mb[keep],
                "detect_cond": (Ra.mean(0) * 100)[keep],
                "detect_rest": (Rb.mean(0) * 100)[keep],
                "n_samples_cond": A.shape[0], "n_samples_rest": B.shape[0],
                "pval": np.where(can_test, p, np.nan),
                "qval": q,
            })
            rows.append(sub)
            # 没做检验时不能把「|logFC| 大」叫成显著——那是效应量，不是统计结论
            eff_up = sub[sub["logFC"] >= args.lfc].sort_values("logFC", ascending=False)
            eff_dn = sub[sub["logFC"] <= -args.lfc].sort_values("logFC")
            if can_test:
                sig = (sub["qval"].fillna(1) < 0.05) & (sub["logFC"].abs() >= args.lfc)
                up = sub[sig & (sub["logFC"] > 0)].sort_values("logFC", ascending=False)
                dn = sub[sig & (sub["logFC"] < 0)].sort_values("logFC")
            else:
                up, dn = eff_up, eff_dn
            best = sub.reindex(sub["logFC"].abs().sort_values(ascending=False).index)
            group_rows.append({
                "group": t, "condition": cond,
                "n_samples_cond": int(A.shape[0]), "n_samples_rest": int(B.shape[0]),
                "n_tested": int(keep.size),
                # n_sig_* 只在做过检验时有意义；没检验时给 0，另有 n_effect_* 描述效应量
                "n_sig_up": int(len(up)) if can_test else 0,
                "n_sig_down": int(len(dn)) if can_test else 0,
                "n_effect_up": int(len(eff_up)), "n_effect_down": int(len(eff_dn)),
                "tested": bool(can_test),
                "p_min": None if not np.isfinite(pmin) else round(pmin, 6),
                "q_floor": None if not np.isfinite(q_floor) else round(q_floor, 4),
                "attainable": attainable,
                # 显著基因一个都没有时退回效应量 top：报告里那两列的标题是
                # 「代表上调/下调基因」，读者需要看到具体名字，而不是一排「—」
                "top_up": (", ".join(up["gene"].head(4))
                           or ", ".join(eff_up["gene"].head(4)) or "—"),
                "top_down": (", ".join(dn["gene"].head(4))
                             or ", ".join(eff_dn["gene"].head(4)) or "—"),
                "top_gene": str(best["gene"].iloc[0]) if len(best) else "",
                "top_logfc": float(best["logFC"].iloc[0]) if len(best) else 0.0,
            })
            if not can_test:
                warnings.append(
                    f"{t} / {cond}：仅 {A.shape[0]} vs {B.shape[0]} 个样本，未做检验")
            elif not attainable:
                need = suggested_n(int(keep.size))
                warnings.append(
                    f"{t} / {cond}：{A.shape[0]} vs {B.shape[0]} 个样本、检验 "
                    f"{keep.size} 个基因，BH 后最小可能 q ≈ {q_floor:.2f}，"
                    f"该样本量下基本不可能出现 q < 0.05"
                    + (f"（理论下限每组 {need} 个样本；实际有噪声，需要更多）"
                       if need else ""))
                group_rows[-1]["suggested_n"] = need
            # 显著基因一个都没有时（样本量不够，见 power），退化成按效应量取 top：
            # 热图看的是「样本间有没有分开」，这件事不依赖 p 值，不该因为
            # 「没有一个过线」就整张图消失。
            up_list = up["gene"].tolist() or sub.sort_values(
                "logFC", ascending=False)["gene"].head(max(1, args.top // 2)).tolist()
            dn_list = dn["gene"].tolist() or sub.sort_values(
                "logFC")["gene"].head(max(1, args.top // 2)).tolist()
            fig_rows.append({"group": t, "condition": cond,
                             "genes": up_list[: args.top] + dn_list[: args.top],
                             "top_gene": str(best["gene"].iloc[0]) if len(best) else ""})

    if not rows:
        print("[error] 没有任何类型在两个条件下都有足够的样本", file=sys.stderr)
        return 3
    de = pd.concat(rows, ignore_index=True)
    de = de.sort_values(["group", "condition", "qval", "logFC"],
                        ascending=[True, True, True, False])
    de.to_csv(out / "de_between.csv", index=False)

    smp = []
    for i, (path, c) in enumerate(samples):
        for t in types:
            if (i, t) in ncells:
                smp.append({"sample": names[i], "path": path, "condition": c,
                            "group": t, "n_cells": ncells[(i, t)]})
    pd.DataFrame(smp).to_csv(out / "de_between_samples.csv", index=False)

    # 有「本来就不可能有显著结果」的比较时，不要把 0 当成「没有差异」报出去：
    # any_att 决定火山图画不画、n_sig 报不报数。
    attainable = [bool(r["attainable"]) for r in group_rows]
    any_att = any(attainable)

    # ---- 2. 图：分块热图（一个细胞类型一个小图）-----------------------------
    # 条件顺序是后面火山图与 summary 共用的，别在改造绘图时把它弄丢
    cond_list = list(conds)
    # 原来把所有「类型 × 基因」堆进一张图：9 个类型 × 每类型 20 个基因 = 上百行，
    # 标签糊成一条灰带，读者既看不出块结构，也不知道哪几行属于同一个类型。
    # 改成小多图：每个类型一个面板、最多 8 个基因、共享一条色标。
    #
    # 同一类型常常有两个方向（A vs 其余、B vs 其余），内容近似镜像，所以每个
    # 类型只保留 |logFC| 最大的那个比较，面板数控制在 6 个以内。
    per_type: dict[str, tuple[float, dict]] = {}
    for fr in fig_rows:
        sub = de[(de["group"] == fr["group"]) & (de["condition"] == fr["condition"])]
        score = float(sub["logFC"].abs().max()) if len(sub) else 0.0
        cur = per_type.get(fr["group"])
        if cur is None or score > cur[0]:
            per_type[fr["group"]] = (score, fr)
    panels = [v[1] for v in sorted(per_type.values(), key=lambda x: -x[0])][:9]

    # 列顺序按条件分组，同条件的样本挨在一起，读者才能看出「组内像、组间不像」
    order = sorted(range(len(samples)), key=lambda i: (samples[i][1], names[i]))
    shown = [samples[i][1] for i in order]
    ccol = {c: PALETTE[k % len(PALETTE)] for k, c in enumerate(dict.fromkeys(shown))}

    if panels:
        ncol = min(3, len(panels))
        nrow = int(np.ceil(len(panels) / ncol))
        cell_h = 0.24
        fig, axes = plt.subplots(nrow, ncol, squeeze=False,
                                 figsize=(2.6 * ncol, max(2.4, cell_h * 8 * nrow + 1.5)))
        im = None
        for k, fr in enumerate(panels):
            ax = axes[k // ncol][k % ncol]
            genes_k = list(dict.fromkeys(fr["genes"]))[: min(8, args.top)]
            if not genes_k:
                ax.axis("off")
                continue
            mat = np.full((len(genes_k), len(order)), np.nan)
            for j, i in enumerate(order):
                if (i, fr["group"]) in bulk:
                    arr = bulk[(i, fr["group"])]
                    for r, g in enumerate(genes_k):
                        gi = gidx.get(g)
                        if gi is not None:
                            mat[r, j] = arr[gi]
            z = mat.copy()
            for r in range(z.shape[0]):
                row, ok = z[r], ~np.isnan(z[r])
                if ok.sum() >= 2 and np.nanstd(row) > 0:
                    z[r, ok] = (row[ok] - np.nanmean(row)) / np.nanstd(row)
            im = ax.imshow(z, aspect="auto", cmap=DIV, vmin=-1.5, vmax=1.5,
                           interpolation="nearest")
            ax.set_yticks(range(len(genes_k)))
            ax.set_yticklabels([_clip(g, 13) for g in genes_k], fontsize=6.2)
            ax.set_xticks(range(len(order)))
            bottom = (k // ncol) == (nrow - 1) or (k + ncol >= len(panels))
            ax.set_xticklabels([names[i] for i in order] if bottom else [],
                               fontsize=6, rotation=45, ha="right")
            if not bottom:
                ax.tick_params(labelbottom=False)   # 列名只在最底一行出现
            if bottom:
                for lab, i in zip(ax.get_xticklabels(), order):
                    lab.set_color(ccol[samples[i][1]])
            ax.set_title(f"{_clip(fr['group'], 18) } · {fr['condition']}",
                         fontsize=7.5, loc="left", pad=3)
            ax.grid(False)
            for s in ax.spines.values():
                s.set_visible(False)
            ax.tick_params(length=0)

        head = "Top between-sample genes · pseudobulk log CPM (row z-score)"
        if len(order) == 2:
            head += "  ·  2 samples: every row is ±1 by construction (direction only)"
        if not any(fr.get("tested", False) for fr in panels) and not any(
                r.get("tested") for r in group_rows):
            head += "  ·  no statistical test (too few samples per side)"
        fig.suptitle(head, fontsize=9.5, x=0.02, ha="left")
        fig.subplots_adjust(left=0.16, right=0.88, top=0.88, bottom=0.12,
                            wspace=0.45, hspace=0.5)
        if im is not None:
            cax = fig.add_axes([0.90, 0.18, 0.016, 0.62])
            cb = fig.colorbar(im, cax=cax)
            cb.ax.tick_params(labelsize=6, length=2)
            cb.outline.set_visible(False)
            cb.set_label("row z-score", fontsize=6.5)
        _save(fig, out, "de_between_heatmap")
        plt.close(fig)

    # ---- 3. 图：哑铃图（每个类型最强的一对基因，两个条件的均值）---------------
    # 原来是「4 个几乎空白的小面板、每个面板 2 个点」——既浪费版面，也没告诉
    # 读者效应量。哑铃图一行一个基因：两端是两组的均值，中间线段就是差距，
    # 一眼能看出「样本是否真的分开」以及差多少。
    dum = []
    for t, (_score, fr) in per_type.items():
        g = fr["top_gene"]
        k = gidx.get(g)
        if k is None:
            continue
        by_cond: dict[str, list[float]] = {}
        for i, (_p, c) in enumerate(samples):
            if (i, t) in bulk:
                by_cond.setdefault(c, []).append(float(bulk[(i, t)][k]))
        if len(by_cond) < 2:
            continue
        means = {c: float(np.mean(v)) for c, v in by_cond.items()}
        sub = de[(de["group"] == t) & (de["gene"] == g)
                 & (de["condition"] == fr["condition"])]
        lfc_g = float(sub["logFC"].iloc[0]) if len(sub) else 0.0
        dum.append((t, g, means, lfc_g))
    if dum:
        dum.sort(key=lambda x: -abs(x[3]))
        fig, ax = plt.subplots(figsize=(5.4, max(2.2, 0.42 * len(dum) + 1.3)))
        conds_here = [c for c in dict.fromkeys(shown) if any(c in d[2] for d in dum)]
        for y, (t, g, means, lfc_g) in enumerate(dum):
            vals = [means.get(c) for c in conds_here]
            ok = [v for v in vals if v is not None]
            if len(ok) < 2:
                continue
            ax.plot([min(ok), max(ok)], [y, y], color="#D8D3E0", lw=2.2,
                    solid_capstyle="round", zorder=1)
            for c in conds_here:
                v = means.get(c)
                if v is None:
                    continue
                ax.scatter(v, y, s=52, color=ccol.get(c, "#5B4B8A"),
                           edgecolor="white", linewidth=0.8, zorder=3)
            # 偏移太小会把正负号压在圆点下面（看起来像没有符号）
            ax.text(max(ok) + 0.045 * (ax.get_xlim()[1] - ax.get_xlim()[0] or 1),
                    y, f"{lfc_g:+.1f}", va="center", ha="left", fontsize=6.8,
                    zorder=6, color="#5B4B8A" if lfc_g > 0 else "#2F5AA8")
        ax.set_yticks(range(len(dum)))
        # 每行最强比较可能来自不同条件（A vs 其余 / B vs 其余），不写清就会被
        # 读成同一个方向的效应
        cond_of = {fr["group"]: fr["condition"] for _s, fr in per_type.values()}
        ax.set_yticklabels([f"{_clip(d[1], 11)} · {_clip(d[0], 12)}"
                            f"  ({cond_of.get(d[0], '')} vs rest)" for d in dum],
                           fontsize=6.8)
        ax.set_xlabel("pseudobulk log CPM", fontsize=7.5)
        ax.set_title("Strongest gene per cell type · group means (logFC at right)",
                     fontsize=9, loc="left", pad=18)
        ax.margins(x=0.22)
        ax.axvline(0, color="#EDE9F2", lw=0.8, zorder=0)
        no_grid(ax)
        ax.tick_params(length=0)
        for c in conds_here:
            ax.scatter([], [], s=52, color=ccol.get(c, "#5B4B8A"),
                       edgecolor="white", linewidth=0.8, label=c)
        ax.legend(frameon=False, fontsize=6.5, loc="lower right",
                  bbox_to_anchor=(1.0, 1.0), ncol=2, handletextpad=0.3,
                  borderpad=0.2, columnspacing=1.0)
        fig.tight_layout()
        _save(fig, out, "de_between_dots")
        plt.close(fig)

    # ---- 4. 图：火山图（只在真的有可能出现显著结果时画）---------------------
    # 样本量不足以让任何基因过 BH 时，火山图只会是「一条贴底的灰带」——那种图
    # 比不画更糟：读者会以为「什么都没有」。这种情况靠热图 + 样本散点说话，
    # 并把「为什么没有」写进 summary 的 power 字段。
    testable = de[de["pval"].notna()] if any_att else de.iloc[0:0]
    if len(testable):
        conds_t = [c for c in cond_list if c in set(testable["condition"])]
        fig, axes = plt.subplots(1, len(conds_t), squeeze=False,
                                 figsize=(3.6 * len(conds_t), 3.6))
        for ax, c in zip(axes[0], conds_t):
            d = testable[testable["condition"] == c]
            sig = (d["qval"] < 0.05) & (d["logFC"].abs() >= args.lfc)
            ax.scatter(d.loc[~sig, "logFC"], -np.log10(d.loc[~sig, "qval"].clip(lower=1e-100)),
                       s=4, c="#D9D2E0", linewidths=0, rasterized=True)
            ax.scatter(d.loc[sig & (d["logFC"] > 0), "logFC"],
                       -np.log10(d.loc[sig & (d["logFC"] > 0), "qval"].clip(lower=1e-100)),
                       s=6, c=UP_COLOR, linewidths=0, rasterized=True)
            ax.scatter(d.loc[sig & (d["logFC"] < 0), "logFC"],
                       -np.log10(d.loc[sig & (d["logFC"] < 0), "qval"].clip(lower=1e-100)),
                       s=6, c=DOWN_COLOR, linewidths=0, rasterized=True)
            ax.axhline(-np.log10(0.05), color=MUTED, lw=.6, ls="--")
            for x in (-args.lfc, args.lfc):
                ax.axvline(x, color=MUTED, lw=.6, ls="--")
            ax.set_title(f"{c} vs rest", fontsize=9)
            ax.set_xlabel("logFC (log CPM)", fontsize=7.5)
            ax.set_ylabel("−log10 q (capped at 1e-100)", fontsize=7.5)
            ax.tick_params(labelsize=7)
            no_grid(ax)
        fig.suptitle("Between-sample differential expression (pseudobulk Wilcoxon + BH)",
                     fontsize=10)
        fig.tight_layout()
        _save(fig, out, "de_between_volcano")
        plt.close(fig)

    # ---- 5. summary ---------------------------------------------------------
    files = [p.name for p in sorted(out.glob("*"))
             if p.suffix in (".png", ".pdf", ".csv", ".json")]
    n_sig = int(((de["qval"].fillna(1) < 0.05)
                 & (de["logFC"].abs() >= args.lfc)).sum()) if any_att else None
    qf = [r["q_floor"] for r in group_rows if r["q_floor"] is not None]
    summary = {
        "group_key": key_used,
        "conditions": cond_list,
        "n_conditions": len(cond_list),
        "n_samples": len(samples),
        "samples": [{"name": names[i], "condition": samples[i][1]} for i in range(len(samples))],
        "n_types_compared": len({r["group"] for r in group_rows}),
        "n_groups_analysed": len(group_rows),
        "n_sig": n_sig,
        "n_sig_up": int(sum(r["n_sig_up"] for r in group_rows)),
        "n_sig_down": int(sum(r["n_sig_down"] for r in group_rows)),
        "lfc_threshold": args.lfc,
        "min_pct": args.min_pct,
        "min_cells": args.min_cells,
        "tested": bool(de["pval"].notna().any()),
        # 「能不能显著」是样本量的函数，和「有没有差异」是两件事，单独一组字段
        "power": {
            "any_attainable": any_att,
            "n_comparisons": len(group_rows),
            "n_not_attainable": sum(1 for x in attainable if not x),
            "min_q_floor": round(min(qf), 4) if qf else None,
            "max_q_floor": round(max(qf), 4) if qf else None,
            "suggested_n_per_group": suggested_n(
                max((r["n_tested"] for r in group_rows), default=0)),
        },
        "min_samples_per_side": int(min(min(v["n_samples_cond"], v["n_samples_rest"])
                                       for v in group_rows)),
        "groups": group_rows,
        "warnings": warnings,
        "method": "pseudobulk (sum counts per sample x type) → log CPM → "
                  "Wilcoxon across samples + BH; p only when n>=3 per side",
        "files": files,
    }
    (out / "de_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    verdict = ("已做检验" if summary["tested"] else "样本不足，仅报 logFC") \
        if any_att else "样本量不足，任何基因都不可能过 BH"
    print(f"[done] {out} · {len(samples)} 样本 × {len(types)} 类型 · "
          f"显著 {summary['n_sig_up']}↑/{summary['n_sig_down']}↓ （{verdict}）")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
