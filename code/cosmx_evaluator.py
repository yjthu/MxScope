#!/usr/bin/env python3
"""CosMx 数据集自动评估器（Evaluator）。

把八轮评估形成的规则变成可执行判定，而不是写在报告里的文字。

流程：
  1. 读取层：坐标符号断言 + 覆盖率闸门 + schema 检查
  2. FOV 级质控：深度、低深度细胞占比、FOV 间质量结构
  3. 稳定性：读取已有的 3×3 网格结果（或提示先运行网格）
  4. 判定：对每个谱系给出 ROBUST / SENSITIVE / UNSTABLE / NOT_ASSAYABLE，
     并对整个数据集给出 REPORTABLE / WITH_CAVEATS / NOT_REPORTABLE

用法:
  python cosmx_evaluator.py --dir data/raw/<sample> \
      --stability runs/stability_xxx/stability_long.csv --out runs/eval_<sample>
"""
from __future__ import annotations

import argparse
import json
import re
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from cosmx_reader import build_anndata, find_expr_file, find_one, is_control


def summarize_stability(long_csv: Path) -> pd.DataFrame:
    d = pd.read_csv(long_csv)
    s = d.groupby("lineage")["pct"].agg(["median", "min", "max"])
    s["range"] = s["max"] - s["min"]
    return s


def classify(lineage: str, row: pd.Series, low_cut: float, high_cut: float) -> str:
    if row["median"] < 1.0:
        return "NOT_ASSAYABLE"
    if row["range"] < low_cut:
        return "ROBUST"
    if row["range"] <= high_cut:
        return "SENSITIVE"
    return "UNSTABLE"


def _expected_names(out: Path) -> list[str]:
    """人工声明的期望谱系名（与 EXPECTED_LINEAGE 闸门同一来源）。"""
    ap = Path(out).resolve().parent / "annot" / "annotation_summary.json"
    if not ap.is_file():
        return []
    try:
        summ = json.loads(ap.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    items = (summ.get("expected_lineages") or {}).get("items") or {}
    return [str(k) for k in items]


def summarize_stability_v2(long: pd.DataFrame, op_mc: float | None = None,
                           op_res: float | None = None,
                           low_cut: float = 5.0, high_cut: float = 15.0,
                           expected: list[str] | None = None) -> dict:
    """稳定性判据 v2：推断稳定性（降档）与 QC 敏感性（只披露）两轴分开。

    规则写定于重算之前（_internal/bench/phase0/STABILITY_CRITERION_V2.md）：
      - 推断轴 I：min_counts 固定在工作点，只变 resolution；
      - QC 轴 Q：resolution 固定在工作点，只变 min_counts；
      - 推断轴上的结构性事件才降档：E1 主要谱系跌破 5%（<1% 升级为不稳定）、
        E2 主要谱系排序翻转、E3 期望谱系出没、E4 Unresolved 超过
        max(2×推断轴中位, 15%)；
      - 主要谱系占比极差只作不确定度带随数值报告；Unresolved 不计入谱系。
    """
    df = long.copy()
    df["min_counts"] = df["min_counts"].astype(float)
    df["resolution"] = df["resolution"].astype(float)
    mcs = sorted(float(v) for v in df["min_counts"].unique())
    ress = sorted(float(v) for v in df["resolution"].unique())
    center_missing: list[str] = []

    def _pick(vals: list[float], target, label: str) -> float:
        if target not in (None, 0) and any(abs(float(target) - v) < 1e-9 for v in vals):
            return float(target)
        center_missing.append(label)
        tgt = float(target) if target not in (None, 0) else float(np.median(vals))
        return min(vals, key=lambda v: abs(v - tgt))

    mc = _pick(mcs, op_mc, "min_counts")
    res = _pick(ress, op_res, "resolution")
    inf = df[(df["min_counts"] - mc).abs() < 1e-9]
    piv = inf.pivot_table(index="resolution", columns="lineage", values="pct",
                          aggfunc="mean")
    inf_res = [float(x) for x in piv.index]
    out: dict = {
        "rule": "v2",
        "operating_point": {"min_counts": mc, "resolution": res},
        "requested": {"min_counts": op_mc, "resolution": op_res},
        "center_missing": center_missing,
        "inference_axis": inf_res,
        "qc_axis": mcs,
        "majors": [], "events": [], "events_by_lineage": {},
        "band_max": 0.0, "unresolved": None, "qc_band": None,
        "level": "NOT_ASSESSABLE", "n_unstable": 0, "n_sensitive": 0,
        "rows": [],
    }
    if len(inf_res) < 2:
        out["note"] = "推断轴参数点不足两个，未评估"
        return out

    ref = piv.loc[res] if res in piv.index else piv.median(axis=0)
    cols = [str(c) for c in piv.columns if str(c) != "Unresolved"]
    med = piv[cols].median(axis=0)
    majors = [c for c in cols if float(med[c]) >= low_cut]
    events: list[dict] = []

    # E1 存在性翻转
    for l in majors:
        lo = float(piv[l].min())
        if lo < low_cut:
            at = float(piv[l].idxmin())
            events.append({"type": "presence_flip", "lineage": l,
                           "label": "主要谱系低于 5% 支持",
                           "severity": "UNSTABLE" if lo < 1.0 else "SENSITIVE",
                           "resolution": round(at, 3), "pct": round(lo, 1),
                           "reference": round(float(ref[l]), 1)})

    # E2 排序翻转（相邻主要谱系之间）
    order = sorted(majors, key=lambda c: -float(ref[c]))
    for a, b in zip(order, order[1:]):
        diff = (piv[a].astype(float) - piv[b].astype(float)).to_numpy()
        if (diff > 0).any() and (diff < 0).any():
            j = int(np.argmax(np.abs(diff)))
            events.append({"type": "rank_flip", "lineage": f"{a} / {b}",
                           "pair": [a, b], "label": "主要谱系排序翻转",
                           "severity": "SENSITIVE",
                           "resolution": round(float(piv.index[j]), 3),
                           "pct": round(float(abs(diff[j])), 1),
                           "reference": round(float(abs(ref[a] - ref[b])), 1)})

    # E3 期望谱系出没
    for l in (expected or []):
        l = str(l)
        if l not in piv.columns or l == "Unresolved":
            continue
        vals = piv[l].astype(float).to_numpy()
        if float(vals.min()) == 0.0 < float(vals.max()):
            j = int(np.argmin(vals))
            events.append({"type": "expected_flip", "lineage": l,
                           "label": "期望谱系在扰动下消失",
                           "severity": "SENSITIVE",
                           "resolution": round(float(piv.index[j]), 3),
                           "pct": 0.0, "reference": round(float(ref[l]), 1)})

    # E4 注释退化（Unresolved 作为质量指标单列）
    unresolved = None
    if "Unresolved" in piv.columns:
        us = piv["Unresolved"].astype(float).to_numpy()
        u_base = float(np.median(us))
        thr = max(2.0 * u_base, 15.0)
        unresolved = {"median": round(u_base, 2), "min": round(float(us.min()), 2),
                      "max": round(float(us.max()), 2),
                      "range": round(float(us.max() - us.min()), 2),
                      "threshold": round(thr, 2)}
        if float(us.max()) > thr:
            j = int(np.argmax(us))
            events.append({"type": "annotation_degraded", "lineage": "Unresolved",
                           "label": "注释退化（Unresolved 升高）",
                           "severity": "SENSITIVE",
                           "resolution": round(float(piv.index[j]), 3),
                           "pct": round(float(us[j]), 1),
                           "reference": round(u_base, 1)})

    bands = {l: {"median": round(float(med[l]), 2),
                 "min": round(float(piv[l].min()), 2),
                 "max": round(float(piv[l].max()), 2),
                 "range": round(float(piv[l].max() - piv[l].min()), 2)}
             for l in majors}
    band_max = max((b["range"] for b in bands.values()), default=0.0)

    by_lin: dict[str, list[str]] = {}
    for e in events:
        keys = e.get("pair") or [e["lineage"]]
        for k in keys:
            by_lin.setdefault(str(k), []).append(e["severity"])
    verdicts: dict[str, str] = {}
    for c in piv.columns:
        c = str(c)
        if c == "Unresolved":
            verdicts[c] = "NOT_ASSAYABLE"
        elif c in by_lin:
            verdicts[c] = "UNSTABLE" if "UNSTABLE" in by_lin[c] else "SENSITIVE"
        else:
            verdicts[c] = "ROBUST" if c in majors else "NOT_ASSAYABLE"

    rows = []
    for c in sorted((str(x) for x in piv.columns),
                    key=lambda k: -float(piv[k].astype(float).median())):
        vals = piv[c].astype(float)
        rows.append({"lineage": c, "median": round(float(vals.median()), 3),
                     "min": round(float(vals.min()), 3),
                     "max": round(float(vals.max()), 3),
                     "range": round(float(vals.max() - vals.min()), 3),
                     "verdict": verdicts.get(c, "NOT_ASSAYABLE")})

    # QC 轴：只披露（改变的可能是进入分析的细胞集合）
    qc = df[(df["resolution"] - res).abs() < 1e-9]
    qc_rows: list[dict] = []
    totals: dict[str, int] = {}
    if len(mcs) >= 2 and not qc.empty:
        qpiv = qc.pivot_table(index="min_counts", columns="lineage", values="pct",
                              aggfunc="mean")
        tc = qc.groupby("min_counts")["total_cells"].max().to_dict()
        totals = {f"{float(k):g}": int(v) for k, v in tc.items()}
        for c in qpiv.columns:
            if str(c) == "Unresolved":
                continue
            vals = qpiv[c].astype(float)
            qc_rows.append({"lineage": str(c),
                            "at_op": round(float(qpiv.loc[mc, c]), 1) if mc in qpiv.index else None,
                            "min": round(float(vals.min()), 1),
                            "max": round(float(vals.max()), 1),
                            "range": round(float(vals.max() - vals.min()), 1)})
        qc_rows.sort(key=lambda r: -r["range"])

    sev = [e["severity"] for e in events]
    level = ("UNSTABLE" if "UNSTABLE" in sev else
             "SENSITIVE" if sev else "PASS")
    out.update({
        "majors": majors, "events": events, "events_by_lineage": by_lin,
        "bands": bands, "band_max": round(float(band_max), 2),
        "unresolved": unresolved,
        "qc_band": {"min_counts": [f"{v:g}" for v in mcs],
                    "total_cells": totals, "rows": qc_rows},
        "level": level,
        "n_unstable": sum(1 for s in sev if s == "UNSTABLE"),
        "n_sensitive": sum(1 for s in sev if s == "SENSITIVE"),
        "rows": rows,
    })
    return out


def _gate_note(gate: str, report: dict) -> str:
    """Short English summary for one gate — the Chinese detail stays in the md."""
    d = report.get("depth") or {}
    c = report.get("coordinate_convention") or {}
    sc = report.get("schema") or {}
    cov = report.get("sample_coverage") or {}
    if gate == "DEPTH":
        med = d.get("median_counts")
        frac = d.get("frac_cells_below_min")
        if med is None:
            return "no depth statistics"
        tail = f"{frac * 100:.1f}% below min" if isinstance(frac, (int, float)) else ""
        return f"median {med:g} counts" + (f" · {tail}" if tail else "")
    if gate == "COORDINATES":
        mir = " (mirrored)" if c.get("y_mirrored") else ""
        return f"sign x={c.get('sign_x', '?')}, y={c.get('sign_y', '?')}{mir}"
    if gate == "SCHEMA_COUNTS":
        n = sc.get("exprMat_n_id_columns")
        return f"{n} ID columns" if n is not None else "expression matrix parsed"
    if gate == "SAMPLE_COVERAGE":
        if not cov.get("available"):
            return "no FOVindexing.csv"
        return "coverage checked"
    if gate == "NEGATIVE_CONTROL":
        m = re.search(r"([\d.]+)%", str(report.get("_neg_detail") or ""))
        return f"{m.group(1)}% FOVs anomalous" if m else "control counts checked"
    return ""


def _gate_figure(out: Path, report: dict) -> str:
    """One picture that answers "能直接用吗" — gate board with the verdict on top.

    All text is English so the PNG sits comfortably next to the other stage
    figures; the per-gate Chinese detail stays in evaluation.md.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from plotstyle import save as _save, setup as _setup
    from plotstyle import BAD as _BAD, OK as _OK, WARN as _WARN
    _setup()
    plt.rcParams["font.family"] = "DejaVu Sans"
    gates = report.get("gates") or [{"gate": "—", "level": "UNKNOWN", "detail": ""}]
    verdict = str(report.get("overall_verdict") or "UNKNOWN")
    level_color = {"PASS": _OK, "WARN": _WARN, "FAIL": _BAD,
                   "UNKNOWN": "#9A93A4"}
    verdict_color = {"REPORTABLE": _OK, "WITH_CAVEATS": _WARN,
                     "NOT_REPORTABLE": _BAD}.get(verdict, "#9A93A4")

    # 负对照的占比只存在于中文 detail 里，先摘出来给英文摘要用
    for g in gates:
        if g.get("gate") == "NEGATIVE_CONTROL":
            report["_neg_detail"] = str(g.get("detail") or "")

    n = len(gates)
    fig, ax = plt.subplots(figsize=(9.2, 1.35 + 0.34 * n), dpi=150)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.0, 1.055, "Evaluation gates", fontsize=13, fontweight="bold",
            color="#2b2430", va="bottom")
    ax.text(0.0, 1.0, f"Verdict: {verdict}", fontsize=9, color="white",
            va="top", ha="left", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.3", facecolor=verdict_color,
                      edgecolor="none"))

    top = 0.855
    row_h = 0.80 / n
    for i, g in enumerate(gates):
        yc = top - (i + 0.5) * row_h
        level = str(g.get("level") or "UNKNOWN")
        col = level_color.get(level, "#9AA3A0")
        ax.add_patch(plt.Rectangle((0.0, yc - row_h * 0.28), 0.005, row_h * 0.56,
                                   facecolor=col, edgecolor="none"))
        ax.text(0.018, yc, str(g.get("gate") or ""), fontsize=8.6,
                family="DejaVu Sans Mono", color="#2b2430", va="center")
        note = _gate_note(str(g.get("gate") or ""), report)
        if note:
            ax.text(0.285, yc, note, fontsize=8.2, color="#6b6474", va="center")
        ax.text(0.985, yc, level, fontsize=8, color=col, fontweight="bold",
                va="center", ha="right",
                bbox=dict(boxstyle="round,pad=0.26", facecolor=col + "1f",
                          edgecolor="none"))
        if i < n - 1:
            ax.plot([0.0, 1.0], [yc - row_h / 2, yc - row_h / 2],
                    color="#f0ebf4", lw=0.8)

    foot = (f"{report.get('n_cells', 0):,} cells · {report.get('n_fov', 0)} FOV · "
            f"purpose: {report.get('purpose', '—')}")
    ax.text(0.0, 0.015, foot, fontsize=7.6, color="#8b8492", va="bottom")
    ax.text(1.0, 0.015, "Per-gate details: evaluation.md", fontsize=7.6,
            color="#8b8492", va="bottom", ha="right")

    fig.tight_layout()
    name = "evaluation_gates"
    _save(fig, out, name)
    plt.close(fig)
    return f"{name}.png"


def _axis_index(v: np.ndarray) -> tuple[np.ndarray, int]:
    """把一维坐标聚成行列：FOV 中心有亚微米抖动，直接 round 会把每个 FOV 判成独立列。

    做法按间隙聚类——坐标排序后，同一列内的抖动只有几微米，列间距是几百微米，
    用间隙的 90 分位数当网格步长，超过 30% 步长才算翻下一列。
    """
    u = np.sort(np.unique(v))
    if len(u) < 2:
        return np.zeros(len(v), dtype=int), 1
    d = np.diff(u)
    d = d[d > 0]
    if not len(d):
        return np.zeros(len(v), dtype=int), 1
    # 间隙分两类：同列内的坐标抖动（µm 级）与真实列间距（百 µm 级）。
    # 用「比抖动大一个数量级」的中位间隙当步长，抖动再大也拆不开一列。
    jitter = float(np.median(d))
    big = d[d > 10 * max(jitter, 1e-9)]
    step = float(np.median(big)) if len(big) else jitter
    tol = max(0.45 * step, 1e-6)
    lab = np.zeros(len(u), dtype=int)
    prev, k = u[0], 0
    for i in range(1, len(u)):
        if u[i] - prev > tol:
            k += 1
        lab[i] = k
        prev = u[i]
    pos = np.searchsorted(u, v)
    return lab[pos], int(k + 1)


def _fov_grid(adata) -> pd.DataFrame:
    """把 FOV 摆到行列网格上：返回 fov -> (row, col)。

    CosMx 的 FOV 编号沿行蛇形（走到尽头后下一行反向），因此 FOV 号的相邻
    并不等于空间相邻；必须用坐标。坐标缺失时返回空表，调用方按「散点」处理。
    """
    if "spatial" not in getattr(adata, "obsm", {}):
        return pd.DataFrame()
    xy = pd.DataFrame(np.asarray(adata.obsm["spatial"], dtype=float)[:, :2],
                      columns=["x", "y"])
    xy["fov"] = adata.obs["fov"].astype(str).to_numpy()
    c = xy.groupby("fov")[["x", "y"]].mean()
    c["col"], n_col = _axis_index(c["x"].to_numpy())
    c["row"], n_row = _axis_index(c["y"].to_numpy())
    c["n_col"], c["n_row"] = n_col, n_row
    # 相对位置（0-1），用来在报告里说「右下角」而不必给绝对毫米数
    c["rel_x"] = (c["col"] + 0.5) / max(n_col, 1)
    c["rel_y"] = (c["row"] + 0.5) / max(n_row, 1)
    return c


def _components(grid: pd.DataFrame, flagged: set[str], seed: int = 0,
                draws: int = 200) -> dict:
    """异常 FOV 在网格上连成几块：全部一块 = 区域性化学问题；碎成多块 = 零散噪声。

    另外给两个随机基线（相邻率、块数）：网格本身常有空洞，随机抽同样多的 FOV
    也会有一半以上「彼此相邻」，只看相邻率会夸大。
    """
    out = {"adjacency": 0.0, "adjacency_baseline": 0.0,
           "n_components": 0, "components_baseline": 0.0,
           "largest_share": 0.0}
    if grid.empty or not flagged:
        return out
    pos = {(int(r), int(c)): f for f, r, c in
           zip(grid.index, grid["row"], grid["col"])}
    nb = ((1, 0), (-1, 0), (0, 1), (0, -1))

    def _stats(sel: set[str]) -> tuple[float, int, float]:
        if not sel:
            return 0.0, 0, 0.0
        adj = 0
        for (r, c), f in pos.items():
            if f in sel and any(pos.get((r + dr, c + dc)) in sel for dr, dc in nb):
                adj += 1
        seen: set[str] = set()
        comps: list[int] = []
        for f in sel:
            if f in seen:
                continue
            stack, size = [f], 0
            seen.add(f)
            while stack:
                cur = stack.pop()
                size += 1
                rc = next((k for k, v in pos.items() if v == cur), None)
                if rc is None:
                    continue
                for dr, dc in nb:
                    n = pos.get((rc[0] + dr, rc[1] + dc))
                    if n in sel and n not in seen:
                        seen.add(n)
                        stack.append(n)
            comps.append(size)
        return adj / len(sel), len(comps), max(comps) / len(sel)

    a, k, big = _stats(flagged)
    keys = list(pos.values())
    m = min(len(flagged), len(keys))
    rng = np.random.default_rng(seed)
    base_a, base_k = [], []
    for _ in range(draws):
        s = set(rng.choice(keys, m, replace=False))
        aa, kk, _ = _stats(s)
        base_a.append(aa)
        base_k.append(kk)
    out.update({"adjacency": round(a, 3),
                "adjacency_baseline": round(float(np.mean(base_a)), 3),
                "n_components": k, "components_baseline": round(float(np.mean(base_k)), 2),
                "largest_share": round(big, 3)})
    return out


def mixed_lineage_gate(out: Path, diff: bool = False) -> dict | None:
    """混谱簇闸门：未定簇里「最高两类 marker 得分都强（≥1）且几乎并列」。

    与「两类都低」分开：两类都低是 panel 没有判别信息（换聚类参数也没用）；
    两类都强却并列，说明同一簇里像是混合了两个谱系——最常见的原因是聚类分辨率
    偏低（把不该合的细胞合进一个簇）或双细胞。实测 6K 皮层 r=0.8：簇 3 的
    SmoothMuscle_Pericyte 2.25 与 Endothelial 2.21 只差 0.04，整簇 405 细胞
    被判未定、内皮 recall 0%；同一份数据提到 r=1.5 后该簇消失、内皮 recall 85%。
    这条闸门把「该调参数」的情况从「panel 判不了」里分出来，并给出可执行建议。

    读的是 run 目录下 ``annot/cluster_scores.csv``；文件不存在时返回 None
    （单独跑评估、没有注释产物时不应误报）。
    """
    cs = Path(out).resolve().parent / "annot" / "cluster_scores.csv"
    if not cs.is_file():
        return None
    try:
        cdf = pd.read_csv(cs, dtype={"leiden": str})
    except Exception as exc:  # noqa: BLE001 - 闸门读不到产物不该让整步失败
        print(f"[warn] cluster_scores.csv 读不了（{exc}），跳过混谱闸门", flush=True)
        return None
    fixed_cols = {"leiden", "label", "margin", "n_cells", "manual_override"}
    mixed: list[dict] = []
    n_all = 0
    for _, r in cdf.iterrows():
        n_c = int(float(r.get("n_cells") or 0))
        n_all += n_c
        if str(r.get("label")) != "Unresolved":
            continue
        if str(r.get("manual_override") or "0").strip() not in ("", "0", "0.0"):
            continue
        sc: dict[str, float] = {}
        for k, v in r.items():
            if k in fixed_cols or pd.isna(v):
                continue
            try:
                sc[k] = float(v)
            except (TypeError, ValueError):
                continue
        top = sorted(sc.items(), key=lambda kv: -kv[1])[:2]
        if len(top) == 2 and top[1][1] >= 1.0:
            mixed.append({"leiden": str(r.get("leiden")), "n": n_c,
                          "top1": top[0][0], "s1": round(top[0][1], 2),
                          "top2": top[1][0], "s2": round(top[1][1], 2),
                          "margin": round(top[0][1] - top[1][1], 2)})
    if not mixed:
        return None
    n_cells = sum(m["n"] for m in mixed)
    share = n_cells / max(n_all, 1)
    desc = "；".join(
        f"簇 {m['leiden']}（{m['n']} 个细胞）{m['top1']} {m['s1']:.2f} vs "
        f"{m['top2']} {m['s2']:.2f}，差 {m['margin']:.2f}" for m in mixed[:3])
    detail = (f"{len(mixed)} 个簇（{n_cells:,} 个细胞，占 {share * 100:.1f}%）"
              f"最高两类 marker 得分都 ≥1 且几乎并列（{desc}）——同一簇里像混了"
              f"两个谱系，常见于聚类分辨率偏低或双细胞；建议提高 cluster.resolution "
              f"重跑后复查这些簇，或到注释阶段做人工复核")
    return {"gate": "MIXED_LINEAGE", "level": "BLOCK" if diff else "WARN",
            "detail": detail, "n_clusters": len(mixed), "n_cells": n_cells,
            "share": round(share, 4), "clusters": mixed[:8]}


def reference_transfer_gate(out: Path) -> dict | None:
    """参考转移是否参与、为什么没参与——都要在判定里留一条。

    以前「图谱与组织不匹配被跳过」只写在报告参考章，总判定仍是 REPORTABLE：
    读者只看总判定会以为参考交叉核对做过。这里补一条闸门：
    - 跳过/无图谱 → WARN，说明原因并建议指定同组织图谱或人工复核；
    - 跑了但不足以作证据（informative=False，多为置信度低/share 不过半）→ WARN；
    - 可用 → PASS。
    """
    run = Path(out).resolve().parent
    tp = run / "transfer" / "labeltransfer_summary.json"
    if not tp.is_file():
        return None
    try:
        s = json.loads(tp.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    skipped = str(s.get("skipped_reason") or "").strip()
    used = int(s.get("n_models_used") or 0)
    med = float(s.get("median_cell_confidence") or 0)
    n_rel = int(s.get("n_reliable_clusters") or 0)
    n_tot = int(s.get("n_clusters_total") or 0)
    if skipped or not used:
        reason = skipped or "没有可用的参考图谱"
        return {"gate": "REFERENCE_TRANSFER", "level": "WARN",
                "detail": f"参考转移未参与裁决：{reason}；注释结论只基于 marker 证据，"
                          f"可在 transfer.model 指定组织匹配的图谱后重跑，或按人工复核确认",
                "skipped": True, "reason": reason, "n_reliable": n_rel, "n_total": n_tot,
                "median_conf": round(med, 3)}
    if not bool(s.get("informative")):
        return {"gate": "REFERENCE_TRANSFER", "level": "WARN",
                "detail": f"参考转移不足以作为裁决证据（中位置信度 {med:.3f}，"
                          f"可用簇 {n_rel}/{n_tot}）；只作方向提示，可换一张与 panel/组织更匹配的图谱",
                "skipped": False, "reason": "", "n_reliable": n_rel, "n_total": n_tot,
                "median_conf": round(med, 3)}
    return {"gate": "REFERENCE_TRANSFER", "level": "PASS",
            "detail": f"参考转移可用（中位置信度 {med:.3f}，可用簇 {n_rel}/{n_tot}）",
            "skipped": False, "reason": "", "n_reliable": n_rel, "n_total": n_tot,
            "median_conf": round(med, 3)}


def expected_lineage_gate(out: Path) -> dict | None:
    """人工声明「应存在的谱系」核对（annot/annotation_summary.json 的 expected_lineages）。

    读不到声明（没传 --expect-lineages）时返回 None，不产生闸门。
    """
    run = Path(out).resolve().parent
    ap = run / "annot" / "annotation_summary.json"
    if not ap.is_file():
        return None
    try:
        summ = json.loads(ap.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    exp = summ.get("expected_lineages") or {}
    items = exp.get("items") or {}
    if not items:
        return None
    statuses = {k: str((v or {}).get("status") or "") for k, v in items.items()}
    n = len(statuses)
    bad = [k for k, st in statuses.items() if st != "detected"]
    packed = [{"name": k, "status": st,
               "n_usable": len((items[k] or {}).get("usable_markers") or []),
               "n_present": int((items[k] or {}).get("present_in_panel") or 0),
               "n_clusters": int((items[k] or {}).get("n_clusters") or 0)}
              for k, st in statuses.items()]
    if not bad:
        return {"gate": "EXPECTED_LINEAGE", "level": "PASS",
                "detail": f"人工声明的期望谱系均检出（{n}/{n}）：{'、'.join(statuses)}",
                "n_requested": n, "n_missing": 0, "items": packed}
    bits = []
    for k in bad:
        v = items[k] or {}
        adv = str(v.get("advice") or "").strip()
        bits.append(f"{k}：{adv}" if adv else f"{k}：未检出")
    res = {"gate": "EXPECTED_LINEAGE", "level": "WARN",
           "detail": f"人工声明的期望谱系 {len(bad)}/{n} 项未通过：" + "；".join(bits),
           "n_requested": n, "n_missing": len(bad), "items": packed}
    if any(statuses[k] == "markers_diluted" for k in bad):
        res["suggest"] = "raise_resolution"
    return res


def design_confounding_gate(out: Path) -> dict | None:
    """分组与批次/样本是否完全混杂（integration_summary.json 的 design_check）。

    两样本 1 对 1（实测 d4_confounded_2：KO 1 样本 vs HET 1 样本）时整合本身
    能跑、簇混合正常，但分组效应与个体/批次效应完全重合，不能据此下组间
    结论。单样本/未登记分组时没有 design_check，返回 None 不误报。
    """
    p = Path(out).resolve().parent / "integration" / "integration_summary.json"
    if not p.is_file():
        return None
    try:
        s = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    dc = s.get("design_check")
    if not isinstance(dc, dict):
        return None
    detail = str(dc.get("detail") or "").strip()
    nb = {str(k): int(v) for k, v in (dc.get("n_batches_per_group") or {}).items()}
    if dc.get("confounded"):
        return {"gate": "DESIGN_CONFOUNDING", "level": "WARN",
                "detail": (f"分组与批次/样本完全混杂：{detail}；组间差异无法与批次/个体效应"
                           f"分开，请为每组增加独立样本（≥2，建议 ≥3）并让批次在组间交叉后重跑，"
                           f"或只做描述性构成比较、不要据此下组间差异结论"),
                "confounded": True, "n_batches_per_group": nb,
                "group_batch_disjoint": bool(dc.get("group_batch_disjoint"))}
    return {"gate": "DESIGN_CONFOUNDING", "level": "PASS",
            "detail": f"分组与批次可区分（{detail}）",
            "confounded": False, "n_batches_per_group": nb,
            "group_batch_disjoint": bool(dc.get("group_batch_disjoint"))}


def adjudication_conflict_gate(out: Path) -> dict | None:
    """marker 与参考转移给出不同谱系（冲突簇）时进入总判定。

    实测 6K 皮层 n_hvg=4000：簇 0（765 细胞，12.8%）marker 判 Epithelial
    （margin 0.41，偏低）而参考转移判 Oligodendrocyte（share 0.94），裁决保留
    marker 标签并标 tier=conflict——但总判定此前仍为 REPORTABLE、没有任何
    提示。冲突簇的最终标签只是「按规则保留 marker」，读者必须知道它两法
    不一致、需要人工复核，不能直接写进结论。
    无冲突簇时返回 None（不改变干净运行的总判定）。
    """
    p = Path(out).resolve().parent / "adjudicate" / "adjudication.csv"
    if not p.is_file():
        return None
    try:
        df = pd.read_csv(p, dtype={"leiden": str})
    except (OSError, ValueError):
        return None
    if "tier" not in df.columns or "n" not in df.columns:
        return None
    conf = df[df["tier"].astype(str) == "conflict"]
    if not len(conf):
        return None
    total = int(pd.to_numeric(df["n"], errors="coerce").fillna(0).sum()) or 1
    n_cells = int(pd.to_numeric(conf["n"], errors="coerce").fillna(0).sum())
    share = n_cells / total
    rows = []
    for _, r in conf.sort_values("n", ascending=False).head(8).iterrows():
        rows.append({
            "leiden": str(r.get("leiden")),
            "n": int(float(r.get("n") or 0)),
            "marker": str(r.get("marker_label") or ""),
            "marker_margin": round(float(r.get("marker_margin") or 0), 2),
            "transfer": str(r.get("transfer_label") or ""),
            "transfer_share": round(float(r.get("transfer_share") or 0), 2),
            "final": str(r.get("final") or ""),
        })
    ex = "；".join(
        f"簇 {r['leiden']}（{r['n']} 个细胞）marker={r['marker']}（margin {r['marker_margin']:.2f}）"
        f" vs 参考转移={r['transfer']}（share {r['transfer_share']:.2f}）"
        for r in rows[:3])
    return {
        "gate": "ADJUDICATION_CONFLICT", "level": "WARN",
        "detail": (f"{len(conf)} 个冲突簇（{n_cells:,} 个细胞，占 {share * 100:.1f}%）：{ex}。"
                   f"两法不一致时最终标签只是按规则保留 marker，需人工复核，"
                   f"不要直接据此下结论；可检查聚类分辨率、panel 是否覆盖该谱系 marker "
                   f"或参考图谱是否匹配"),
        "n_conflict_clusters": int(len(conf)),
        "n_conflict_cells": int(n_cells),
        "share": round(float(share), 4),
        "clusters": rows,
    }


def adjudication_depth_gate(out: Path, depth_ratio: float = 0.5) -> dict | None:
    """低深度簇上「强 marker 覆盖参考转移」的告警。

    来历（2026-12-17 6K 全量分辨率扰动 r=2.0）：过聚类把一批低深度细胞堆成簇 1
    （8,430 细胞，中位 nCount 215 = 整体 607 的 35%），其 top marker 是 GFAP/MBP，
    厂商标签多为 unknown/microglia/oligo，参考转移判 Oligo_4（share 0.75）；但
    marker 边距 0.68 ≥ strong_margin 0.5，按「强证据优先」覆盖转移、tier=high，
    `ADJUDICATION_CONFLICT` 不触发 → 总判定仍 REPORTABLE。

    规则要窄：只在「marker 最终标签与参考转移 coarse 不一致」且「该簇中位 counts
    低于整体中位 depth_ratio（默认 0.5）」时才告警。正常深度下 marker 覆盖转移
    （6K r1.5 簇 7/15：中位 679/1672 vs 整体 607）是常见且合理的，不应当告警。
    无候选簇或读不到 annot 对象时返回 None。
    """
    base = Path(out).resolve().parent
    p = base / "adjudicate" / "adjudication.csv"
    t = base / "transfer" / "labeltransfer_by_cluster.csv"
    if not (p.is_file() and t.is_file()):
        return None
    try:
        df = pd.read_csv(p, dtype={"leiden": str})
        tr = pd.read_csv(t, dtype={"leiden": str})
    except (OSError, ValueError):
        return None
    if not {"leiden", "n", "final"}.issubset(df.columns) \
            or not {"leiden", "coarse", "share"}.issubset(tr.columns):
        return None
    m = df.merge(tr[["leiden", "coarse", "share"]], on="leiden", how="left")
    fin = m["final"].astype(str)
    coarse = m["coarse"].fillna("").astype(str)
    share = pd.to_numeric(m["share"], errors="coerce").fillna(0.0)
    cand = m[(fin != "") & (fin != "Unresolved") & (coarse != "")
             & (coarse != "Other") & (fin != coarse) & (share >= 0.5)].copy()
    if not len(cand):
        return None
    h5 = base / "annot" / "adata_annotated.h5ad"
    if not h5.is_file():
        h5 = base / "p1" / "adata_p1.h5ad"
    if not h5.is_file():
        return None
    try:
        import anndata as ad
        a = ad.read_h5ad(h5, backed="r")
        col = next((c for c in ("nCount_RNA", "total_counts", "n_counts")
                    if c in a.obs.columns), "")
        if not col or "leiden" not in a.obs.columns:
            a.file.close()
            return None
        obs = a.obs[["leiden", col]].copy()
        a.file.close()
    except Exception:  # noqa: BLE001 - 读不到对象就不产生这条闸门
        return None
    obs["leiden"] = obs["leiden"].astype(str)
    cnt = pd.to_numeric(obs[col], errors="coerce")
    g_med = float(cnt.median())
    if not np.isfinite(g_med) or g_med <= 0:
        return None
    c_med = cnt.groupby(obs["leiden"].to_numpy()).median()
    cand["cluster_median_counts"] = [float(c_med.get(x, np.nan)) for x in cand["leiden"]]
    low = cand[cand["cluster_median_counts"] < depth_ratio * g_med]
    if not len(low):
        return None
    total = int(pd.to_numeric(df["n"], errors="coerce").fillna(0).sum()) or 1
    n_cells = int(pd.to_numeric(low["n"], errors="coerce").fillna(0).sum())
    rows = []
    for _, r in low.sort_values("n", ascending=False).head(8).iterrows():
        cm = float(r["cluster_median_counts"])
        rows.append({
            "leiden": str(r["leiden"]),
            "n": int(float(r.get("n") or 0)),
            "marker": str(r.get("marker_label") or ""),
            "marker_margin": round(float(r.get("marker_margin") or 0), 2),
            "transfer": str(r.get("transfer_label") or ""),
            "coarse": str(r.get("coarse") or ""),
            "transfer_share": round(float(r.get("share") or 0), 2),
            "cluster_median_counts": round(cm, 1),
            "depth_ratio": round(cm / g_med, 2),
        })
    ex = "；".join(
        f"簇 {r['leiden']}（{r['n']} 细胞，中位 counts {r['cluster_median_counts']:.0f}"
        f"= 整体 {g_med:.0f} 的 {r['depth_ratio'] * 100:.0f}%；marker={r['marker']}"
        f"（margin {r['marker_margin']:.2f}） vs 参考转移 {r['coarse']}"
        f"（share {r['transfer_share']:.2f}））"
        for r in rows[:3])
    return {
        "gate": "LOW_DEPTH_OVERRIDE", "level": "WARN",
        "detail": (f"{len(low)} 个簇测序深度明显偏低（中位 counts < 整体中位 {g_med:.0f} 的 "
                   f"{depth_ratio * 100:.0f}%），却由 marker 强证据覆盖了参考转移：{ex}。"
                   f"低深度簇的 marker 得分易受环境 RNA/低质量细胞影响，需复核该簇"
                   f"（可提高 qc.min_counts 或 cluster.resolution 后重跑，或人工核对）；"
                   f"若确认，不要把它当高置信主结论"),
        "n_clusters": int(len(low)),
        "n_cells": int(n_cells),
        "share": round(float(n_cells / total), 4),
        "global_median_counts": round(g_med, 1),
        "depth_ratio_threshold": float(depth_ratio),
        "clusters": rows,
    }


def negative_control_diagnostic(adata, total, neg, qc_sum, diff: bool) -> tuple[dict | None, dict]:
    """负对照闸门：指标 + 空间形态 + 质控后后果。

    指标定义（原来只写「占比」，读者会当成百分比）：
        r(fov) = 该 FOV 负对照探针计数 / 该 FOV 基因计数
    判据：r > max(3 x 全片中位, 5%)。3x 中位抓相对异常，5% 的绝对下限防止
    干净切片上把 3% 当成异常（那时 3x 中位可能只有 1%）。
    """
    fov = adata.obs["fov"].astype(str).to_numpy()
    g = pd.DataFrame({"fov": fov, "neg": neg, "gene": total}).groupby("fov").agg(
        cells=("gene", "size"), neg=("neg", "sum"), gene=("gene", "sum"))
    g["r"] = g["neg"] / g["gene"].clip(lower=1)
    med = float(g["r"].median())
    # 3x 中位只能抓「相对」异常：全片都高时中位被一起抬高，3 倍更高，永远不触发。
    # 所以先看绝对水平——中位就超过 10% 说明背景占掉了大部分测序量，属全片问题。
    global_bg = med >= 0.10
    thr = 0.10 if global_bg else max(3.0 * med, 0.05)
    g["flagged"] = g["r"] > thr
    n_flag = int(g["flagged"].sum())
    share = n_flag / max(len(g), 1)
    flagged = set(g.index[g["flagged"]])
    grid = _fov_grid(adata)
    comp = _components(grid, flagged)
    contig, base = comp["adjacency"], comp["adjacency_baseline"]

    detail: dict = {
        "metric": "负对照探针计数 / 基因计数",
        "n_fov": int(len(g)), "n_flagged": n_flag, "share_flagged": round(share, 4),
        "ratio_median": round(med, 4), "ratio_p95": round(float(g["r"].quantile(.95)), 4),
        "ratio_max": round(float(g["r"].max()), 4), "threshold": round(thr, 4),
        "contiguity": round(contig, 3), "contiguity_baseline": round(base, 3),
        "n_components": comp["n_components"],
        "components_baseline": comp["components_baseline"],
        "largest_component_share": comp["largest_share"],
        "flagged_fovs": sorted(flagged, key=lambda x: int(x) if x.isdigit() else 0),
    }
    if global_bg:
        detail["pattern"] = "global"
    elif flagged and not grid.empty:
        sub = grid.loc[[f for f in flagged if f in grid.index]]
        detail["region"] = {
            "x_pct": [round(float(sub["rel_x"].min()) * 100), round(float(sub["rel_x"].max()) * 100)],
            "y_pct": [round(float(sub["rel_y"].min()) * 100), round(float(sub["rel_y"].max()) * 100)],
        }
        if comp["n_components"] == 1 and n_flag >= 3:
            detail["pattern"] = "contiguous"
        else:
            detail["pattern"] = "scattered"
    else:
        detail["pattern"] = "none"

    # 质控后后果：用 qc_summary 的阈值在原始矩阵上复算，复算数与申报数对上才算「精确」
    th = (qc_sum or {}).get("thresholds") or {}
    kept_decl = (qc_sum or {}).get("n_cells_kept")
    if th and kept_decl:
        gene_n = np.asarray((adata.X > 0).sum(axis=1)).ravel()
        pct = 100.0 * neg / np.maximum(total, 1)
        keep = ((total >= float(th.get("min_counts", 0)))
                & (gene_n >= float(th.get("min_genes", 0)))
                & (pct <= float(th.get("max_pct_ctrl", 100))))
        exact = abs(int(keep.sum()) - int(kept_decl)) <= max(5, 0.005 * adata.n_obs)
        kept = pd.Series(keep).groupby(fov).sum().reindex(g.index).fillna(0)
        g["kept"] = kept.astype(int)
        g["kept_share"] = g["kept"] / g["cells"].clip(lower=1)
        tot_kept = int(g["kept"].sum())
        detail["qc"] = {
            "exact": bool(exact), "n_cells_kept": tot_kept,
            "n_cells_declared": int(kept_decl),
            "flagged_retention": round(float(g.loc[g["flagged"], "kept_share"].median()), 4)
            if n_flag else None,
            "other_retention": round(float(g.loc[~g["flagged"], "kept_share"].median()), 4),
            "flagged_kept_cells": int(g.loc[g["flagged"], "kept"].sum()),
            "flagged_kept_share": round(float(g.loc[g["flagged"], "kept"].sum() / max(tot_kept, 1)), 4),
            # 全片保留率：全片偏高时「其余 FOV」可能只剩两三个，那个中位数不可靠
            "overall_retention": round(float(tot_kept / max(int(g["cells"].sum()), 1)), 4),
            # 整合模式的 qc summary 里 n_cells_kept 是跨样本合计，与主样本矩阵天然对不上；
            # 阈值相同，所以逐 FOV 复算仍成立，只是不能说「与申报数完全一致」。
            "note": ("按阈值在原始矩阵上复算，与 qc summary 申报数一致" if exact else
                     "按阈值在原始矩阵上复算；qc summary 的申报细胞数为跨样本合计，未逐一对齐"),
        }
        detail["_frame"] = g

    detail.setdefault("_frame", g)

    if n_flag == 0:
        gate = {"gate": "NEGATIVE_CONTROL", "level": "PASS",
                "detail": f"负对照/基因计数比值中位 {med:.4f}、最高 {g['r'].max():.4f}，"
                          f"未超过阈值 {thr:.4f}"}
        return gate, detail

    qc = detail.get("qc") or {}
    pat = detail.get("pattern")
    reg = detail.get("region") or {}
    x0, x1 = (reg.get("x_pct") or [0, 0])
    y0, y1 = (reg.get("y_pct") or [0, 0])
    bits: list[str] = []
    if pat == "global":
        bits.append(f"负对照/基因计数比值全片偏高（中位 {med:.3f}，"
                    f"{share * 100:.1f}% 的 FOV 超过阈值 {thr:.3f}）——"
                    f"这是全片信噪比不足，不是某一处脏区，位置信息对判读没有帮助")
        if qc and qc.get("overall_retention") is not None:
            bits.append(f"质控后全片保留 {qc['overall_retention'] * 100:.1f}%")
            if qc["overall_retention"] < 0.10:
                bits.append("可用细胞过少，本样本的定量与空间结论都应降级，建议重做或补样本")
    elif pat == "contiguous":
        bits.append(f"负对照/基因计数比值 {n_flag}/{len(g)} 个 FOV（{share * 100:.1f}%）"
                    f"超过阈值 {thr:.3f}（中位 {med:.3f}，最高 {detail['ratio_max']:.3f}），"
                    f"且全部连成一块（位于 X {x0}–{x1}% / Y {y0}–{y1}% 一带；"
                    f"随机抽同样多的 FOV 通常碎成 {comp['components_baseline']:.0f} 块）——"
                    f"这是区域性化学/组织问题，不是随机波动")
    elif pat == "scattered":
        bits.append(f"负对照/基因计数比值 {n_flag}/{len(g)} 个 FOV（{share * 100:.1f}%）"
                    f"超过阈值 {thr:.3f}（中位 {med:.3f}，最高 {detail['ratio_max']:.3f}），"
                    f"但分布零散（{comp['n_components']} 块，随机抽样通常 "
                    f"{comp['components_baseline']:.0f} 块）——更像随机波动或个别 FOV 对焦问题")
    else:
        bits.append(f"负对照/基因计数比值 {n_flag}/{len(g)} 个 FOV（{share * 100:.1f}%）"
                    f"超过阈值 {thr:.3f}（中位 {med:.3f}，最高 {detail['ratio_max']:.3f}）")
    if qc and pat in ("contiguous", "scattered"):
        bits.append(f"该区域质控后中位保留 {qc['flagged_retention'] * 100:.1f}%"
                    f"（其余 {qc['other_retention'] * 100:.1f}%），"
                    f"只贡献 {qc['flagged_kept_share'] * 100:.1f}% 的有效细胞")
        if qc["flagged_kept_share"] < 0.10:
            bits.append("构成描述可继续使用，但空间类分析在该区域存在空洞，需标注覆盖不均")
        else:
            bits.append("该区域仍有可观细胞进入下游，其背景偏高会影响定量与空间解释，需标注")
    # 少数几个零星 FOV 偏高（<10% 且非连片）多数是随机波动：全片 80 个 FOV 时
    # 单看 3x 中位必然有 1-2 个「显著」，把它们升级成警告等于让闸门变噪声源。
    actionable = (share >= 0.10) or (pat in ("contiguous", "global") and n_flag >= 3)
    if not actionable:
        bits.insert(0, "未达处置阈值（<10% 且不连片）")
    gate = {"gate": "NEGATIVE_CONTROL",
            "level": "BLOCK" if (diff and actionable) else ("WARN" if actionable else "PASS"),
            "detail": "；".join(bits)}
    detail["actionable"] = bool(actionable)
    return gate, detail


def _neg_map_figure(out: Path, detail: dict) -> str | None:
    """FOV 网格图：颜色 = 负对照/基因计数比值，黑框 = 超阈值，右图给保留率。"""
    g = detail.get("_frame")
    if g is None or len(g) == 0:
        return None
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.ticker import FuncFormatter

    from plotstyle import save as _save, setup as _setup
    from plotstyle import BAD as _BAD, OK as _OK, WARN as _WARN
    _setup()
    plt.rcParams["font.family"] = "DejaVu Sans"

    # 重新摆网格（detail 里不带坐标，按 FOV 号蛇形排不靠谱，所以用外部传入）
    grid = detail.get("_grid")
    if grid is None:
        return None
    rows, cols = int(grid["n_row"].max()), int(grid["n_col"].max())
    mat = np.full((rows + 1, cols + 1), np.nan)
    flag = np.zeros_like(mat, dtype=bool)
    kept = np.full_like(mat, np.nan)
    for f, r, c in zip(grid.index, grid["row"], grid["col"]):
        if f not in g.index:
            continue
        mat[int(r), int(c)] = float(g.loc[f, "r"])
        flag[int(r), int(c)] = bool(g.loc[f, "flagged"])
        if "kept_share" in g.columns:
            kept[int(r), int(c)] = float(g.loc[f, "kept_share"])

    has_qc = not np.isnan(kept).all()
    fig, axes = plt.subplots(1, 2 if has_qc else 1, figsize=(11 if has_qc else 5.6, 4.0), dpi=150)
    axes = np.atleast_1d(axes)
    ax = axes[0]
    vmax = np.nanmax(mat)
    im = ax.imshow(mat, cmap="magma", norm=LogNorm(vmin=max(np.nanmin(mat[mat > 0]), 1e-4),
                                                   vmax=max(vmax, 1e-3)))
    for (r, c), f in np.ndenumerate(flag):
        if f:
            ax.add_patch(plt.Rectangle((c - .5, r - .5), 1, 1, fill=False,
                                       edgecolor="#39d353", lw=1.4))
    ax.set_title(f"Negative control / gene counts per FOV\n"
                 f"{detail['n_flagged']}/{detail['n_fov']} above {detail['threshold']:.3f} (green box)",
                 fontsize=8.5)
    ax.set_xlabel("FOV column", fontsize=8)
    ax.set_ylabel("FOV row", fontsize=8)
    ax.tick_params(labelsize=7)
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.02)
    cb.ax.tick_params(labelsize=6.5)
    # LogNorm 的主/次刻度分属两套 formatter，只改 major 仍会冒出「6 x 10^-1」；
    # 直接给一组常规刻度，小字号下也能读。
    vmin_c = max(np.nanmin(mat[mat > 0]), 1e-4)
    ticks = [v for v in (0.02, 0.03, 0.05, 0.08, 0.10, 0.20, 0.30, 0.50, 0.80, 1.0)
             if vmin_c <= v <= max(vmax, 1e-3)]
    if ticks:
        cb.set_ticks(ticks)
        cb.set_ticklabels([f"{v:g}" for v in ticks])
    # LogNorm 还会画次刻度（6 x 10^-1 这类），一并关掉，否则与上面那组交错
    from matplotlib.ticker import NullLocator
    cb.ax.yaxis.set_minor_locator(NullLocator())
    if has_qc:
        ax2 = axes[1]
        im2 = ax2.imshow(kept * 100, cmap="viridis", vmin=0, vmax=100)
        for (r, c), f in np.ndenumerate(flag):
            if f:
                ax2.add_patch(plt.Rectangle((c - .5, r - .5), 1, 1, fill=False,
                                            edgecolor="#ff4d4d", lw=1.4))
        ax2.set_title("Cells kept after QC (%)\nred box = same flagged FOVs", fontsize=8.5)
        ax2.set_xlabel("FOV column", fontsize=8)
        ax2.tick_params(labelsize=7)
        cb2 = fig.colorbar(im2, ax=ax2, fraction=0.045, pad=0.02)
        cb2.ax.tick_params(labelsize=6.5)
        cb2.set_ticks([0, 25, 50, 75, 100])
    fig.tight_layout()
    name = "negative_control_map"
    _save(fig, out, name)
    plt.close(fig)
    return f"{name}.png"



def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--stability", default="",
                    help="已有的 stability_long.csv；留空则自动运行稳定性网格")
    ap.add_argument("--purpose", choices=["composition", "differential"],
                    default="composition",
                    help="composition: 描述细胞构成；differential: 分组比较（覆盖率闸门更严）")
    ap.add_argument("--grid-min-counts", default="50,90,130")
    ap.add_argument("--grid-resolutions", default="0.6,0.8,1.0")
    ap.add_argument("--grid-n-pcs", default="30")
    ap.add_argument("--platform", default="",
                    help="平台标识；提供时启用平台内相对异常闸门")
    ap.add_argument("--baselines", default="",
                    help="平台基线 JSON；默认取 code/platform_baselines.json")
    ap.add_argument("--out", default="runs/evaluator")
    ap.add_argument("--low-cut", type=float, default=5.0)
    ap.add_argument("--high-cut", type=float, default=15.0)
    ap.add_argument("--stability-rule", choices=["v1", "v2"], default="v2",
                    help="稳定性判据：v2=两轴方向性判定（默认，推断轴翻转才降档）；v1=全网格极差判定")
    ap.add_argument("--resolution", type=float, default=0.0,
                    help="本次运行实际使用的 Leiden resolution（v2 推断轴的工作点）")
    ap.add_argument("--min-counts", type=int, default=100)
    ap.add_argument("--qc-summary", default="",
                    help="质控摘要（p1/qc_summary.json 或 integration/qc_summary.json）。"
                         "给了就用它作为深度/负对照的口径来源，与质控章保持一致；"
                         "不给则退回本地按原始细胞计算")
    ap.add_argument("--n-samples", type=int, default=0,
                    help="本次任务的样本数；1 表示单样本，缺少 FOVindexing.csv 不影响构成结论")
    ap.add_argument("--no-stability", action="store_true",
                    help="跳过稳定性网格（整合模式默认关闭：每个组合都要重跑联合聚类）")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    root = Path(args.dir).resolve()

    # ---- 0. 稳定性网格：可复用已有结果，否则一键运行
    if args.no_stability:
        stability_csv = None
        stability_source = "skipped"
        stab = pd.DataFrame(columns=["median", "min", "max", "range"])
    elif args.stability:
        stability_csv = Path(args.stability)
        stability_source = "provided"
    else:
        stability_csv = out / "stability" / "stability_long.csv"
        cmd = [sys.executable, str(Path(__file__).resolve().parent / "cosmx_stability_grid.py"),
               "--dir", str(root), "--out", str(out / "stability"),
               "--min-counts", args.grid_min_counts,
               "--resolutions", args.grid_resolutions,
               "--n-pcs", args.grid_n_pcs]
        env = os.environ.copy()
        env["PYTHONUNBUFFERED"] = "1"
        # 子进程在 Windows 上默认按 GBK 写 stdout，这里按 UTF-8 解码，
        # 不显式指定就会把中文日志读成乱码（甚至解不出来的字节直接报错）。
        env.setdefault("PYTHONUTF8", "1")
        env.setdefault("PYTHONIOENCODING", "utf-8")
        print(f"[info] 自动运行稳定性网格: {args.grid_min_counts} × {args.grid_resolutions}")
        r = subprocess.run(cmd, capture_output=True, text=True,
                           encoding="utf-8", errors="replace", env=env, timeout=7200)
        if r.returncode != 0 or not stability_csv.exists():
            print("[error] 网格运行失败:")
            print((r.stderr or "")[-2000:])
            return 3
        print(r.stdout[-1200:])
        stability_source = "computed"

    # ---- 1. 读取 + 闸门
    adata, rep = build_anndata(root)
    conv = rep["convention"]
    cov = rep["sample_coverage"]

    expr_p = find_expr_file(root)
    if expr_p is None:
        raise SystemExit(f"{root} 里找不到 exprMat_file.csv")
    expr_cols = pd.read_csv(expr_p, nrows=0).columns
    id_cols = [c for c in ("fov", "FOV", "cell_ID", "cell_id", "cell", "Cell") if c in expr_cols]
    meta_p = find_one(root, "metadata_file.csv")
    meta_cols = pd.read_csv(meta_p, nrows=0).columns
    schema = {
        "exprMat_n_id_columns": len(id_cols),
        "exprMat_id_columns": id_cols,
        "metadata_has_nCount_RNA": "nCount_RNA" in meta_cols,
        "fov_positions_style": ("pixel" if "coordinate_convention" in rep and
                                "slope_x_median" in conv else "other"),
    }

    gates = []
    diff = args.purpose == "differential"
    # 单样本任务没有分组比较，FOVindexing 缺失/不完整不影响构成结论：此时还按
    # UNKNOWN 或 WARN 报会把每个单样本任务都压成「有保留」，让判定失去区分度
    # （实测 6K/WTx 两个单样本 pilot 本来只差这一条，结果和低分辨率坏结果同为
    # WITH_CAVEATS，读者看不出哪份可信）。
    single_sample = bool(args.n_samples == 1) and not diff
    if single_sample and not cov.get("available"):
        gates.append({"gate": "SAMPLE_COVERAGE", "level": "PASS",
                      "detail": "单样本任务（无分组比较）：缺少 FOVindexing.csv 不影响构成结论"})
    elif cov.get("available") and cov.get("warning"):
        gates.append({"gate": "SAMPLE_COVERAGE",
                      "level": "BLOCK" if diff else "WARN",
                      "detail": cov["note"] + ("；分组比较要求覆盖率≥90%" if diff else
                                              "；构成描述可保留但需标注")})
    elif not cov.get("available"):
        gates.append({"gate": "SAMPLE_COVERAGE",
                      "level": "BLOCK" if diff else "UNKNOWN",
                      "detail": cov.get("note", "无索引表") +
                                ("；分组比较必须有样本标注" if diff else "")})
    else:
        gates.append({"gate": "SAMPLE_COVERAGE", "level": "PASS",
                      "detail": f"覆盖率 {cov['coverage']*100:.1f}%"})
    if conv.get("y_mirrored") is None:
        gates.append({"gate": "COORDINATES", "level": "WARN",
                      "detail": "无法判定坐标符号"})
    else:
        gates.append({"gate": "COORDINATES", "level": "PASS",
                      "detail": f"符号 x={conv['sign_x']:+d}, y={conv['sign_y']:+d}"
                                f"（{'镜像' if conv['y_mirrored'] else '不镜像'}）"})
    if not schema["metadata_has_nCount_RNA"]:
        gates.append({"gate": "SCHEMA_COUNTS", "level": "WARN",
                      "detail": "metadata 无 nCount_RNA，已从 exprMat 计算"})
    else:
        gates.append({"gate": "SCHEMA_COUNTS", "level": "PASS", "detail": ""})

    # ---- 2. FOV 级质控
    total = np.asarray(adata.X.sum(axis=1)).ravel()
    fov = pd.DataFrame({"fov": adata.obs["fov"].values, "total": total})
    fq = fov.groupby("fov")["total"].median()
    low_frac = float((total < args.min_counts).mean())
    depth = {"median_counts": float(np.median(total)),
             "median_counts_local": float(np.median(total)),
             "fov_median_counts_p10": float(fq.quantile(0.1)),
             "fov_median_counts_p90": float(fq.quantile(0.9)),
             "frac_cells_below_min": low_frac,
             "population": "raw_all_cells", "source": "local"}
    # 口径统一：质控章报的是「质控后、按样本加权」的中位数，而这里默认算的是
    # 主样本**原始**细胞。两个数并排放会互相打脸（例如质控章 52、诊断章 65）。
    # 给了 qc_summary 就用同一份口径，并保留本地值作对照。
    qc_sum: dict = {}
    if args.qc_summary:
        try:
            qc_sum = json.loads(Path(args.qc_summary).read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            print(f"[warn] 读不到 qc summary（{args.qc_summary}）：{exc}", flush=True)
    if qc_sum:
        med_qc = qc_sum.get("median_counts_raw", qc_sum.get("median_counts"))
        if med_qc is not None:
            depth["median_counts"] = float(med_qc)
        depth["source"] = Path(args.qc_summary).name
        depth["qc_n_cells_kept"] = qc_sum.get("n_cells_kept")
        depth["qc_n_cells_raw"] = qc_sum.get("n_cells_raw")
        depth["median_pct_ctrl"] = qc_sum.get("median_pct_ctrl")
        per = qc_sum.get("per_sample") or []
        if per:
            depth["per_sample_median_counts"] = {
                str(s.get("sample")): s.get("median_counts") for s in per}
            low_samples = [str(s.get("sample")) for s in per
                           if float(s.get("median_counts") or 0) < args.min_counts]
            if low_samples:
                depth["low_depth_samples"] = low_samples
    med = float(depth["median_counts"])
    if med < args.min_counts:
        extra = ""
        if depth.get("low_depth_samples"):
            extra = f"；偏低样本：{'、'.join(depth['low_depth_samples'])}"
        gates.append({"gate": "DEPTH", "level": "WARN",
                      "detail": f"中位 counts {med:.0f} < {args.min_counts}，"
                                f"{low_frac*100:.1f}% 原始细胞低于阈值"
                                f"（口径：{depth['source']}）{extra}；"
                                f"可放宽 qc.min_counts 换取细胞数，或改用测序更深的切片"})
    else:
        gates.append({"gate": "DEPTH", "level": "PASS",
                      "detail": f"中位 counts {med:.0f} ≥ {args.min_counts}"
                                f"（口径：{depth['source']}）"})

    # ---- 2b. 背景与分割一致性闸门
    neg = adata.obs["n_ctrl"].to_numpy(float) if "n_ctrl" in adata.obs else np.zeros(adata.n_obs)
    # 负对照不再只报一个百分比：指标定义、空间是否连片、质控后还剩多少，三件事一起看。
    neg_gate, neg_detail = negative_control_diagnostic(adata, total, neg, qc_sum, diff)
    neg_med = float(neg_detail["ratio_median"])
    neg_max = float(neg_detail["ratio_max"])
    neg_frac = float(neg_detail["share_flagged"])
    if neg_gate:
        gates.append(neg_gate)

    meta_full = pd.read_csv(meta_p, low_memory=False)
    cid = "cell_ID" if "cell_ID" in meta_full.columns else "cell_id"
    mkey = meta_full["fov"].astype(str) + "_" + meta_full[cid].astype(str)
    akey = adata.obs["fov"].astype(str) + "_" + adata.obs["cell_ID"].astype(str)
    area = pd.Series(pd.to_numeric(meta_full["Area"], errors="coerce").to_numpy(),
                     index=mkey.to_numpy()).reindex(akey.to_numpy()).to_numpy(float)
    if np.isfinite(area).all() and "Area" in meta_full.columns:
        ar = pd.DataFrame({"fov": adata.obs["fov"].to_numpy(),
                           "area": area, "cnt": np.maximum(total, 1)}).groupby("fov").sum()
        ratio = ar["area"] / ar["cnt"]
        r_med, r_max = float(ratio.median()), float(ratio.max())
        r_frac = float((ratio > 2 * max(r_med, 1e-6)).mean())
        if r_frac > 0.16:
            gates.append({"gate": "AREA_CONSISTENCY", "level": "BLOCK" if diff else "WARN",
                          "detail": f"Area/counts 异常 FOV 占比 {r_frac*100:.1f}%（中位 {r_med:.0f}，最高 {r_max:.0f}）",
                          "frac_abnormal": round(float(r_frac), 4),
                          "ratio_median": round(float(r_med), 2),
                          "ratio_max": round(float(r_max), 2),
                          "n_fov": int(len(ratio))})

    # marker 歧义：两个谱系标记同时偏高，提示串扰/双细胞
    from cosmx_annotate import LINEAGES
    lookup = {str(g).upper(): g for g in adata.var_names}
    S = np.zeros((adata.n_obs, len(LINEAGES)), dtype=float)
    names = list(LINEAGES)
    for j, (ct, genes) in enumerate(LINEAGES.items()):
        idx = [adata.var_names.get_loc(lookup[g.upper()]) for g in genes if g.upper() in lookup]
        if idx:
            S[:, j] = np.asarray(adata.X[:, idx].sum(axis=1)).ravel()
    Z = (S - S.mean(0)) / (S.std(0) + 1e-9)
    top2 = np.sort(Z, axis=1)[:, -2:]
    amb = ((top2[:, 0] > 1.0) & (top2[:, 1] > 1.0)).astype(float)
    af = pd.DataFrame({"fov": adata.obs["fov"].to_numpy(), "amb": amb}).groupby("fov")["amb"].mean()
    a_med, a_max = float(af.median()), float(af.max())
    a_frac = float((af > 2 * max(a_med, 1e-6)).mean())
    if a_frac > 0.15 and a_max > 0.08:
        gates.append({"gate": "MARKER_AMBIGUITY", "level": "BLOCK" if diff else "WARN",
                      "detail": f"双谱系歧义异常 FOV 占比 {a_frac*100:.1f}%（中位 {a_med:.3f}，最高 {a_max:.3f}）",
                      "frac_abnormal": round(float(a_frac), 4),
                      "amb_median": round(float(a_med), 4),
                      "amb_max": round(float(a_max), 4),
                      "n_fov": int(len(af))})

    mixed_gate = mixed_lineage_gate(out, diff=diff)
    if mixed_gate:
        gates.append(mixed_gate)
    rt_gate = reference_transfer_gate(out)
    if rt_gate:
        gates.append(rt_gate)
    ex_gate = expected_lineage_gate(out)
    if ex_gate:
        gates.append(ex_gate)
    dc_gate = design_confounding_gate(out)
    if dc_gate:
        gates.append(dc_gate)
    ac_gate = adjudication_conflict_gate(out)
    if ac_gate:
        gates.append(ac_gate)
    ld_gate = adjudication_depth_gate(out)
    if ld_gate:
        gates.append(ld_gate)

    # ---- 2c. 平台内相对异常（双层判定的第二层）
    if args.platform:
        bp = Path(args.baselines) if args.baselines else \
            Path(__file__).resolve().parent / "platform_baselines.json"
        bases = json.loads(bp.read_text(encoding="utf-8"))
        b = bases.get(args.platform)
        if b and b.get("n_samples", 0) < 5:
            gates.append({"gate": "PLATFORM_RELATIVE", "level": "PASS",
                          "detail": f"基线仅 {b.get('n_samples', 0)} 个样本（<5），不做相对判定",
                          "platform": args.platform,
                          "n_baseline_samples": b.get("n_samples", 0)})
        elif b:
            rel, rel_items = [], []
            for key, val, base in [("neg", neg_frac, b.get("neg_frac", 0)),
                                   ("area", r_frac, b.get("area_frac", 0)),
                                   ("amb", a_frac, b.get("amb_frac", 0))]:
                if base and base > 0 and val > 1.5 * base:
                    rel.append(f"{key} {val:.3f} vs 基线 {base:.3f} ({val/base:.1f}×)")
                    rel_items.append({"metric": key, "value": round(float(val), 4),
                                      "baseline": round(float(base), 4),
                                      "ratio": round(float(val) / float(base), 2)})
            gates.append({"gate": "PLATFORM_RELATIVE",
                          "level": "BLOCK" if diff and rel else ("WARN" if rel else "PASS"),
                          "detail": "; ".join(rel) if rel else "未超过平台基线 1.5×",
                          "platform": args.platform, "n_baseline_samples": b.get("n_samples", 0),
                          "items": rel_items})

    # ---- 3. 稳定性判定
    stab_v2: dict | None = None
    if not args.no_stability:
        stab = summarize_stability(stability_csv)
    stab["verdict"] = [classify(k, r, args.low_cut, args.high_cut)
                       for k, r in stab.iterrows()]
    major = stab[stab["median"] >= 5.0]
    n_unstable = int((major["verdict"] == "UNSTABLE").sum())
    n_sensitive = int((major["verdict"] == "SENSITIVE").sum())
    n_assayable = int((major["verdict"] != "NOT_ASSAYABLE").sum())

    if stability_source == "skipped":
        gates.append({"gate": "STABILITY", "level": "SKIP",
                      "detail": "本次未运行稳定性网格（整合模式默认关闭，可在参数里打开）"})
    elif args.stability_rule == "v2":
        # 两轴方向性判定：规则先写定（STABILITY_CRITERION_V2.md）再算
        stab_v2 = summarize_stability_v2(
            pd.read_csv(stability_csv), op_mc=args.min_counts,
            op_res=(args.resolution or None),
            low_cut=args.low_cut, high_cut=args.high_cut,
            expected=_expected_names(out))
        rows_v2 = stab_v2.pop("rows", None)
        if rows_v2:
            stab = pd.DataFrame(rows_v2).set_index("lineage")
        n_unstable = int(stab_v2["n_unstable"])
        n_sensitive = int(stab_v2["n_sensitive"])
        n_assayable = int(len(stab_v2.get("majors") or []))

    # ---- 4. 总判定
    blocks = [g for g in gates if g["level"] == "BLOCK"]
    if blocks or n_unstable > 0:
        overall = "NOT_REPORTABLE"
    elif n_sensitive > 0 or any(g["level"] in ("WARN", "UNKNOWN") for g in gates):
        overall = "WITH_CAVEATS"
    else:
        overall = "REPORTABLE"

    reasons = [f"{g['gate']}: {g['detail']}" for g in gates
               if g["level"] in ("BLOCK", "WARN", "UNKNOWN") and g["detail"]]
    if stab_v2 is not None:
        _lvl = stab_v2.get("level")
        if _lvl == "UNSTABLE":
            reasons.append("STABILITY_V2: 推断轴上出现谱系出现/消失（结构性翻转，不稳定），详见稳定性章事件表")
        elif _lvl == "SENSITIVE":
            reasons.append("STABILITY_V2: 推断轴上存在结构性翻转（存在性/排序/注释退化），详见稳定性章事件表")
        elif _lvl == "NOT_ASSESSABLE":
            reasons.append("STABILITY_V2: 推断轴参数点不足，未评估")
        if stab_v2.get("center_missing"):
            reasons.append("STABILITY_V2: 参数网格未包含工作点，按最接近的切片评估")
    else:
        if n_unstable:
            reasons.append(f"不稳定谱系 {n_unstable}/{n_assayable}: "
                           + ", ".join(major[major.verdict == "UNSTABLE"].index))
        if n_sensitive:
            reasons.append(f"敏感谱系 {n_sensitive}/{n_assayable}: "
                           + ", ".join(major[major.verdict == "SENSITIVE"].index))

    report = {
        "dataset": str(root),
        "purpose": args.purpose,
        "stability_source": stability_source,
        "stability_csv": str(stability_csv) if stability_csv else "",
        "n_cells": int(adata.n_obs),
        "n_fov": int(adata.obs["fov"].nunique()),
        "coordinate_convention": conv,
        "sample_coverage": cov,
        "schema": schema,
        "depth": depth,
        "population": {
            "n_cells_evaluated": int(adata.n_obs),
            "n_cells_kept": qc_sum.get("n_cells_kept"),
            "qc_summary": str(args.qc_summary or ""),
            "note": ("原始细胞（未过滤）上的闸门；细胞数口径见质控章" if not qc_sum
                     else "深度取自 qc summary，与质控章同一口径"),
        },
        "negative_control": {k: v for k, v in neg_detail.items()
                             if not k.startswith("_")},
        "gates": gates,
        "stability": stab.round(3).reset_index().to_dict(orient="records"),
        "stability_rule": args.stability_rule,
        "stability_v2": stab_v2,
        "overall_verdict": overall,
        "reasons": reasons,
        "thresholds": {"low_cut_pp": args.low_cut, "high_cut_pp": args.high_cut,
                       "min_counts": args.min_counts},
    }
    with open(out / "evaluation.json", "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)

    try:
        neg_detail["_grid"] = _fov_grid(adata)
        nm = _neg_map_figure(out, neg_detail)
        if nm:
            report["figures"] = [nm]
    except Exception as exc:  # noqa: BLE001 - 画图失败不该让判定作废
        print(f"[warn] negative-control map skipped: {exc}")

    try:
        fig_name = _gate_figure(out, report)
        report.setdefault("figures", []).insert(0, fig_name)
        with open(out / "evaluation.json", "w", encoding="utf-8") as f:
            json.dump(report, f, ensure_ascii=False, indent=2)
    except Exception as exc:  # noqa: BLE001 - 画图失败不该让判定结果作废
        print(f"[warn] gate figure skipped: {exc}")

    lines = [f"# 自动评估：{root.name}",
             f"分析目的：{args.purpose}　稳定性来源：{stability_source}", "",
             f"**总判定：{overall}**", ""]
    for r in reasons:
        lines.append(f"- {r}")
    lines += ["", "## 闸门", ""]
    for g in gates:
        lines.append(f"- `{g['gate']}` **{g['level']}** {g['detail']}")
    nc = report.get("negative_control") or {}
    if nc:
        pat_label = {"contiguous": "连片（区域性）", "scattered": "零散",
                     "global": "全片偏高", "none": "未超阈值"}.get(
                         str(nc.get("pattern")), str(nc.get("pattern")))
        qc = nc.get("qc") or {}
        lines += ["", "## 负对照背景", "",
                  f"指标：{nc.get('metric', '')}，逐 FOV 汇总（不是细胞比例，"
                  ">1 表示对照计数已超过基因计数）。判据：局部异常取 "
                  f"{nc.get('threshold')}；全片异常取中位数 ≥ 10%。", "",
                  "| 项 | 值 |", "|---|---|",
                  f"| 超阈值 FOV | {nc.get('n_flagged')}/{nc.get('n_fov')}"
                  f"（{nc.get('share_flagged', 0) * 100:.1f}%） |",
                  f"| 比值 中位 / P95 / 最高 | {nc.get('ratio_median')} / "
                  f"{nc.get('ratio_p95')} / {nc.get('ratio_max')} |",
                  f"| 形态 | {pat_label}"
                  + ("" if nc.get("pattern") == "global" else
                     f"（相邻率 {nc.get('contiguity')}，随机 {nc.get('contiguity_baseline')}；"
                     f"{nc.get('n_components')} 块 vs 随机 {nc.get('components_baseline')} 块）")
                  + " |"]
        if qc.get("overall_retention") is not None:
            lines.append(f"| 全片质控后保留 | {qc['overall_retention'] * 100:.1f}% |")
        if qc.get("flagged_retention") is not None and nc.get("pattern") in (
                "contiguous", "scattered"):
            lines.append(f"| 超阈值 FOV 保留率 | 中位 {qc.get('flagged_retention')}"
                         f"（其余 {qc.get('other_retention')}） |")
            lines.append(f"| 超阈值 FOV 贡献的有效细胞 | "
                         f"{qc.get('flagged_kept_cells')} 个，"
                         f"{qc.get('flagged_kept_share', 0) * 100:.1f}% |")
        if qc.get("note"):
            lines.append(f"| 口径 | {qc['note']} |")
    lines += ["", "## 谱系稳定性", "",
              "| 谱系 | 中位 | 极差 | 判定 |", "|---|---:|---:|---|"]
    for _, r in stab.iterrows():
        lines.append(f"| {r.name} | {r['median']:.1f}% | {r['range']:.1f} pp | {r['verdict']} |")
    if stab_v2:
        op = stab_v2.get("operating_point") or {}
        lines += ["", f"判据：v2（工作点 min_counts={op.get('min_counts', 0):g}、"
                      f"resolution={op.get('resolution', 0):g}；推断轴翻转才降档，"
                      "占比极差只作不确定度带）", ""]
        if stab_v2.get("center_missing"):
            lines.append("- 参数网格未包含工作点：缺 "
                         + "、".join(stab_v2["center_missing"]) + "（已取最近切片评估）")
        if stab_v2.get("events"):
            lines += ["", "| 事件 | 谱系 | 级别 | resolution | 取值 | 工作点 |",
                      "|---|---|---|---:|---:|---:|"]
            for e in stab_v2["events"]:
                lines.append(f"| {e['label']} | {e['lineage']} | {e['severity']} | "
                             f"{e['resolution']} | {e['pct']}% | {e['reference']}% |")
        elif stab_v2.get("level") != "NOT_ASSESSABLE":
            lines.append(f"- 推断轴无结构性翻转；主要谱系占比极差最大 "
                         f"{stab_v2.get('band_max', 0)} pp（仅作不确定度披露）")
        qb = stab_v2.get("qc_band") or {}
        if qb.get("rows"):
            lines += ["", "## QC 阈值敏感性（不参与降档）", ""]
            if qb.get("total_cells"):
                lines.append("各阈值进入分析的细胞数："
                             + "，".join(f"{k}→{v}" for k, v in qb["total_cells"].items()))
            lines += ["", "| 谱系 | 工作点 | min | max | 极差 |", "|---|---:|---:|---:|---:|"]
            for r in qb["rows"][:10]:
                lines.append(f"| {r['lineage']} | {r['at_op']}% | {r['min']}% | "
                             f"{r['max']}% | {r['range']} pp |")
    (out / "evaluation.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"===== {root.name} =====")
    print(f"总判定: {overall}")
    for r in reasons:
        print("  -", r)
    print(stab.round(2).to_string())
    print(f"[done] {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
