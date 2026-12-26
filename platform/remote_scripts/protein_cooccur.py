#!/usr/bin/env python3
"""表型共现：哪些抗体在同一个细胞上同时高表达。

回答的问题

「CD68⁺CD163⁺ 是不是 M2」「PD-1⁺Tim-3⁺LAG3⁺ 的耗竭 T 有多少」「Ki-67 阳性
细胞偏向哪个谱系」——这类问题不是单抗体分布能回答的，必须看**共现**。

口径（都可解释、可复现）

* **阳性判定用绝对阈值**：原始强度 > 同型对照的 p99。同型对照是最亮的
  非特异结合，超过它才算真的测到；不用「每抗体取前 10%」那种相对切法——
  那会强行让每个抗体都刚好 10% 阳性，共现结构就被抹平了。
* 抗体要**够灵敏**才参与：阳性细胞数 ≥ ``min_pos``（默认 30），否则它的
  共现全是噪声。
* 共现强度用 **lift** = P(A∩B) / (P(A)·P(B))，配合 Jaccard 一起看：
  lift 高说明「一起出现」超出独立假设，Jaccard 说明这个组合占了多少。
* 只对 **同型对照之外** 的分析抗体计算，同型对照参与只会污染矩阵。

用法::

    python protein_cooccur.py --dir <样本目录> --out <输出目录>
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cosmx_platform.services import protein, protein_style as PS  # noqa: E402

# 常见的「状态」组合：面板里有几个就用几个，全部要求阳性才算命中
STATE_SETS = {
    "耗竭 T（PD-1/Tim-3/LAG3/CTLA4）": ["PD-1", "Tim-3", "LAG3", "CTLA4"],
    "M2 巨噬（CD68/CD163/CD206）": ["CD68", "CD163", "CD206"],
    "增殖（Ki-67）": ["Ki-67"],
    "免疫检查点双阳（PD-1/PD-L1）": ["PD-1", "PD-L1"],
    "Treg（CD4/FOXP3）": ["CD4", "FOXP3"],
}


def analyse(bundle: protein.ProteinBundle, min_pos: int = 30,
            min_co: int = 15,
            top: int = 20) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    if not bundle.isotypes:
        raise ValueError("没有同型对照列，无法定阳性阈值；共现分析需要对照。")
    iso = bundle.matrix[bundle.isotypes].to_numpy(float)
    thr = float(np.nanpercentile(iso, 99))

    ab = bundle.analytes
    mat = bundle.matrix[ab].to_numpy(float)
    pos = mat > thr                      # (cells × antibodies) 布尔矩阵
    n_cells = pos.shape[0]
    n_pos = pos.sum(axis=0)
    keep = [i for i, k in enumerate(ab) if n_pos[i] >= min_pos]
    if len(keep) < 2:
        raise ValueError(
            f"阳性细胞 ≥{min_pos} 的抗体不足 2 个（阈值 {thr:.2f}），共现无从计算；"
            "请降低 min_pos 或确认同型对照阈值是否偏高。")

    names = [ab[i] for i in keep]
    sub = pos[:, keep]
    freq = sub.mean(axis=0)

    # 只比较「有分辨力」的抗体：阳性率 >60% 的抗体几乎每个细胞都阳（Vimentin/
    # SMA 这类），它参与任何一对的 lift 都恒等于 1，只会把排行榜挤满。
    lo_freq, hi_freq = 0.01, 0.60
    informative = [j for j in range(len(names)) if lo_freq <= freq[j] <= hi_freq]

    rows = []
    for a, b in itertools.combinations(informative, 2):
        both = float((sub[:, a] & sub[:, b]).mean())
        if both <= 0:
            continue
        union = float((sub[:, a] | sub[:, b]).mean())
        lift = both / (freq[a] * freq[b]) if freq[a] * freq[b] > 0 else 0.0
        n_both = int((sub[:, a] & sub[:, b]).sum())
        if n_both < min_co:
            # 稀有抗体的 lift 会飙到几百（分母极小），但只由十来个细胞决定；
            # 不设绝对量门槛，排行榜会被噪声对占满
            continue
        rows.append({
            "marker_a": names[a], "marker_b": names[b],
            "n_co_pos_exact": n_both,
            "n_pos_a": int(n_pos[keep[a]]), "n_pos_b": int(n_pos[keep[b]]),
            "n_co_pos": int((sub[:, a] & sub[:, b]).sum()),
            "jaccard": round(both / union, 4) if union else 0.0,
            "lift": round(float(lift), 3),
        })
    pairs = pd.DataFrame(rows)
    if pairs.empty:
        raise ValueError("没有任何一对抗体出现共阳细胞")
    # 以「共阳细胞数」为主序：它是绝对证据量；lift 放在旁边解释「超出独立假设多少」
    pairs = pairs.sort_values(["n_co_pos", "lift"], ascending=[False, False])

    # 状态组合：面板里每个都阳性才算该状态细胞
    lower = {n.lower(): n for n in ab}
    states = []
    for label, marks in STATE_SETS.items():
        have = [lower[m.lower()] for m in marks if m.lower() in lower]
        if len(have) < len(marks) or not have:
            continue
        idx = [ab.index(h) for h in have]
        hit = np.all(pos[:, idx], axis=1)
        states.append({"state": label, "markers": have,
                       "n_cells": int(hit.sum()),
                       "pct": round(float(hit.mean() * 100), 3)})

    # 矩阵：取 lift 最高的若干抗体（按出现频次补齐）
    involved = list(dict.fromkeys(
        pairs.head(40)["marker_a"].tolist() + pairs.head(40)["marker_b"].tolist()))
    demo = sorted(involved, key=lambda n: -freq[names.index(n)])[:top]
    didx = [names.index(n) for n in demo]
    lift_mat = np.full((len(demo), len(demo)), np.nan)
    for i, a in enumerate(didx):
        for j, b in enumerate(didx):
            if i == j:
                lift_mat[i, j] = np.nan
                continue
            both = float((sub[:, a] & sub[:, b]).mean())
            d = freq[a] * freq[b]
            lift_mat[i, j] = both / d if d > 0 else np.nan
    mat_df = pd.DataFrame(lift_mat, index=demo, columns=demo)

    state_txt = "；".join(f"{x['state']} {x['n_cells']}" for x in states) or "无可评估的状态组合"
    tp = pairs.iloc[0]
    summary = {
        "synthetic": False,
        "status": "OK",
        "top_pair": f"{tp['marker_a']}+{tp['marker_b']}（lift {tp['lift']}，共阳 {tp['n_co_pos']}）",
        "states_summary": state_txt,
        "n_cells": int(n_cells),
        "positivity_threshold": round(thr, 3),
        "positivity_rule": "raw intensity > isotype p99",
        "min_pos_cells": min_pos,
        "min_co_pos_cells": min_co,
        "n_antibodies_used": len(names),
        "n_informative": len(informative),
        "informative_freq_range": [lo_freq, hi_freq],
        "n_pairs": int(len(pairs)),
        "top_pairs": pairs.head(8).to_dict("records"),
        "states": states,
        "method": "binarise at isotype p99 → pair lift & Jaccard; states = all markers positive",
        "caveat": "共现只说明两个抗体在同一细胞上同时为阳，不代表功能关系；"
                  "抗体的非特异结合、光谱串扰也会造出高 lift。判读时优先看 "
                  "n_co_pos 与状态细胞数的绝对量。",
        "caveat_en": "Co-expression only means two antibodies are positive on the "
                     "same cell; it is not a functional relationship. Non-specific "
                     "binding and spectral bleed-through can also inflate lift, so "
                     "read n_co_pos and the absolute number of state cells first.",
    }
    return summary, pairs, mat_df


def _plot(mat_df: pd.DataFrame, summary: dict, out: Path) -> list[Path]:
    if mat_df.empty:
        return []
    PS.apply()
    n = len(mat_df)
    fig, ax = plt.subplots(figsize=(max(5.6, 0.34 * n + 2.4),
                                    max(4.4, 0.34 * n + 2.0)), dpi=170)
    ax.grid(False)
    im = ax.imshow(mat_df.to_numpy(), cmap=PS.HEAT, vmin=0.5, vmax=4.0,
                   interpolation="nearest")
    ax.set_xticks(range(n))
    ax.set_xticklabels(mat_df.columns, rotation=90, fontsize=6.5)
    ax.set_yticks(range(n))
    ax.set_yticklabels(mat_df.index, fontsize=6.5)
    ax.set_title(f"Pairwise co-expression lift · {len(mat_df)} of "
                 f"{summary['n_informative']} informative antibodies · "
                 f"{summary['n_cells']} cells", fontsize=9.5, loc="left")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
    cb.ax.tick_params(labelsize=6, length=2)
    cb.outline.set_visible(False)
    cb.set_label("lift (observed / expected)", fontsize=6.5)
    fig.tight_layout()
    png, pdf = out / "cooc_matrix.png", out / "cooc_matrix.pdf"
    fig.savefig(png, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-pos", type=int, default=30)
    ap.add_argument("--min-co", type=int, default=15,
                    help="一对抗体至少要这么多共阳细胞才进榜（稀对抗体的 lift 不可信）")
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--max-cells", type=int, default=0)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        bundle = protein.load_bundle(args.dir, max_cells=args.max_cells)
        summary, pairs, mat_df = analyse(bundle, args.min_pos, args.min_co, args.top)
    except (FileNotFoundError, ValueError) as exc:
        (out / "cooc_summary.json").write_text(
            json.dumps({"error": str(exc), "status": "UNAVAILABLE"},
                       ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"[error] {exc}", flush=True)
        return 2

    pairs.to_csv(out / "cooc_pairs.csv", index=False)
    mat_df.round(3).to_csv(out / "cooc_lift.csv")
    figs = _plot(mat_df, summary, out)
    summary["files"] = ["cooc_pairs.csv", "cooc_lift.csv"] + [p.name for p in figs]
    (out / "cooc_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    top = summary["top_pairs"][0] if summary["top_pairs"] else {}
    print(f"[done] cells={summary['n_cells']} ab={summary['n_antibodies_used']} "
          f"pairs={summary['n_pairs']} top={top.get('marker_a','-')}+"
          f"{top.get('marker_b','-')} lift={top.get('lift','-')}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
