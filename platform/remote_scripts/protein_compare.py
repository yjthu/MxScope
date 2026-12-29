#!/usr/bin/env python3
"""任务间构成对比：两次分型的谱系比例并排比较。

为什么需要它

蛋白侧没有 revision，每个 job 是一次独立执行；「处理组和对照组哪一类细胞变了」
这种最常被问的问题，单看一次任务是回答不了的——必须把两次分型的构成摆在一起，
并且给出**差异是否超过抽样波动**的判断，不然只能凭条形长短猜。

口径

* 只用已有分型结果（各自 ``cluster/protein_clusters.csv`` 的 ``label`` 与
  ``n_cells``），不重算聚类：比较的是「两次任务给出的谱系比例」，不是原始数据。
* ``Unresolved`` / 空标签单独保留：把它们并进其他类会把「这次分型更保守」
  伪装成「某类细胞变少了」。
* 两个比例检验用双样本 z 检验（近似），多重比较用 Benjamini–Hochberg 校正；
  另给一个总体卡方，回答「这两次构成本身是否不同」。

用法::

    python protein_compare.py --a <任务目录A> --b <任务目录B> --out <输出目录>
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cosmx_platform.services import protein_style as PS  # noqa: E402

UNRESOLVED = {"", "Unresolved", "unresolved", "Unknown", "unknown", "nan"}


def _load(job_dir: Path) -> tuple[pd.DataFrame, int]:
    p = job_dir / "cluster" / "protein_clusters.csv"
    if not p.is_file():
        raise ValueError(f"{job_dir} 里没有 cluster/protein_clusters.csv；"
                         "任务间对比需要两个已完成的分型结果。")
    df = pd.read_csv(p)
    if not {"label", "n_cells"} <= set(df.columns):
        raise ValueError(f"{p} 缺少 label / n_cells 列")
    lab = df["label"].astype(str).str.strip()
    lab = lab.where(~lab.isin(UNRESOLVED), "Unresolved")
    df = df.assign(label=lab)
    return df, int(df["n_cells"].sum())


def _bh(pvals: np.ndarray) -> np.ndarray:
    """Benjamini–Hochberg：一张表里十几个谱系同时检验，不做校正会全是「显著」。"""
    n = len(pvals)
    if not n:
        return pvals
    order = np.argsort(pvals)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank, i in enumerate(order[::-1]):
        k = n - rank
        prev = min(prev, pvals[i] * n / k)
        q[i] = prev
    return np.clip(q, 0, 1)


def _two_prop(k1: int, n1: int, k2: int, n2: int) -> tuple[float, float]:
    """双样本比例差 + 双侧 p（正态近似；小样本时 p 只是参考）。"""
    if n1 <= 0 or n2 <= 0:
        return 0.0, 1.0
    p1, p2 = k1 / n1, k2 / n2
    pooled = (k1 + k2) / (n1 + n2)
    se = np.sqrt(pooled * (1 - pooled) * (1 / n1 + 1 / n2))
    if se <= 1e-12:
        return p2 - p1, 1.0
    from scipy.stats import norm
    z = (p2 - p1) / se
    return p2 - p1, float(2 * (1 - norm.cdf(abs(z))))


def analyse(job_a: Path, job_b: Path, min_cells: int = 20,
            name_a: str = "A", name_b: str = "B"
            ) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    da, na = _load(job_a)
    db, nb = _load(job_b)
    if na < min_cells or nb < min_cells:
        raise ValueError(f"细胞数太少（{na} / {nb}），构成比例不稳。")

    cnt = (da.groupby("label")["n_cells"].sum()
           .to_frame(name_a)
           .join(db.groupby("label")["n_cells"].sum().to_frame(name_b), how="outer")
           .fillna(0).astype(int))
    cnt = cnt.loc[cnt.sum(axis=1).sort_values(ascending=False).index]

    rows = []
    for lab, r in cnt.iterrows():
        ka, kb = int(r[name_a]), int(r[name_b])
        pa, pb = ka / na, kb / nb
        diff, p = _two_prop(ka, na, kb, nb)
        rows.append({"lineage": lab, f"n_{name_a}": ka, f"n_{name_b}": kb,
                     f"pct_{name_a}": round(pa * 100, 2),
                     f"pct_{name_b}": round(pb * 100, 2),
                     "diff_pct": round((pb - pa) * 100, 2), "p": p})
    table = pd.DataFrame(rows)
    table["q"] = _bh(table["p"].to_numpy(float))
    table["significant"] = table["q"] < 0.05
    table = table.sort_values("diff_pct", key=lambda s: -s.abs())

    # 总体：这两次的构成本身是否不同（卡方，含 Unresolved）
    from scipy.stats import chi2_contingency
    obs = cnt.to_numpy(float)
    keep = obs.sum(axis=0) > 0
    obs = obs[:, keep]
    obs = obs[obs.sum(axis=1) > 0]
    chi_p = 1.0
    if obs.shape[0] > 1 and obs.shape[1] > 1:
        try:
            chi_p = float(chi2_contingency(obs)[1])
        except ValueError:
            chi_p = 1.0

    # 排行榜不把 Unresolved 算进来：它衡量的是「分型自信程度」，不是谱系比例，
    # 让它抢榜首会把真正想看的「哪类细胞变了」盖住（表里仍然保留这一行）
    named = table[table["lineage"] != "Unresolved"]
    top = (named if len(named) else table).iloc[0]
    summary = {
        "synthetic": False,
        "status": "OK",
        "n_cells_a": na,
        "n_cells_b": nb,
        "n_lineages": int(len(cnt)),
        "chi2_p": round(chi_p, 6),
        "top_shift": (f"{top['lineage']} {top['diff_pct']:+.1f} 个百分点"
                      f"（{top[f'pct_{name_a}']}% → {top[f'pct_{name_b}']}%，"
                      f"q={top['q']:.3g}）"),
        "top_shift_en": (f"{top['lineage']} {top['diff_pct']:+.1f} pp "
                         f"({top[f'pct_{name_a}']}% → {top[f'pct_{name_b}']}%, "
                         f"q={top['q']:.3g})"),
        "n_significant": int(table["significant"].sum()),
        "name_a": name_a, "name_b": name_b,
        "method": "lineage composition from existing clustering; two-proportion z + BH; overall chi-square",
        "caveat": "比较的是两次分型结果的构成，不是同一批细胞的配对比较；"
                  "两次抽稀上限、聚类分辨率若不同，比例差异里会混进方法学差异。",
        "caveat_en": "This compares the composition of two clustering runs, not the "
                     "same cells paired; different subsampling caps or resolutions "
                     "leak methodological differences into the percentages.",
    }
    return summary, table, cnt


def _plot(cnt: pd.DataFrame, summary: dict, out: Path,
          name_a: str, name_b: str) -> list[Path]:
    labels = list(cnt.index)
    n = len(labels)
    y = np.arange(n)
    pa = cnt[name_a] / max(1, int(summary["n_cells_a"])) * 100
    pb = cnt[name_b] / max(1, int(summary["n_cells_b"])) * 100
    fig, ax = plt.subplots(figsize=(6.6, max(3.4, 0.42 * n + 1.5)), dpi=170)
    ax.grid(False)
    h = 0.38
    ax.barh(y - h / 2, pa.to_numpy(), height=h, color=PS.PALETTE[0],
            label=f"{name_a} ({summary['n_cells_a']:,} cells)")
    ax.barh(y + h / 2, pb.to_numpy(), height=h, color=PS.PALETTE[1],
            label=f"{name_b} ({summary['n_cells_b']:,} cells)")
    for i, (a, b) in enumerate(zip(pa.to_numpy(), pb.to_numpy())):
        ax.text(max(a, b) + 0.4, i, f"{b - a:+.1f}", va="center", fontsize=6.4,
                color=PS.MUTED)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlabel("% of cells", fontsize=7.5)
    ptxt = ("<1e-6" if summary["chi2_p"] < 1e-6
            else f"= {summary['chi2_p']:.2g}")
    ax.set_title(f"Lineage composition · {name_a} vs {name_b} · "
                 f"overall χ² p{ptxt}", fontsize=9.5, loc="left")
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(PS.LINE)
    ax.tick_params(length=0, labelsize=7)
    ax.legend(fontsize=6.6, frameon=False, loc="lower right")
    fig.tight_layout()
    png, pdf = out / "compare_composition.png", out / "compare_composition.pdf"
    fig.savefig(png, bbox_inches="tight"); fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", required=True, help="任务目录 A（含 cluster/）")
    ap.add_argument("--b", required=True, help="任务目录 B（含 cluster/）")
    ap.add_argument("--out", required=True)
    # 任务框架统一会传 --dir / --max-cells；这个模块读的是两次任务产物，
    # 这两个参数用不到，收下即可（不忽略会直接 argparse 报错）
    ap.add_argument("--dir", default="", help="(unused) 统一任务参数")
    ap.add_argument("--max-cells", type=int, default=0, help="(unused)")
    ap.add_argument("--min-cells", type=int, default=20)
    ap.add_argument("--name-a", default="A")
    ap.add_argument("--name-b", default="B")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        summary, table, cnt = analyse(Path(args.a), Path(args.b), args.min_cells,
                                      args.name_a, args.name_b)
    except (FileNotFoundError, ValueError) as exc:
        (out / "compare_summary.json").write_text(
            json.dumps({"error": str(exc), "status": "UNAVAILABLE"},
                       ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"[error] {exc}", flush=True)
        return 2

    PS.apply()
    table.to_csv(out / "compare_table.csv", index=False)
    cnt.to_csv(out / "compare_counts.csv")
    figs = _plot(cnt, summary, out, args.name_a, args.name_b)
    summary["files"] = ["compare_table.csv", "compare_counts.csv"] + [p.name for p in figs]
    (out / "compare_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] A={summary['n_cells_a']} B={summary['n_cells_b']} "
          f"sig={summary['n_significant']} top={summary['top_shift']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
