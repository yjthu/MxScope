#!/usr/bin/env python3
"""抗体稳定性：同一片组织里，哪些抗体的信号随视野漂移。

为什么单独查

QC 只回答「这个抗体整体测到没有」，全片平均下来看着都正常；但 CosMx 是逐
视野成像，抗体在不同 FOV 之间也可能出现系统性漂移（局部脱靶、光漂白、组织
厚度）。这种漂移会让「某类细胞多」变成「某片区域信号强」，而它在全局指标上
完全看不出来。

口径

* 对每个抗体，取逐视野的中位强度，做 **跨视野 z 分数**（robust：用中位数与
  MAD 缩放，避免少数亮视野主导）。
* 漂移分 = 该抗体 z 分数的分散程度（IQR）与最大偏离；两者都高才算「不稳」。
* 以**同型对照**的漂移分作参照底：对照都漂移的幅度属于成像系统本身的波动，
  低于它的抗体不该被点名。

用法::

    python protein_ab_stability.py --dir <样本目录> --out <输出目录>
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

from cosmx_platform.services import protein, protein_style as PS  # noqa: E402


def _robust_z(x: np.ndarray) -> np.ndarray:
    med = np.nanmedian(x)
    mad = np.nanmedian(np.abs(x - med)) * 1.4826
    if not np.isfinite(mad) or mad <= 0:
        return np.zeros_like(x, dtype=float)
    return (x - med) / mad


def analyse(bundle: protein.ProteinBundle, min_cells: int = 20,
            z_cut: float = 3.0) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    fov = bundle.cells["fov"].to_numpy()
    groups: dict[Any, np.ndarray] = {}          # noqa: F821 - Any 从 typing 来
    for f in pd.unique(fov):
        sel = fov == f
        if int(sel.sum()) >= min_cells:
            groups[f] = sel
    if len(groups) < 4:
        raise ValueError("可用视野太少（<4），算不出跨视野漂移")

    cols = bundle.analytes + bundle.isotypes
    mat = bundle.matrix[cols].to_numpy(float)
    fov_list = list(groups)
    med = np.vstack([np.nanmedian(mat[sel], axis=0) for sel in groups.values()])
    # med: (n_fov, n_marker)
    z = np.vstack([_robust_z(med[:, j]) for j in range(med.shape[1])]).T

    rows = []
    for j, name in enumerate(cols):
        zz = z[:, j]
        rows.append({
            "marker": name,
            "kind": "isotype" if name in bundle.isotypes else "analyte",
            "median_intensity": round(float(np.nanmedian(med[:, j])), 3),
            "z_iqr": round(float(np.nanpercentile(zz, 75) - np.nanpercentile(zz, 25)), 3),
            "z_max_abs": round(float(np.nanmax(np.abs(zz))), 3),
            "worst_fov": str(fov_list[int(np.nanargmax(np.abs(zz)))]),
        })
    df = pd.DataFrame(rows)

    iso = df[df["kind"] == "isotype"]
    ref = float(iso["z_iqr"].median()) if len(iso) else 0.0
    df["flagged"] = ((df["kind"] == "analyte")
                     & (df["z_iqr"] > max(ref * 1.5, 0.5))
                     & (df["z_max_abs"] >= z_cut))
    flagged = df[df["flagged"]].sort_values("z_max_abs", ascending=False)

    ranked = df[df["kind"] == "analyte"].sort_values("z_max_abs", ascending=False)
    top = ranked.head(10)["marker"].tolist()
    idx = {m: cols.index(m) for m in top}
    zdf = pd.DataFrame(z[:, list(idx.values())], index=[str(f) for f in fov_list],
                       columns=top)

    summary = {
        "synthetic": False,
        "status": "OK",
        "n_fov_used": len(fov_list),
        "min_cells": min_cells,
        "z_cut": z_cut,
        "isotype_reference_iqr": round(ref, 3),
        "n_flagged": int(len(flagged)),
        "flagged": [{"marker": r["marker"], "z_iqr": r["z_iqr"],
                     "z_max_abs": r["z_max_abs"], "worst_fov": r["worst_fov"]}
                    for r in flagged.head(15).to_dict("records")],
        "method": "per-FOV median → robust z across FOVs; drift = z IQR + max |z|",
        "caveat": "漂移只说明该抗体在视野间不稳定，不等于抗体失效：组织厚度、"
                  "局部坏死、成像顺序都可能造成同样的模式。要归因需要同一 FOV "
                  "重复扫描的数据。",
        "caveat_en": "Drift means the antibody is unstable across FOVs, not that it "
                     "failed: tissue thickness, local necrosis and imaging order can "
                     "produce the same pattern. Attribution needs repeated scans of "
                     "the same FOV.",
    }
    return summary, df, zdf


def _plot(zdf: pd.DataFrame, summary: dict, out: Path) -> list[Path]:
    if zdf.empty:
        return []
    PS.apply()
    fig, ax = plt.subplots(figsize=(max(5.0, 0.42 * zdf.shape[1] + 2.2),
                                    max(3.0, 0.02 * zdf.shape[0] + 1.6)), dpi=170)
    ax.grid(False)
    im = ax.imshow(zdf.to_numpy().T, aspect="auto", cmap=PS.HEAT, vmin=-4, vmax=4,
                   interpolation="nearest")
    ax.set_yticks(range(zdf.shape[1]))
    flagged_names = {f["marker"] for f in summary.get("flagged") or []}
    ax.set_yticklabels([m + (" *" if m in flagged_names else "") for m in zdf.columns],
                       fontsize=7)
    ax.set_xticks([])
    ax.set_xlabel(f"{zdf.shape[0]} FOVs (ordered)", fontsize=7.5)
    ax.set_title(f"Antibody drift across FOVs · top deviating, * = flagged "
                 f"({summary['n_flagged']})", fontsize=9.5, loc="left")
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
    cb.ax.tick_params(labelsize=6, length=2)
    cb.outline.set_visible(False)
    cb.set_label("robust z", fontsize=6.5)
    fig.tight_layout()
    png, pdf = out / "ab_drift.png", out / "ab_drift.pdf"
    fig.savefig(png, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    return [png, pdf]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-cells", type=int, default=20)
    ap.add_argument("--z-cut", type=float, default=3.0)
    ap.add_argument("--max-cells", type=int, default=0)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    try:
        bundle = protein.load_bundle(args.dir, max_cells=args.max_cells)
        summary, df, zdf = analyse(bundle, args.min_cells, args.z_cut)
    except (FileNotFoundError, ValueError) as exc:
        (out / "ab_summary.json").write_text(
            json.dumps({"error": str(exc), "status": "UNAVAILABLE"},
                       ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"[error] {exc}", flush=True)
        return 2

    df.to_csv(out / "ab_stability.csv", index=False)
    zdf.round(3).to_csv(out / "ab_fov_z.csv")
    figs = _plot(zdf, summary, out)
    summary["files"] = ["ab_stability.csv", "ab_fov_z.csv"] + [p.name for p in figs]
    (out / "ab_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] fov={summary['n_fov_used']} flagged={summary['n_flagged']} "
          f"iso_ref={summary['isotype_reference_iqr']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
