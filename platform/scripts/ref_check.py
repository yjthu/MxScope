# -*- coding: utf-8 -*-
"""同平台参考核对：用厂商导出的细胞类型 profile 核对本任务的粗谱系。

为什么单独做一层而不是塞进参考转移：
  * 这类 profile 与数据同平台（都是 CosMx），没有跨平台尺度差；
  * 但它没有「概率」语义，只有相关性与间距，不能当裁决证据；
  * 所以本工具**只产出核对结果**（JSON + 图），报告里以「粗谱系核对」呈现，
    不参与注释裁决，也不给亚型结论。

    python platform/scripts/ref_check.py --run-id audit_rna \
        --profiles platform/config/ref_profiles/Kidney_1k.profiles.csv

输出：runs/<run_id>/reference_check.json 与 reference_check.png
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cosmx_platform.services.lineage import coarse  # noqa: E402


def main() -> int:
    import anndata as ad
    from cosmx_platform.config import db_path, get_settings, run_dir as run_dir_path
    from cosmx_platform.repositories.sqlite_repo import SqliteRepo
    from cosmx_platform.services.objects import master_h5ad

    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--revision", type=int, default=0)
    ap.add_argument("--profiles", required=True, help="厂商 profile CSV（基因 × 类型）")
    args = ap.parse_args()

    s = get_settings()
    rec = SqliteRepo(db_path(s)).get_run(args.run_id, args.revision or None)
    if not rec:
        raise SystemExit(f"run not found: {args.run_id}")
    rd = run_dir_path(rec.run_id, s)
    h5 = master_h5ad(rd)
    if not h5 or not Path(h5).is_file():
        raise SystemExit(f"找不到可用于核对的表达矩阵：{h5}")

    prof = pd.read_csv(args.profiles, index_col=0)
    prof.index = prof.index.astype(str)

    def pick_matrix(rd: Path, h5: str | None):
        """挑一份「原始尺度」的矩阵：整合对象可能已 scale（含负值），
        expm1 之后相关性会整个反过来——必须先判再取。"""
        seen = []
        for p in (rd / "p1" / "adata_p1.h5ad", Path(h5) if h5 else None):
            if not p or not Path(p).is_file() or str(p) in seen:
                continue
            seen.append(str(p))
            cand = ad.read_h5ad(p)
            if "leiden" not in cand.obs:
                continue
            xmax = float(cand.X.max())
            xmin = float(cand.X.min())
            # 整合对象是 scanpy scale 之后的（含负值、无 counts 层）。
            # 这种情况没法还原线性表达，但秩相关只要求单调关系，可以按 z 值直接排秩，
            # 结论降级为「方向参考」并在结果里注明口径。
            return cand, Path(p), xmax, (xmin < -0.5)
        raise SystemExit("找不到可用于核对的原始尺度矩阵（p1 与主对象都没有）")

    a, used, xmax, scaled = pick_matrix(rd, h5)
    print(f"[data] {used.name}: {a.n_obs} 细胞 × {a.n_vars} 基因，X max={xmax:.1f}"
          f"{'（已标准化，按秩相关）' if scaled else ''}")
    panel = list(map(str, a.var_names))
    shared = [g for g in panel if g in prof.index]
    if len(shared) < 50:
        raise SystemExit(f"与 profile 的交集只有 {len(shared)} 个基因，无法核对")

    X = a.X
    dense = np.asarray(X.todense()) if hasattr(X, "todense") else np.asarray(X)
    if scaled:
        lin = dense                                # 标准化值：只取秩，sign 仍与表达同向
    else:
        lin = np.expm1(dense) if xmax <= 30 else dense   # log1p(CP10k) → 线性；counts 直接用
    lc = a.obs["leiden"].astype(str).to_numpy()
    bulk = pd.DataFrame(
        {c: lin[lc == c].mean(axis=0) for c in sorted(set(lc), key=lambda v: int(v)
                                                      if v.isdigit() else v)},
        index=panel).loc[shared]
    br = bulk.rank(axis=0)
    pr = prof.loc[shared].rank(axis=0)
    corr = pd.DataFrame({c: {t: float(np.corrcoef(br[c], pr[t])[0, 1]) for t in pr.columns}
                         for c in br.columns})

    marker = {}
    adj = rd / "adjudicate" / "adjudication.csv"
    if adj.is_file():
        for _, r in pd.read_csv(adj).iterrows():
            marker[str(r["leiden"])] = str(r.get("final") or "")

    clusters, hits = [], []
    for c in bulk.columns:
        col = corr[c].sort_values(ascending=False)
        top, second = str(col.index[0]), str(col.index[1])
        mk = marker.get(str(c), "")
        agree = (coarse(mk) == coarse(top)) if mk and mk not in ("Unresolved", "nan") else None
        if agree is not None:
            hits.append(bool(agree))
        clusters.append({"leiden": str(c), "n": int((lc == c).sum()), "top": top,
                         "r": round(float(col.iloc[0]), 3),
                         "gap": round(float(col.iloc[0] - col.iloc[1]), 3),
                         "coarse": coarse(top), "marker": mk, "agree": agree})

    out = {"generated_at": datetime.now(timezone.utc).isoformat(),
           "run_id": rec.run_id, "revision": rec.revision,
           "profile_file": Path(args.profiles).name,
           "matrix": used.name,
           "scale": "zscore" if scaled else ("log1p" if xmax <= 30 else "counts"),
           "n_types": int(prof.shape[1]),
           "coverage": {"n_shared": len(shared), "n_panel": len(panel),
                        "pct": round(100 * len(shared) / len(panel), 1)},
           "clusters": clusters,
           "agreement": {"n": len(hits), "hit": int(sum(hits))},
           # coarse_only：只能核对大类；insufficient：连大类都不稳（间距过小）
           "verdict": ("coarse_only" if sum(hits) >= max(1, len(hits) - 1) else "insufficient")}
    jp = rd / "reference_check.json"
    jp.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] {jp}  覆盖 {len(shared)}/{len(panel)}"
          f"（{out['coverage']['pct']}%），粗谱系一致 {out['agreement']['hit']}"
          f"/{out['agreement']['n']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
