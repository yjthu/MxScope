# -*- coding: utf-8 -*-
"""生成式后验注释（InSituType 思路的纯 Python 实现，实验性）。

模型：单个细胞的总 counts 按多项分布分配到各基因，期望比例由「背景 + 类型 profile
× 信号强度」决定；在给定类型下取对数似然，乘类型先验后归一，得到每细胞每类型的
后验。与判别式模型（CellTypist）的区别：

  * 它建模 counts 本身，不是把表达投到低维再分类；
  * 有显式的背景项（用负对照 counts 占比估），低深度细胞不会被强行贴标签；
  * 输出是真后验（同一模型内可比较），因此「后验 ≥ 0.8」有校准含义。

为了保持纯 Python 且跑得动，做了两个明确近似（报告中会注明）：
  1. 背景按基因均匀（真实背景与探针效率有关，缺逐基因标定）；
  2. 信号强度按细胞总 counts 归一，不做逐细胞极大似然求解。

    python platform/scripts/posterior_typing.py --run-id audit_rna \
        --profiles platform/config/ref_profiles/Kidney_1k.profiles.csv

输出 runs/<id>/posterior_typing.json（逐簇 + 全局统计），不参与注释裁决。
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


def to_counts(a, xmax: float):
    """把 log1p(CP10k) 还原成 counts；已是 counts/标准化值则原样处理。"""
    import scipy.sparse as sp

    X = a.X
    X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(np.asarray(X))
    if xmax <= 30:                     # log1p(CP10k)
        lin = X.copy()
        lin.data = np.expm1(lin.data)
        tot = np.asarray(a.obs["total_counts"]).ravel() if "total_counts" in a.obs else None
        if tot is not None:
            scale = sp.diags((tot / 1e4).astype(np.float32))
            lin = scale @ lin
        else:
            lin.data = np.round(lin.data)
        return lin.astype(np.float32)
    return X.astype(np.float32)


def load_counts(rd: Path):
    """取「原始 counts」矩阵：优先 p1（log1p 可还原），否则用整合对象的 counts 层。

    整合模式不跑 cluster，联合对象上只有 scale 后的 X；0.3.6 起整合脚本会把
    原始 counts 存进 ``layers["counts"]``，这里优先用它。旧整合产物没有这一层，
    只能明确报错，不要拿 scale 后的值当 counts（会算出负的期望）。
    """
    import anndata as ad
    import scipy.sparse as sp
    from cosmx_platform.services.objects import master_h5ad

    p1 = rd / "p1" / "adata_p1.h5ad"
    if p1.is_file():
        a = ad.read_h5ad(p1)
        return (to_counts(a, float(a.X.max())), a.obs,
                list(map(str, a.var_names)), "p1（log1p 还原）")

    h5 = master_h5ad(rd)
    if h5 and Path(h5).is_file():
        a = ad.read_h5ad(h5)
        if "counts" in a.layers:
            return (sp.csr_matrix(a.layers["counts"]), a.obs,
                    list(map(str, a.var_names)), "整合对象 counts 层")
        raise SystemExit("联合对象里没有 counts 层（0.3.6 之前的整合产物）；"
                         "重跑整合阶段，或改用有 p1 的任务")
    raise SystemExit("找不到可用于生成模型的 counts 矩阵")


def main() -> int:
    import anndata as ad
    import scipy.sparse as sp
    from cosmx_platform.config import db_path, get_settings, run_dir as run_dir_path
    from cosmx_platform.repositories.sqlite_repo import SqliteRepo

    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--revision", type=int, default=0)
    ap.add_argument("--profiles", required=True)
    ap.add_argument("--em-iter", type=int, default=3)
    args = ap.parse_args()

    s = get_settings()
    rec = SqliteRepo(db_path(s)).get_run(args.run_id, args.revision or None)
    if not rec:
        raise SystemExit(f"run not found: {args.run_id}")
    rd = run_dir_path(rec.run_id, s)
    X_all, obs, panel, source = load_counts(rd)
    prof = pd.read_csv(args.profiles, index_col=0)
    prof.index = prof.index.astype(str)
    shared = [g for g in panel if g in prof.index]
    if len(shared) < 50:
        raise SystemExit(f"与 profile 交集只有 {len(shared)} 个基因")

    X = X_all[:, [panel.index(g) for g in shared]]
    types = list(map(str, prof.columns))
    R = prof.loc[shared].to_numpy(dtype=np.float64)        # genes × types（线性）
    R = np.clip(R, 1e-9, None)
    R = R / R.sum(axis=0, keepdims=True)                   # 每类型归一成分布

    # 背景：负对照 counts 占总 counts 的比例（pct_ctrl），按基因均匀摊开。
    # 这是明确的近似：真实背景依赖探针效率，缺逐基因标定。
    if "pct_ctrl" in obs:
        frac = float(np.nanmedian(np.asarray(obs["pct_ctrl"], dtype=float))) / 100.0
    else:
        frac = 0.03
    tot = np.asarray(X.sum(axis=1)).ravel()
    bg_total = float(tot.mean() * frac)
    b = bg_total / max(len(shared), 1)

    Xd = X.copy()
    Xd.data = np.maximum(Xd.data - b, 0.0)
    Xd.eliminate_zeros()
    n = np.asarray(Xd.sum(axis=1)).ravel()

    logR = np.log(R)                                       # genes × types
    ll = np.asarray(Xd @ logR)                             # cells × types（多项核）
    ll = ll - np.log(np.exp(1.0) + 0.0)                    # 数值稳定用不到，保留形状

    # EM：只更新类型先验 π（全局丰度），信号强度已由总 counts 归一
    pi = np.full(len(types), 1.0 / len(types))
    for _ in range(max(1, args.em_iter)):
        lp = ll + np.log(pi + 1e-12)[None, :]
        lp -= lp.max(axis=1, keepdims=True)
        post = np.exp(lp)
        post /= post.sum(axis=1, keepdims=True)
        pi = post.mean(axis=0)
        pi = np.clip(pi, 1e-6, None)
        pi /= pi.sum()

    mx = post.max(axis=1)
    top_idx = post.argmax(axis=1)
    lc = obs["leiden"].astype(str).to_numpy()

    marker = {}
    adj = rd / "adjudicate" / "adjudication.csv"
    if adj.is_file():
        for _, r in pd.read_csv(adj).iterrows():
            marker[str(r["leiden"])] = str(r.get("final") or "")

    clusters, hits = [], []
    for c in sorted(set(lc), key=lambda v: int(v) if v.isdigit() else v):
        m = lc == c
        mean_post = post[m].mean(axis=0)
        order = np.argsort(-mean_post)
        top, second = types[order[0]], types[order[1]]
        mk = marker.get(str(c), "")
        agree = (coarse(mk) == coarse(top)) if mk and mk not in ("Unresolved", "nan") else None
        if agree is not None:
            hits.append(bool(agree))
        purity = float((top_idx[m] == order[0]).mean())
        clusters.append({"leiden": str(c), "n": int(m.sum()),
                         "top": top, "posterior": round(float(mean_post[order[0]]), 3),
                         "purity": round(purity, 3),
                         "second": second, "gap": round(float(mean_post[order[0]] - mean_post[order[1]]), 3),
                         "coarse": coarse(top), "marker": mk, "agree": agree,
                         "median_max_posterior": round(float(np.median(mx[m])), 3)})

    out = {"generated_at": datetime.now(timezone.utc).isoformat(),
           "run_id": rec.run_id, "revision": rec.revision,
           "profile_file": Path(args.profiles).name, "n_types": len(types),
           "coverage": {"n_shared": len(shared), "n_panel": len(panel),
                        "pct": round(100 * len(shared) / len(panel), 1)},
           "background": {"pct_ctrl_median": round(frac * 100, 2),
                          "per_gene_counts": round(b, 4),
                          "note": "背景按基因均匀，未做逐基因探针效率标定"},
           "posterior": {"median_max": round(float(np.median(mx)), 3),
                         "cluster_purity_median": round(float(np.median(
                             [c["purity"] for c in clusters])), 3),
                         "pct_ge_0_8": round(float((mx >= 0.8).mean()) * 100, 1),
                         "pct_ge_0_5": round(float((mx >= 0.5).mean()) * 100, 1),
                         "n_types_used": len(types)},
           "prior": {types[i]: round(float(pi[i]), 4) for i in np.argsort(-pi)[:10]},
           "clusters": clusters,
           "agreement": {"n": len(hits), "hit": int(sum(hits))},
           "model_note": "多项分布 + 背景扣除 + 全局先验 EM；信号强度按细胞总 counts 归一"}
    jp = rd / "posterior_typing.json"
    jp.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[done] {jp}")
    print(f"  覆盖 {len(shared)}/{len(panel)}；后验中位 {out['posterior']['median_max']}，"
          f"≥0.8 占 {out['posterior']['pct_ge_0_8']}%；粗谱系一致 "
          f"{out['agreement']['hit']}/{out['agreement']['n']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
