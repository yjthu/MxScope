#!/usr/bin/env python3
"""生成一份极小的 CosMx 结构仿真数据，用于验证 cosmx_qc_audit.py 的读取与对账逻辑。

生成：
  <out>/test_exprMat_file.csv
  <out>/test_metadata_file.csv
列名与真实 CosMx 保持一致（含 Negative / SystemControl 对照列）。
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="runs/_smoke/data")
    ap.add_argument("--cells", type=int, default=300)
    args = ap.parse_args()

    rng = np.random.default_rng(0)
    genes = [f"GENE{i}" for i in range(20)]
    ctrl = ["Negative1", "Negative2", "SystemControl1", "SystemControl2"]

    n = args.cells
    fov = rng.integers(1, 4, size=n)
    cell_id = np.arange(1, n + 1)

    expr = rng.poisson(1.5, size=(n, len(genes)))
    ctr = rng.poisson(0.05, size=(n, len(ctrl)))

    df = pd.DataFrame(expr, columns=genes)
    for i, c in enumerate(ctrl):
        df[c] = ctr[:, i]
    df.insert(0, "cell_ID", cell_id)
    df.insert(0, "fov", fov)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / "test_exprMat_file.csv", index=False)

    meta = pd.DataFrame({
        "fov": fov,
        "cell_ID": cell_id,
        "Area": rng.integers(20, 200, size=n),
        "nCount_RNA": expr.sum(axis=1),
        "nFeature_RNA": (expr > 0).sum(axis=1),
        "nCount_negprobes": ctr[:, :2].sum(axis=1),
        "nFeature_negprobes": (ctr[:, :2] > 0).sum(axis=1),
        "nCount_falsecode": np.zeros(n, dtype=int),
        "nFeature_falsecode": np.zeros(n, dtype=int),
    })
    meta.to_csv(out / "test_metadata_file.csv", index=False)
    print(f"wrote {out} : {n} cells, {len(genes)} genes, {len(ctrl)} controls")


if __name__ == "__main__":
    main()
