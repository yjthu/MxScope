import glob
import numpy as np
import pandas as pd

m = pd.read_csv(glob.glob("data/raw/gastric_full/*metadata_file.csv")[0], low_memory=False)
f = pd.read_csv(glob.glob("data/raw/gastric_full/*fov_positions_file.csv")[0])
print("meta cols:", list(m.columns[:30]))
print("fov cols:", list(f.columns))
print("fov head:")
print(f.head(3).to_string(index=False))

g = m[m.fov == m.fov.unique()[0]]
for c in ["CenterX_local_px", "CenterY_local_px", "CenterX_global_px", "CenterY_global_px"]:
    if c in g:
        print(f"{c:22s} min={g[c].min():10.1f} max={g[c].max():10.1f}")
for ax in ["X", "Y"]:
    l = g[f"Center{ax}_local_px"].values
    gg = g[f"Center{ax}_global_px"].values
    a, b = np.polyfit(l, gg, 1)
    r = gg - (a * l + b)
    print(f"{ax}: slope={a:.5f} intercept={b:.2f} resid_std={r.std():.3f}")
print("fov row for first fov:")
print(f[f.iloc[:, 0] == m.fov.unique()[0]].to_string(index=False))
