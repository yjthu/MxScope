import numpy as np
import pandas as pd

from cosmx_reader import build_anndata
from cosmx_annotate import LINEAGES

a, rep = build_anndata(__import__("pathlib").Path("data/synthetic_modes/markerleak"))
lookup = {str(g).upper(): g for g in a.var_names}
S = np.zeros((a.n_obs, len(LINEAGES)))
for j, (ct, genes) in enumerate(LINEAGES.items()):
    idx = [a.var_names.get_loc(lookup[g.upper()]) for g in genes if g.upper() in lookup]
    print(ct, "n markers:", len(idx))
    if idx:
        S[:, j] = np.asarray(a.X[:, idx].sum(axis=1)).ravel()
Z = (S - S.mean(0)) / (S.std(0) + 1e-9)
top2 = np.sort(Z, axis=1)[:, -2:]
for t in [0.5, 1.0, 1.5]:
    amb = ((top2[:, 0] > t) & (top2[:, 1] > t)).astype(float)
    af = pd.DataFrame({"fov": a.obs["fov"].to_numpy(), "amb": amb}).groupby("fov")["amb"].mean()
    print(f"threshold {t}: median={af.median():.3f} max={af.max():.3f} ratio={af.max()/max(af.median(),1e-6):.1f}")
print("top2 z percentiles:", np.percentile(top2, [50, 75, 90, 95, 99], axis=0))
