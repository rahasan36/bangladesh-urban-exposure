# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import WORK, OUT, REPO
sys.path.insert(0, os.path.join(REPO, "sdm"))
from gistar import gistar
from a05_hotspot_null import ratio, NSHIFT, MINSHIFT, SEED
z = np.load(f"{WORK}/urban_sdm_grid.npz"); L, CA = z["L"], z["CA"]; nval = np.load(f"{WORK}/nval.npy"); irr = np.load(f"{WORK}/irr.npy")
A = (nval == 1098) & (irr > -1e30) & (L / CA > 0.5); S = A & (irr >= 1)
G = np.load(f"{WORK}/gisd30_sdm_grid.npz"); B = np.load(f"{WORK}/ghsl_built_sdm_grid.npz")
gains = {"GLC30": z["GLC30_2020"] - z["GLC30_2000"], "GISD30": G["GISD30_2020"] - G["GISD30_2000"], "GHSL100": z["GHSL100_2020"] - z["GHSL100_2000"],
         "GHSLbuilt": B["B_2020"] - B["B_2000"], "ESA300": z["ESA300_2020"] - z["ESA300_2000"]}
rng = np.random.default_rng(SEED); H, W = A.shape; shifts = []
while len(shifts) < NSHIFT:
    dy, dx = int(rng.integers(0, H)), int(rng.integers(0, W))
    if min(dy, H - dy) ** 2 + min(dx, W - dx) ** 2 >= MINSHIFT ** 2: shifts.append((dy, dx))
draws, rows = {}, []
for p, g in gains.items():
    UH = (gistar(g, A) > 2.58) & A; obs = ratio(UH, S, A, L)
    null = np.array([ratio(UH, np.roll(S, (dy, dx), axis=(0, 1)), A, L) for dy, dx in shifts]); draws[p] = null
    rows.append(dict(product=p, observed=obs, null_median=np.median(null), null_p95=np.percentile(null, 95), p_greater=(1 + (null >= obs).sum()) / (1 + NSHIFT)))
np.savez_compressed(f"{OUT}/hotspot_null_draws_irreplaceable.npz", **draws)
d = pd.DataFrame(rows); d.to_csv(f"{OUT}/hotspot_null_irreplaceable_five_maps.csv", index=False); print(d.round(3).to_string(index=False))
