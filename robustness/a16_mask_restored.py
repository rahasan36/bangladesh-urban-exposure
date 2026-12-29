# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, time, numpy as np, pandas as pd, rasterio
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from config import SDM_RASTERS, SDM_WORK, RES
z = np.load(os.path.join(SDM_WORK, "urban_sdm_grid.npz")); L, CA = z["L"], z["CA"]
nval = np.load(os.path.join(SDM_WORK, "nval.npy")); irr = np.load(os.path.join(SDM_WORK, "irr.npy"))
meta = pd.read_csv(os.path.join(SDM_RASTERS, "targetRepresentation_taxonomicDetails_up3.csv"))
iv = irr > -1e30; valid = nval == len(meta); half = L / CA > 0.5
A0 = valid & iv & half; B = iv & ~valid & half; A1 = A0 | B
c = np.load(os.path.join(SDM_WORK, "urban_layers.npz")); U = {k: c[k] for k in c.files}
REPS = ["GLC30", "GLCp90", "GLCp300", "GLCp510", "GLCp990", "GHSL100", "GHSLm300", "GHSLm500", "GHSLm1000", "ESA300"]
TRAJ = [("GLC30", (2000, 2004, 2008, 2012, 2016, 2020)), ("ESA300", (2000, 2004, 2008, 2012, 2016, 2020)), ("GHSL100", (2000, 2005, 2010, 2015, 2020))]
PART = os.path.join(RES, "sdm_species_mask_restored_partial.csv"); t0 = time.time()
rows = pd.read_csv(PART).to_dict("records") if os.path.exists(PART) else []
seen = {r["species"] for r in rows}
for sp in meta.species:
    if sp in seen: continue
    if time.time() - t0 > 140: pd.DataFrame(rows).to_csv(PART, index=False); print("CONTINUE", len(rows)); sys.exit(0)
    with rasterio.open(os.path.join(SDM_RASTERS, f"{sp}.tif")) as r: a = r.read(1); nd = r.nodata
    ok = a != nd
    m0 = ok & (a == 1) & A0; m1 = A1 & ok & ((a == 1) | ((a == 0) & B))
    h0, h1 = L[m0].sum(), L[m1].sum()
    if h1 <= 0: continue
    row = dict(species=sp, habitat_km2=h1, habitat_masked_km2=h0, restored_pct=100 * (h1 - h0) / max(h0, 1e-9))
    for p in REPS:
        row[f"{p}_2000"] = 100 * U[f"{p}_2000"][m1].sum() / h1; row[f"{p}_2020"] = 100 * U[f"{p}_2020"][m1].sum() / h1; row[f"{p}_gain"] = row[f"{p}_2020"] - row[f"{p}_2000"]
    for p, ys in TRAJ:
        for y in ys: row[f"traj_{p}_{y}"] = 100 * U[f"{p}_{y}"][m1].sum() / h1
    rows.append(row)
out = meta.merge(pd.DataFrame(rows), on="species"); out["thr"] = (out.threatStatus == "Threatened").astype(int); out["log_area"] = np.log10(out.habitat_km2)
out.to_csv(os.path.join(RES, "sdm_species_mask_restored.csv"), index=False)
print("DONE", len(out), "restored domain km2", round(L[A1].sum()), "masked km2", round(L[B].sum()), "median restored %", round(out.restored_pct.median(), 1), round(out.restored_pct.quantile(0.9), 1))
