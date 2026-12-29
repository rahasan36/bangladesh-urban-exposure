# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, time, numpy as np, pandas as pd, rasterio
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from config import SDM_RASTERS, SDM_WORK, RES
UNM = UNM
DROP = {"Hemidactylus_flaviviridis"}
z = np.load(os.path.join(SDM_WORK, "urban_sdm_grid.npz")); L, CA = z["L"], z["CA"]
nval = np.load(os.path.join(SDM_WORK, "nval.npy")); irr = np.load(os.path.join(SDM_WORK, "irr.npy"))
meta = pd.read_csv(os.path.join(SDM_RASTERS, "targetRepresentation_taxonomicDetails_up3.csv"))
iv = irr > -1e30; valid = nval == len(meta); half = L / CA > 0.5
with rasterio.open(os.path.join(UNM, f"Binary{meta.species.iloc[0]}.tif")) as r: uvalid = r.read(1) != r.nodata
mask = uvalid & ~valid
A0 = valid & iv & half; A1 = A0 | (mask & half)
c = np.load(os.path.join(SDM_WORK, "urban_layers.npz")); U = {k: c[k] for k in c.files}
G = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "work", "gisd30_sdm_grid.npz")); Bt = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "work", "ghsl_built_sdm_grid.npz"))
for y in (2000, 2020): U[f"GISD30_{y}"] = G[f"GISD30_{y}"]; U[f"GHSLbuilt_{y}"] = Bt[f"B_{y}"]
REPS = ["GLC30", "GLCp90", "GLCp300", "GLCp510", "GLCp990", "GHSL100", "GHSLm300", "GHSLm500", "GHSLm1000", "ESA300", "GISD30", "GHSLbuilt"]
TRAJ = [("GLC30", (2000, 2004, 2008, 2012, 2016, 2020)), ("ESA300", (2000, 2004, 2008, 2012, 2016, 2020)), ("GHSL100", (2000, 2005, 2010, 2015, 2020))]
PART = os.path.join(RES, "sdm_species_unmasked_partial2.csv"); t0 = time.time()
rows = pd.read_csv(PART).to_dict("records") if os.path.exists(PART) else []
seen = {r["species"] for r in rows}
for sp in meta.species:
    if sp in seen or sp in DROP: continue
    if time.time() - t0 > 140: pd.DataFrame(rows).to_csv(PART, index=False); print("CONTINUE", len(rows)); sys.exit(0)
    with rasterio.open(os.path.join(UNM, f"Binary{sp}.tif")) as r: a = r.read(1)
    with rasterio.open(os.path.join(SDM_RASTERS, f"{sp}.tif")) as r: b = r.read(1)
    m0 = (b == 1) & A0; m1 = (a == 1) & A1
    h0, h1 = L[m0].sum(), L[m1].sum()
    row = dict(species=sp, habitat_km2=h1, habitat_masked_km2=h0, restored_pct=100 * (h1 - h0) / max(h0, 1e-9))
    for p in REPS:
        row[f"{p}_2000"] = 100 * U[f"{p}_2000"][m1].sum() / h1; row[f"{p}_2020"] = 100 * U[f"{p}_2020"][m1].sum() / h1; row[f"{p}_gain"] = row[f"{p}_2020"] - row[f"{p}_2000"]
    for p, ys in TRAJ:
        for y in ys: row[f"traj_{p}_{y}"] = 100 * U[f"{p}_{y}"][m1].sum() / h1
    rows.append(row)
out = meta.merge(pd.DataFrame(rows), on="species"); out["thr"] = (out.threatStatus == "Threatened").astype(int); out["log_area"] = np.log10(out.habitat_km2)
out.to_csv(os.path.join(RES, "sdm_species_unmasked.csv"), index=False)
print("DONE", len(out), "mask cells", int(mask.sum()), "mask land km2", round(L[mask].sum()), "mask land km2 (half)", round(L[mask & half].sum()), "domain km2", round(L[A1].sum()),
      "median added %", round(out.restored_pct.median(), 1), round(out.restored_pct.quantile(0.9), 1))
for p in ["GLC30", "GHSL100", "ESA300"]: print(p, "urban 2020 km2 in mask", round(U[f"{p}_2020"][mask & half].sum()), "in A0", round(U[f"{p}_2020"][A0].sum()), "in A1", round(U[f"{p}_2020"][A1].sum()))
