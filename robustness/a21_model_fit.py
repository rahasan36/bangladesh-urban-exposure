# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, rasterio
from rasterio.transform import rowcol
from rcfg import SDM_RASTERS, OUT
UNM = UNM
REC = REC
meta = pd.read_csv(os.path.join(SDM_RASTERS, "targetRepresentation_taxonomicDetails_up3.csv"))
rec = pd.read_csv(REC)
with rasterio.open(os.path.join(UNM, f"Binary{meta.species.iloc[0]}.tif")) as r: T = r.transform; ref = r.read(1); nd = r.nodata
valid = ref != nd
rng = np.random.default_rng(20261127); vr, vc = np.nonzero(valid); k = rng.choice(vr.size, 10000, replace=False); br, bc = vr[k], vc[k]
rows = []
for i, sp in enumerate(meta.species):
    d = rec[rec.species == sp]; rr, cc = rowcol(T, d.decimalLongitude.to_numpy(), d.decimalLatitude.to_numpy()); rr, cc = np.asarray(rr), np.asarray(cc)
    ok = (rr >= 0) & (rr < valid.shape[0]) & (cc >= 0) & (cc < valid.shape[1]); rr, cc = rr[ok], cc[ok]; inv = valid[rr, cc]
    out = dict(species=sp, records=len(d), records_in_extent=int(inv.sum()))
    for lab, path in [("unmasked", os.path.join(UNM, f"Binary{sp}.tif")), ("masked", os.path.join(SDM_RASTERS, f"{sp}.tif"))]:
        with rasterio.open(path) as r: a = r.read(1); a = np.where(a == r.nodata, 0, a) if lab == "masked" else a
        h = (a == 1)
        sens = h[rr, cc][inv].mean() if inv.any() else np.nan; spec = 1 - h[br, bc].mean()
        out.update({f"{lab}_sensitivity": sens, f"{lab}_specificity": spec, f"{lab}_tss": sens + spec - 1, f"{lab}_prevalence": h[valid].mean()})
    rows.append(out)
    if i % 200 == 0: print(i, flush=True)
f = pd.DataFrame(rows); f.to_csv(os.path.join(OUT, "sdm_model_fit.csv"), index=False)
print(f.describe().round(3).to_string())
