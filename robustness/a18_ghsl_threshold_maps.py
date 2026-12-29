# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, rasterio
from rasterio.warp import reproject, Resampling
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import HARM, WORK, OUT, GH
GH = GH; CELL = 0.01
THRESH = [0.10, 0.20, 0.225, 0.25, 0.50, 1.00]; YEARS = [2000, 2005, 2010, 2015, 2020]

with rasterio.open(f"{GH}/GHSL_land100.tif") as g: land = g.read(1).astype(bool); T, crs = g.transform, g.crs
rows = []
for y in YEARS:
    with rasterio.open(f"{GH}/GHSL_f1_{y}_builtfrac.tif") as r: f = np.nan_to_num(np.where(land, r.read(1), 0)).astype(np.float32)
    B = f.sum() * CELL
    rows.append(dict(year=y, threshold="any", area_km2=(f > 0).sum() * CELL, built_km2=B, built_inside_km2=B))
    for t in THRESH:
        m = f >= t; rows.append(dict(year=y, threshold=t, area_km2=m.sum() * CELL, built_km2=B, built_inside_km2=f[m].sum() * CELL))
    if y == 2020: f20 = f
d = pd.DataFrame(rows)
d["area_vs_built_pct"] = 100 * (d.area_km2 - d.built_km2) / d.built_km2
d["built_captured_pct"] = 100 * d.built_inside_km2 / d.built_km2
d["built_within_labeled_pct"] = 100 * d.built_inside_km2 / d.area_km2.where(d.area_km2 > 0)
d.to_csv(os.path.join(OUT, "ghsl_threshold_sensitivity_national.csv"), index=False)
print(d.round(2).to_string(index=False))

with rasterio.open(os.path.join(HARM, "LandArea300_GLC30.tif")) as r: shp, ET, ecrs = r.shape, r.transform, r.crs
def to300(a):
    o = np.zeros(shp, np.float32)
    reproject(a.astype(np.float32), o, src_transform=T, src_crs=crs, dst_transform=ET, dst_crs=ecrs, resampling=Resampling.average, src_nodata=None, dst_nodata=np.nan)
    return o
L = to300(land.astype(np.float32)); den = np.where(L > 0, L, np.nan)
g = {"built": to300(f20) / den, "any": to300((f20 > 0) & land) / den}
for t in THRESH: g[f"T{int(round(t * 1000))}"] = to300((f20 >= t) & land) / den
np.savez_compressed(os.path.join(WORK, "ghsl_threshold_maps_2020.npz"), **g)
print({k: float(np.nansum(v * np.nan_to_num(L))) for k, v in g.items()})
