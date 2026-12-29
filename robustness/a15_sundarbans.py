# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, geopandas as gpd, rasterio
from rasterio.features import rasterize
from rasterio.windows import from_bounds
from rasterio.mask import mask
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "pipeline"))
from common import *
from config import MR_HARM, RES
UTM = 32646; K = NCLASS + 1
pa = gpd.read_file(PA_SHP).to_crs(4326)
su = pa[pa.NAME_ENG.str.contains("Sundarban", case=False)].to_crs(UTM).geometry.make_valid().union_all().buffer(0)
allc = pa.to_crs(UTM).geometry.make_valid().union_all()
zs = [("core", su)] + [(n, su.buffer(d1).difference(su.buffer(d0) if d0 > 0 else su).difference(allc)) for n, d0, d1 in [("r0_5", 0, 5000), ("r5_10", 5000, 10000), ("r10_25", 10000, 25000)]]
zdf = gpd.GeoDataFrame(dict(zone=[z[0] for z in zs]), geometry=[z[1] for z in zs], crs=UTM).to_crs(4326)
rows = []
with rasterio.open(os.path.join(HARM, "GLC30_2020.tif")) as r:
    win = from_bounds(*zdf.total_bounds, transform=r.transform).round_offsets().round_lengths(); wt = r.window_transform(win)
    h, w = int(win.height), int(win.width)
    zid = rasterize([(g, i + 1) for i, g in enumerate(zdf.geometry)], out_shape=(h, w), transform=wt, fill=0, dtype="uint8")
    Wg = np.repeat(row_areas_km2(wt, h, w), w).reshape(h, w)
for yr in [2000, 2004, 2008, 2012, 2016, 2020]:
    with rasterio.open(os.path.join(HARM, f"GLC30_{yr}.tif")) as r: a = r.read(1, window=win).astype(np.int64)
    acc = np.bincount((zid.astype(np.int64) * K + a).ravel(), weights=Wg.ravel(), minlength=5 * K)
    for zi, zn in enumerate(zdf.zone):
        row = acc[(zi + 1) * K:(zi + 2) * K]; rows.append(dict(dataset="GLC30", zone=zn, year=yr, land_km2=row[1:].sum(), urban_km2=row[1], urban_pct=100 * row[1] / row[1:].sum()))
for yr in [2000, 2004, 2008, 2012, 2016, 2020]:
    for _, z in zdf.iterrows():
        with rasterio.open(os.path.join(HARM, "LandArea300_ESA300.tif")) as r: la, _ = mask(r, [z.geometry], crop=True, nodata=0)
        with rasterio.open(os.path.join(HARM, f"UrbanFrac300_ESA300_{yr}.tif")) as r: uf, _ = mask(r, [z.geometry], crop=True, nodata=0)
        la = np.where(la[0] > 0, la[0], 0); uf = np.clip(uf[0], 0, 1); rows.append(dict(dataset="ESA300", zone=z.zone, year=yr, land_km2=la.sum(), urban_km2=(la * uf).sum(), urban_pct=100 * (la * uf).sum() / la.sum()))
with rasterio.open(os.path.join(MR_HARM, "GHSL100_2020.tif")) as r: crs = r.crs
zm = zdf.to_crs(crs)
for yr in [2000, 2005, 2010, 2015, 2020]:
    for _, z in zm.iterrows():
        with rasterio.open(os.path.join(MR_HARM, f"GHSL100_{yr}.tif")) as r: a, _ = mask(r, [z.geometry], crop=True, nodata=0)
        a = a[0]; rows.append(dict(dataset="GHSL100", zone=z.zone, year=yr, land_km2=(a > 0).sum() * 0.01, urban_km2=(a == 1).sum() * 0.01, urban_pct=100 * (a == 1).sum() / (a > 0).sum()))
d = pd.DataFrame(rows); d.to_csv(os.path.join(RES, "sundarbans_buffers.csv"), index=False)
print(d[d.year == 2020].pivot_table(index="zone", columns="dataset", values="urban_pct").round(3))
