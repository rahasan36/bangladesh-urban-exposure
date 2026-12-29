# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, rasterio, geopandas as gpd
from rasterio.features import rasterize
from rasterio.warp import reproject, Resampling
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import HARM, PA, KBA, SDM_RASTERS, WORK, OUT, REPO, GH
sys.path.insert(0, os.path.join(REPO, "sdm"))
from gistar import gistar

GH = GH
THRESH = [0.1, 0.2, 0.225, 0.25, 0.5]; YEARS = [2000, 2020]; UTM = 32646; CELL = 0.01
BUFFERS = [("r0_5", 0, 5000), ("r5_10", 5000, 10000), ("r10_25", 10000, 25000)]

def zones():
    pa = gpd.read_file(PA).to_crs(UTM).rename(columns={"NAME_ENG": "name"}); pa["ft"] = "PA"
    kb = gpd.read_file(KBA).to_crs(UTM).rename(columns={"IntName": "name"}); kb["ft"] = "KBA"
    f = pd.concat([pa[["ft", "name", "geometry"]], kb[["ft", "name", "geometry"]]], ignore_index=True); f["geometry"] = f.geometry.make_valid()
    out = []
    for t in ("PA", "KBA"):
        g = f[f.ft == t].geometry.union_all(); out.append((t, "ALL", "core", g))
        for n, d0, d1 in BUFFERS: out.append((t, "ALL", n, g.buffer(d1).difference(g.buffer(d0) if d0 > 0 else g)))
    for _, r in f.iterrows(): out.append((r.ft, r["name"], "core", r.geometry))
    return gpd.GeoDataFrame(out, columns=["ft", "name", "zone", "geometry"], crs=UTM)

def stage_zones():
    with rasterio.open(f"{GH}/GHSL_land100.tif") as r: land = r.read(1).astype(bool); T = r.transform; crs = r.crs
    fr = {y: rasterio.open(f"{GH}/GHSL_f1_{y}_builtfrac.tif").read(1) for y in YEARS}
    z = zones().to_crs(crs); rows = []
    for _, q in z.iterrows():
        m = rasterize([(q.geometry, 1)], out_shape=land.shape, transform=T, fill=0, dtype="uint8").astype(bool) & land
        if not m.any(): m = rasterize([(q.geometry, 1)], out_shape=land.shape, transform=T, fill=0, dtype="uint8", all_touched=True).astype(bool) & land
        for y in YEARS:
            v = fr[y][m]
            for t in THRESH: rows.append(dict(ft=q.ft, name=q["name"], zone=q.zone, year=y, T=t, land_km2=m.sum() * CELL, urban_km2=(v >= t).sum() * CELL))
    d = pd.DataFrame(rows); d["pct"] = 100 * d.urban_km2 / d.land_km2; d.to_csv(f"{OUT}/ghsl_thresholds_zones.csv", index=False)

def stage_grid():
    ref = rasterio.open(os.path.join(SDM_RASTERS, "irreplacecable_areas_up2.tif"))
    with rasterio.open(os.path.join(HARM, "LandArea300_GLC30.tif")) as r: land300 = np.where(r.read(1) < 0, 0, r.read(1)); et, ecrs = r.transform, r.crs
    with rasterio.open(f"{GH}/GHSL_land100.tif") as r: land = r.read(1).astype(bool); src = r
    res = {}
    for y in YEARS:
        with rasterio.open(f"{GH}/GHSL_f1_{y}_builtfrac.tif") as r: fr = r.read(1)
        for t in THRESH:
            f300 = np.zeros(land300.shape, np.float32)
            reproject(((fr >= t) & land).astype(np.float32), f300, src_transform=src.transform, src_crs=src.crs, dst_transform=et, dst_crs=ecrs, resampling=Resampling.average)
            o = np.zeros(ref.shape, np.float64)
            reproject(np.clip(f300, 0, None).astype(np.float64) * land300, o, src_transform=et, src_crs=ecrs, dst_transform=ref.transform, dst_crs=ref.crs, resampling=Resampling.sum)
            res[f"T{int(round(t*100))}_{y}"] = o
    np.savez_compressed(f"{WORK}/ghsl_thresholds_sdm_grid.npz", **res)

def stage_species():
    z = np.load(f"{WORK}/urban_sdm_grid.npz"); L, CA = z["L"], z["CA"]; nval = np.load(f"{WORK}/nval.npy"); irr = np.load(f"{WORK}/irr.npy")
    meta = pd.read_csv(os.path.join(SDM_RASTERS, "targetRepresentation_taxonomicDetails_up3.csv"))
    A = (nval == len(meta)) & (irr > -1e30) & (L / CA > 0.5)
    G = np.load(f"{WORK}/ghsl_thresholds_sdm_grid.npz"); keys = G.files; U = {k: G[k] for k in keys}
    rows = []
    for sp, ts in zip(meta.species, meta.threatStatus):
        with rasterio.open(os.path.join(SDM_RASTERS, f"{sp}.tif")) as r: m = (r.read(1) == 1) & A
        h = L[m].sum()
        if h <= 0: continue
        row = dict(species=sp, threatStatus=ts, habitat_km2=h)
        for k in keys: row[k] = 100 * U[k][m].sum() / h
        rows.append(row)
    pd.DataFrame(rows).to_csv(f"{OUT}/ghsl_thresholds_species.csv", index=False)

def stage_hotspots():
    z = np.load(f"{WORK}/urban_sdm_grid.npz"); L, CA = z["L"], z["CA"]; nval = np.load(f"{WORK}/nval.npy"); irr = np.load(f"{WORK}/irr.npy")
    rt = np.load(f"{WORK}/rich_t.npy").astype(float); A = (nval == 1098) & (irr > -1e30) & (L / CA > 0.5)
    G = np.load(f"{WORK}/ghsl_thresholds_sdm_grid.npz"); RH = (gistar(np.where(A, rt, 0.0), A) > 2.58) & A; IH = A & (irr >= 1)
    rows = []
    for t in THRESH:
        k = f"T{int(round(t*100))}"; g = G[f"{k}_2020"] - G[f"{k}_2000"]; UH = (gistar(g, A) > 2.58) & A
        rows.append(dict(T=t, national_2000=G[f"{k}_2000"].sum(), national_2020=G[f"{k}_2020"].sum(), hotspot_km2=L[UH].sum(),
                         irr_ratio=(L[UH & IH].sum() / L[UH].sum()) / (L[IH].sum() / L[A].sum()), rich_ratio=(L[UH & RH].sum() / L[UH].sum()) / (L[RH].sum() / L[A].sum())))
    pd.DataFrame(rows).to_csv(f"{OUT}/ghsl_thresholds_hotspots.csv", index=False); print(pd.DataFrame(rows).round(3).to_string(index=False))

if __name__ == "__main__":
    {"zones": stage_zones, "grid": stage_grid, "species": stage_species, "hotspots": stage_hotspots}[sys.argv[1]]()
