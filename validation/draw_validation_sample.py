# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, json
import numpy as np, pandas as pd, rasterio, geopandas as gpd
from pyproj import Transformer
from shapely.geometry import Point, box

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
from config import HARM, MR_HARM, GLC_LATE as GLC, OUT as P26, VAL
MASK = os.path.join(HARM, "mask_glc30.tif")
GHSL = os.path.join(MR_HARM, "GHSL100_2020.tif")
ESA = os.path.join(HARM, "ESA300_2020.tif")
PA = os.path.join(P26, "BGD_PA_Jan2026.geojson")
KBA = os.path.join(P26, "BGD_KBA_2021.geojson")
BAND_2020, GLC_URBAN, ESA_URBAN, GHSL_URBAN = 21, 190, 1, 1
SEED, POOL, CHUNK = 20261125, 1_500_000, 400
ALLOC = {"S000": 250, "S100": 110, "S010": 110, "S001": 110, "S110": 110, "S101": 100, "S011": 100, "S111": 110}
N_DOUBLE = 100

def stratum(g, h, e):
    return np.char.add("S", np.char.add(np.char.add(g.astype(int).astype(str), h.astype(int).astype(str)), e.astype(int).astype(str)))

def test_stratum():
    g = np.array([1, 0, 0, 1, 1]); h = np.array([0, 1, 0, 1, 1]); e = np.array([0, 0, 1, 0, 1])
    assert stratum(g, h, e).tolist() == ["S100", "S010", "S001", "S110", "S111"]

def pool():
    rng = np.random.default_rng(SEED)
    with rasterio.open(MASK) as m:
        W, S, E, N = m.bounds; T = m.transform; H = m.height
    s = rng.uniform(np.sin(np.radians(S)), np.sin(np.radians(N)), POOL)
    lat = np.degrees(np.arcsin(s)); lon = rng.uniform(W, E, POOL)
    row = np.floor((lat - T.f) / T.e).astype(int); col = np.floor((lon - T.c) / T.a).astype(int)
    keep = (row >= 0) & (row < H) & (col >= 0)
    lat, lon, row, col = lat[keep], lon[keep], row[keep], col[keep]
    inside = np.zeros(lat.size, bool); g = np.zeros(lat.size, np.uint16)
    with rasterio.open(MASK) as m, rasterio.open(GLC) as r:
        for r0 in range(0, H, CHUNK):
            sel = (row >= r0) & (row < r0 + CHUNK)
            if not sel.any(): continue
            win = rasterio.windows.Window(0, r0, m.width, min(CHUNK, H - r0))
            mk = m.read(1, window=win); gl = r.read(BAND_2020, window=win)
            inside[sel] = mk[row[sel] - r0, col[sel]] > 0; g[sel] = gl[row[sel] - r0, col[sel]]
    df = pd.DataFrame(dict(lon=lon, lat=lat, glc_code=g))[inside]
    df["glc_urban"] = (df.glc_code == GLC_URBAN).astype(int)
    tr = Transformer.from_crs(4326, "ESRI:54009", always_xy=True)
    x, y = tr.transform(df.lon.values, df.lat.values)
    with rasterio.open(GHSL) as r:
        a = r.read(1); rr, cc = rasterio.transform.rowcol(r.transform, x, y)
        rr = np.clip(rr, 0, r.height - 1); cc = np.clip(cc, 0, r.width - 1); df["ghsl_val"] = a[rr, cc]
    with rasterio.open(ESA) as r:
        a = r.read(1); rr, cc = rasterio.transform.rowcol(r.transform, df.lon.values, df.lat.values); df["esa_val"] = a[rr, cc]
    df["ghsl_urban"] = (df.ghsl_val == GHSL_URBAN).astype(int); df["esa_urban"] = (df.esa_val == ESA_URBAN).astype(int)
    df["stratum"] = stratum(df.glc_urban.values, df.ghsl_urban.values, df.esa_urban.values)
    return df

def zones(pts):
    sites = pd.concat([gpd.read_file(PA).assign(kind="PA"), gpd.read_file(KBA).assign(kind="KBA")])[["kind", "geometry"]].to_crs(32646)
    core = sites.geometry.union_all()
    p = gpd.GeoSeries(gpd.points_from_xy(pts.lon, pts.lat), crs=4326).to_crs(32646)
    d = p.distance(core).values / 1000.0
    return np.select([d == 0, d <= 5, d <= 10, d <= 25], ["core", "0-5 km", "5-10 km", "10-25 km"], "outside")

if __name__ == "__main__":
    test_stratum()
    df = pool()
    area = pd.read_csv(os.path.join(VAL, "land_area_km2.csv")).land_km2.iloc[0] if os.path.exists(os.path.join(VAL, "land_area_km2.csv")) else None
    w = df.stratum.value_counts().rename("pool_n").to_frame(); w["pool_share"] = w.pool_n / w.pool_n.sum()
    rng = np.random.default_rng(SEED + 1); picks = []
    for s, n in ALLOC.items():
        sub = df[df.stratum == s]
        picks.append(sub.sample(n=min(n, len(sub)), random_state=int(rng.integers(1e9))))
    smp = pd.concat(picks).sample(frac=1, random_state=SEED).reset_index(drop=True)
    smp.insert(0, "point_id", [f"P{i+1:04d}" for i in range(len(smp))])
    smp["zone"] = zones(smp)
    smp["double_label"] = 0; smp.loc[smp.sample(n=N_DOUBLE, random_state=SEED + 2).index, "double_label"] = 1
    with rasterio.open(GLC) as r: chk = np.array([v[0] for v in r.sample(zip(smp.lon, smp.lat), indexes=BAND_2020)])
    assert (chk == smp.glc_code.values).all()
    w["sample_n"] = smp.stratum.value_counts(); w.index.name = "stratum"
    w.to_csv(os.path.join(VAL, "strata_weights.csv"))
    smp.to_csv(os.path.join(VAL, "validation_sample_key.csv"), index=False)
    lab = smp[["point_id", "lon", "lat", "double_label"]].copy()
    lab["lon"] = lab.lon.round(6); lab["lat"] = lab.lat.round(6)
    for c in ["built_up", "built_pct_30m", "image_date", "confidence", "notes"]: lab[c] = ""
    lab.to_csv(os.path.join(VAL, "validation_points.csv"), index=False)
    with rasterio.open(MASK) as m: T = m.transform
    c = np.floor((smp.lon.values - T.c) / T.a); r = np.floor((smp.lat.values - T.f) / T.e)
    cells = [box(T.c + ci * T.a, T.f + (ri + 1) * T.e, T.c + (ci + 1) * T.a, T.f + ri * T.e) for ci, ri in zip(c, r)]
    open(os.path.join(VAL, "validation_cells_30m.geojson"), "w").write(gpd.GeoDataFrame(smp[["point_id", "double_label"]], geometry=cells, crs=4326).to_json())
    print(w.to_string()); print(smp.zone.value_counts().to_string()); print(len(smp), "points")
