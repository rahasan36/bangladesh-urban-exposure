# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, rasterio
from rasterio.warp import reproject, Resampling
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import HARM, WORK, OUT, SDM_RASTERS, REPO
sys.path.insert(0, os.path.join(REPO, "sdm"))
from gistar import gistar
from a05_hotspot_null import ratio
ZH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "pipeline", "Harmonized")
CH = 2000

def rowkm2(T, H):
    R = 6371.0072; lat = T.f + T.e * np.arange(H + 1)
    return R ** 2 * np.radians(T.a) * np.abs(np.sin(np.radians(lat[:-1])) - np.sin(np.radians(lat[1:])))

def test_binning():
    T = rasterio.transform.from_origin(0, 1, 0.1, 0.1); E = rasterio.transform.from_origin(0, 1, 0.5, 0.5)
    lat = T.f + T.e * (np.arange(10) + 0.5); er = np.floor((lat - E.f) / E.e).astype(int)
    assert er.tolist() == [0] * 5 + [1] * 5

def stage_grid():
    test_binning()
    with rasterio.open(os.path.join(HARM, "UrbanFrac300_ESA300_2020.tif")) as e: ET, EH, EW, ecrs = e.transform, e.height, e.width, e.crs
    with rasterio.open(os.path.join(WORK, "gisd30_on_glc30.tif")) as g, rasterio.open(os.path.join(ZH, "zones_PA_GLC30.tif")) as zp, rasterio.open(os.path.join(ZH, "zones_KBA_GLC30.tif")) as zk:
        T, H, W = g.transform, g.height, g.width; rk = rowkm2(T, H)
        lon = T.c + T.a * (np.arange(W) + 0.5); ec = np.floor((lon - ET.c) / ET.a).astype(np.int64)
        acc = {k: np.zeros(EH * EW) for k in ("land", "u00", "u20")}; zacc = {}
        for r0 in range(0, H, CH):
            n = min(CH, H - r0); win = rasterio.windows.Window(0, r0, W, n); a = g.read(1, window=win)
            lat = T.f + T.e * (np.arange(r0, r0 + n) + 0.5); er = np.floor((lat - ET.f) / ET.e).astype(np.int64)
            idx = (er[:, None] * EW + ec[None, :]); w = np.repeat(rk[r0:r0 + n][:, None], W, axis=1)
            land = a != 255; u00 = (a >= 1) & (a <= 4); u20 = (a >= 1) & (a <= 8)
            for k, m in (("land", land), ("u00", u00), ("u20", u20)): acc[k] += np.bincount(idx[m], w[m], EH * EW)
            for ft, zr in (("PA", zp), ("KBA", zk)):
                z = zr.read(1, window=win)
                for k, m in (("land", land), ("u00", u00), ("u20", u20)):
                    zacc[(ft, k)] = zacc.get((ft, k), 0) + np.bincount(z[m].astype(np.int64), w[m], 5)
    names = {1: "core", 2: "r0_5", 3: "r5_10", 4: "r10_25"}
    rows = [dict(feature_type=ft, zone=names[i], land_km2=zacc[(ft, "land")][i], pct2000=100 * zacc[(ft, "u00")][i] / zacc[(ft, "land")][i], pct2020=100 * zacc[(ft, "u20")][i] / zacc[(ft, "land")][i]) for ft in ("PA", "KBA") for i in range(1, 5)]
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "gisd30_zones.csv"), index=False); print(pd.DataFrame(rows).round(3).to_string(index=False))
    F = {k: (acc[k] / np.where(acc["land"] > 0, acc["land"], 1)).reshape(EH, EW) for k in ("u00", "u20")}
    with rasterio.open(os.path.join(HARM, "LandArea300_GLC30.tif")) as r: land300 = np.where(r.read(1) < 0, 0, r.read(1))
    with rasterio.open(os.path.join(HARM, "UrbanFrac300_ESA300_2020.tif")) as r: esa20 = np.clip(r.read(1), 0, None) * land300
    with rasterio.open(os.path.join(HARM, "UrbanFrac300_ESA300_2000.tif")) as r: esa00 = np.clip(r.read(1), 0, None) * land300
    nat = []
    for y, k, esa in ((2000, "u00", esa00), (2020, "u20", esa20)):
        native = acc[k].sum(); frac = (F[k] * land300).sum(); maj = ((F[k] > 0.5) * land300).sum(); e_ = esa.sum()
        nat.append(dict(year=y, native_km2=native, frac300_km2=frac, majority300_km2=maj, esa_km2=e_, aggregation_km2=maj - frac, product_km2=e_ - maj, aggregation_share=100 * (maj - frac) / (e_ - frac), retained_pct=100 * maj / native))
    pd.DataFrame(nat).to_csv(os.path.join(OUT, "gisd30_national.csv"), index=False); print(pd.DataFrame(nat).round(1).to_string(index=False))
    ref = rasterio.open(os.path.join(SDM_RASTERS, "irreplacecable_areas_up2.tif")); res = {}
    for y, k in ((2000, "u00"), (2020, "u20")):
        o = np.zeros(ref.shape, np.float64)
        reproject((F[k] * land300).astype(np.float64), o, src_transform=ET, src_crs=ecrs, dst_transform=ref.transform, dst_crs=ref.crs, resampling=Resampling.sum); res[f"GISD30_{y}"] = o
    np.savez_compressed(os.path.join(WORK, "gisd30_sdm_grid.npz"), **res)

def stage_species():
    from scipy import stats
    z = np.load(f"{WORK}/urban_sdm_grid.npz"); L, CA = z["L"], z["CA"]; nval = np.load(f"{WORK}/nval.npy"); irr = np.load(f"{WORK}/irr.npy")
    meta = pd.read_csv(os.path.join(SDM_RASTERS, "targetRepresentation_taxonomicDetails_up3.csv")); A = (nval == len(meta)) & (irr > -1e30) & (L / CA > 0.5)
    G = np.load(f"{WORK}/gisd30_sdm_grid.npz"); rows = []
    for sp, ts in zip(meta.species, meta.threatStatus):
        with rasterio.open(os.path.join(SDM_RASTERS, f"{sp}.tif")) as r: m = (r.read(1) == 1) & A
        h = L[m].sum()
        if h <= 0: continue
        rows.append(dict(species=sp, threatStatus=ts, habitat_km2=h, s2000=100 * G["GISD30_2000"][m].sum() / h, s2020=100 * G["GISD30_2020"][m].sum() / h))
    d = pd.DataFrame(rows); d["gain"] = d.s2020 - d.s2000; d.to_csv(os.path.join(OUT, "gisd30_species.csv"), index=False)
    th, nt = d[d.threatStatus == "Threatened"], d[d.threatStatus == "Non-threatened"]
    print(dict(n=len(d), median=d.s2020.median(), above1=(d.s2020 > 1).sum(), thr_above1=(th.s2020 > 1).sum(), med_thr=th.s2020.median(), med_non=nt.s2020.median(),
               p_share=stats.mannwhitneyu(th.s2020, nt.s2020).pvalue, p_gain=stats.mannwhitneyu(th.gain, nt.gain).pvalue, thresholds={t: int((d.s2020 > t).sum()) for t in (0.5, 1, 2, 3)}))

def stage_hotspots():
    z = np.load(f"{WORK}/urban_sdm_grid.npz"); L, CA = z["L"], z["CA"]; nval = np.load(f"{WORK}/nval.npy"); irr = np.load(f"{WORK}/irr.npy")
    rt = np.load(f"{WORK}/rich_t.npy").astype(float); A = (nval == 1098) & (irr > -1e30) & (L / CA > 0.5)
    G = np.load(f"{WORK}/gisd30_sdm_grid.npz"); g = G["GISD30_2020"] - G["GISD30_2000"]; UH = (gistar(g, A) > 2.58) & A
    IH = A & (irr >= 1); RH = (gistar(np.where(A, rt, 0.0), A) > 2.58) & A
    rng = np.random.default_rng(20261125); Hh, Ww = A.shape; shifts = []
    while len(shifts) < 999:
        dy, dx = int(rng.integers(0, Hh)), int(rng.integers(0, Ww))
        if min(dy, Hh - dy) ** 2 + min(dx, Ww - dx) ** 2 >= 400: shifts.append((dy, dx))
    out = []
    for sn, S in (("irreplaceability>=1", IH), ("threatened richness hotspots", RH)):
        obs = ratio(UH, S, A, L); null = np.array([ratio(UH, np.roll(S, s, axis=(0, 1)), A, L) for s in shifts])
        out.append(dict(surface=sn, hotspot_km2=L[UH].sum(), gain_km2=g[A].sum(), observed=obs, null_p95=np.percentile(null, 95), p_greater=(1 + (null >= obs).sum()) / 1000))
    pd.DataFrame(out).to_csv(os.path.join(OUT, "gisd30_hotspots.csv"), index=False); print(pd.DataFrame(out).round(3).to_string(index=False))

if __name__ == "__main__":
    {"grid": stage_grid, "species": stage_species, "hotspots": stage_hotspots}[sys.argv[1]]()
