# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, rasterio
from rasterio.features import rasterize
from rasterio.warp import reproject, Resampling
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import HARM, WORK, OUT, SDM_RASTERS, REPO, GH
from a02_ghsl_thresholds import zones
from a05_hotspot_null import ratio
sys.path.insert(0, os.path.join(REPO, "sdm"))
from gistar import gistar
GH = GH; CELL = 0.01

def stage_grid():
    with rasterio.open(f"{GH}/GHSL_land100.tif") as g: land = g.read(1).astype(bool); T = g.transform; crs = g.crs
    with rasterio.open(os.path.join(HARM, "LandArea300_GLC30.tif")) as r: land300 = np.where(r.read(1) < 0, 0, r.read(1)); ET, ecrs = r.transform, r.crs
    with rasterio.open(os.path.join(HARM, "UrbanFrac300_ESA300_2020.tif")) as r: esa20 = (np.clip(r.read(1), 0, None) * land300).sum()
    with rasterio.open(os.path.join(HARM, "UrbanFrac300_ESA300_2000.tif")) as r: esa00 = (np.clip(r.read(1), 0, None) * land300).sum()
    ref = rasterio.open(os.path.join(SDM_RASTERS, "irreplacecable_areas_up2.tif"))
    z = zones().to_crs(crs); z = z[z.name == "ALL"]; nat, zr, grids = [], [], {}
    for y, esa in ((2000, esa00), (2020, esa20)):
        with rasterio.open(f"{GH}/GHSL_f1_{y}_builtfrac.tif") as r: f = np.where(land, r.read(1), 0).astype(np.float32)
        F = np.zeros(land300.shape, np.float32)
        reproject(f, F, src_transform=T, src_crs=crs, dst_transform=ET, dst_crs=ecrs, resampling=Resampling.average)
        native = f.sum() * CELL; fr = (F * land300).sum(); maj = ((F > 0.5) * land300).sum()
        nat.append(dict(year=y, built_km2=native, frac300_km2=fr, majority300_km2=maj, esa_km2=esa, aggregation_km2=maj - fr, product_km2=esa - maj, aggregation_share=100 * (maj - fr) / (esa - fr), retained_pct=100 * maj / native))
        for _, q in z.iterrows():
            m = rasterize([(q.geometry, 1)], out_shape=land.shape, transform=T, fill=0, dtype="uint8").astype(bool) & land
            zr.append(dict(year=y, feature_type=q.ft, zone=q.zone, pct=100 * f[m].sum() / m.sum()))
        o = np.zeros(ref.shape, np.float64)
        reproject((F * land300).astype(np.float64), o, src_transform=ET, src_crs=ecrs, dst_transform=ref.transform, dst_crs=ref.crs, resampling=Resampling.sum); grids[f"B_{y}"] = o
    pd.DataFrame(nat).to_csv(os.path.join(OUT, "ghsl_built_national.csv"), index=False); print(pd.DataFrame(nat).round(1).to_string(index=False))
    zd = pd.DataFrame(zr); zd.to_csv(os.path.join(OUT, "ghsl_built_zones.csv"), index=False); print(zd.pivot_table(index=["feature_type", "zone"], columns="year", values="pct").round(3).to_string())
    np.savez_compressed(os.path.join(WORK, "ghsl_built_sdm_grid.npz"), **grids)

def stage_species_hotspots():
    z = np.load(f"{WORK}/urban_sdm_grid.npz"); L, CA = z["L"], z["CA"]; nval = np.load(f"{WORK}/nval.npy"); irr = np.load(f"{WORK}/irr.npy")
    meta = pd.read_csv(os.path.join(SDM_RASTERS, "targetRepresentation_taxonomicDetails_up3.csv")); A = (nval == len(meta)) & (irr > -1e30) & (L / CA > 0.5)
    G = np.load(f"{WORK}/ghsl_built_sdm_grid.npz"); rows = []
    for sp, ts in zip(meta.species, meta.threatStatus):
        with rasterio.open(os.path.join(SDM_RASTERS, f"{sp}.tif")) as r: m = (r.read(1) == 1) & A
        h = L[m].sum()
        if h <= 0: continue
        rows.append(dict(species=sp, threatStatus=ts, s2000=100 * G["B_2000"][m].sum() / h, s2020=100 * G["B_2020"][m].sum() / h))
    d = pd.DataFrame(rows); d["gain"] = d.s2020 - d.s2000; d.to_csv(os.path.join(OUT, "ghsl_built_species.csv"), index=False)
    th, nt = d[d.threatStatus == "Threatened"], d[d.threatStatus == "Non-threatened"]
    print(dict(median=round(d.s2020.median(), 2), above=[int((d.s2020 > t).sum()) for t in (0.5, 1, 2, 3)], thr_above1=int((th.s2020 > 1).sum()), med_thr=round(th.s2020.median(), 2), med_non=round(nt.s2020.median(), 2),
               p_share=stats.mannwhitneyu(th.s2020, nt.s2020).pvalue, p_gain=stats.mannwhitneyu(th.gain, nt.gain).pvalue))
    rt = np.load(f"{WORK}/rich_t.npy").astype(float); g = G["B_2020"] - G["B_2000"]; UH = (gistar(g, A) > 2.58) & A
    IH = A & (irr >= 1); RH = (gistar(np.where(A, rt, 0.0), A) > 2.58) & A
    rng = np.random.default_rng(20261125); Hh, Ww = A.shape; shifts = []
    while len(shifts) < 999:
        dy, dx = int(rng.integers(0, Hh)), int(rng.integers(0, Ww))
        if min(dy, Hh - dy) ** 2 + min(dx, Ww - dx) ** 2 >= 400: shifts.append((dy, dx))
    out = []
    for sn, S in (("irreplaceability>=1", IH), ("threatened richness hotspots", RH)):
        obs = ratio(UH, S, A, L); null = np.array([ratio(UH, np.roll(S, s, axis=(0, 1)), A, L) for s in shifts])
        out.append(dict(surface=sn, hotspot_km2=L[UH].sum(), gain_km2=g[A].sum(), observed=obs, null_p95=np.percentile(null, 95), p_greater=(1 + (null >= obs).sum()) / 1000))
    pd.DataFrame(out).to_csv(os.path.join(OUT, "ghsl_built_hotspots.csv"), index=False); print(pd.DataFrame(out).round(3).to_string(index=False))

if __name__ == "__main__":
    {"grid": stage_grid, "species": stage_species_hotspots}[sys.argv[1]]()
