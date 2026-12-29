# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, rasterio
from rasterio.warp import reproject, Resampling
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import HARM, SDM_RASTERS, WORK, OUT, REPO
MR_HARM = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "multires", "Harmonized")
sys.path.insert(0, os.path.join(REPO, "sdm"))
from gistar import gistar

SER = {"GLC30": (HARM, [2000, 2004, 2008, 2012, 2016, 2020]), "ESA300": (HARM, [2000, 2004, 2008, 2012, 2016, 2020]), "GHSL100": (MR_HARM, [2000, 2005, 2010, 2015, 2020])}
VERSION = {2000: "CCI v2.0.7", 2004: "CCI v2.0.7", 2008: "CCI v2.0.7", 2012: "CCI v2.0.7", 2016: "C3S v2.1.1", 2020: "C3S v2.1.1"}
WINDOWS = {"GLC30": [(2000, 2020), (2000, 2012), (2012, 2020)], "ESA300": [(2000, 2020), (2000, 2012), (2016, 2020)], "GHSL100": [(2000, 2020), (2000, 2010), (2010, 2020)]}

if __name__ == "__main__":
    ref = rasterio.open(os.path.join(SDM_RASTERS, "irreplacecable_areas_up2.tif"))
    with rasterio.open(os.path.join(HARM, "LandArea300_GLC30.tif")) as r: land300 = np.where(r.read(1) < 0, 0, r.read(1)); src = r
    def to_grid(a):
        o = np.zeros(ref.shape, np.float64)
        reproject(a, o, src_transform=src.transform, src_crs=src.crs, dst_transform=ref.transform, dst_crs=ref.crs, resampling=Resampling.sum); return o
    U, nat = {}, []
    for p, (d, ys) in SER.items():
        for y in ys:
            with rasterio.open(os.path.join(d, f"UrbanFrac300_{p}_{y}.tif")) as r: f = np.clip(r.read(1), 0, None).astype(np.float64) * land300
            nat.append(dict(product=p, year=y, urban_km2=f.sum(), version=VERSION.get(y) if p == "ESA300" else "")); U[(p, y)] = to_grid(f)
    n = pd.DataFrame(nat).sort_values(["product", "year"])
    n["growth_km2_per_yr"] = n.groupby("product").urban_km2.diff() / n.groupby("product").year.diff()
    n["growth_pct_per_yr"] = 100 * n.groupby("product").urban_km2.pct_change() / n.groupby("product").year.diff()
    n.to_csv(f"{OUT}/esa_versions_national.csv", index=False); print(n.round(2).to_string(index=False))
    z = np.load(f"{WORK}/urban_sdm_grid.npz"); L, CA = z["L"], z["CA"]; nval = np.load(f"{WORK}/nval.npy"); irr = np.load(f"{WORK}/irr.npy")
    rt = np.load(f"{WORK}/rich_t.npy").astype(float); A = (nval == 1098) & (irr > -1e30) & (L / CA > 0.5)
    RH = (gistar(np.where(A, rt, 0.0), A) > 2.58) & A; IH = A & (irr >= 1); base = {}
    rows = []
    for p, wins in WINDOWS.items():
        for y0, y1 in wins:
            g = U[(p, y1)] - U[(p, y0)]; UH = (gistar(g, A) > 2.58) & A
            if (y0, y1) == (2000, 2020): base[p] = UH
            rows.append(dict(product=p, window=f"{y0}-{y1}", gain_km2=g[A].sum(), hotspot_km2=L[UH].sum(),
                             irr_ratio=(L[UH & IH].sum() / L[UH].sum()) / (L[IH].sum() / L[A].sum()),
                             rich_ratio=(L[UH & RH].sum() / L[UH].sum()) / (L[RH].sum() / L[A].sum()),
                             jaccard_vs_2000_2020=(UH & base[p]).sum() / (UH | base[p]).sum()))
    h = pd.DataFrame(rows); h.to_csv(f"{OUT}/esa_versions_hotspots.csv", index=False); print(h.round(3).to_string(index=False))
