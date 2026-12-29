# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from mr_common import *
from scipy.stats import mannwhitneyu, kruskal
import time
Z = zones_gdf()
tab = pd.read_csv(f"{P26}/Species/species_table.csv")[["id_no", "sci_name", "status_group", "taxon", "range_bgd_share"]]
PART = f"{OUT}/T_zones_ladder_partial.csv"
prev = pd.read_csv(PART) if os.path.exists(PART) else pd.DataFrame(columns=["product", "year"])
zrows, srows = ([prev] if len(prev) else []), []
done = set(zip(prev["product"], prev["year"]))

def run(label, yr, urban_bool, land_bool, T, shape, crs, cell_area, frac=None, do_species=False):
    if (label, yr) in done: return
    t0 = time.time()
    z = zonal_share(Z, T, shape, crs, urban_bool, land_bool, cell_area); z["product"] = label; z["year"] = yr; zrows.append(z)
    msg = f"  {label} {yr}: PA core {z[(z.feature_type=='PA')&(z.zone=='core')].urban_pct.iloc[0]:.3f}  PA 5-10 {z[(z.feature_type=='PA')&(z.zone=='r5_10')].urban_pct.iloc[0]:.2f}"
    if do_species:
        s = species_share(sp, T, shape, crs, urban_bool, land_bool, cell_area, frac); s["product"] = label; s["year"] = yr; srows.append(s)
        msg += f"  species median {s.urban_maj_pct.median():.2f}"
        pd.concat(srows).to_csv(f"{OUT}/T_species_ladder_partial.csv", index=False)
    pd.concat(zrows).to_csv(f"{OUT}/T_zones_ladder_partial.csv", index=False)
    print(msg + f"  {time.time()-t0:.0f}s", flush=True)

for yr in [2000, 2020]:
    if ("GLC 30 m", yr) not in done:
        t30 = pd.read_csv(f"{P26}/Tables/pa_kba_zonal_GLC30.csv"); t30 = t30[(t30.feature_id.astype(str) == "ALL") & (t30.year == yr)]
        L = t30.groupby(["feature_type", "zone"]).area_km2.sum(); U = t30[t30.class_id == 1].groupby(["feature_type", "zone"]).area_km2.sum()
        z = pd.DataFrame(dict(land_km2=L, urban_km2=U)).reset_index(); z["urban_pct"] = 100 * z.urban_km2 / z.land_km2; z["product"] = "GLC 30 m"; z["year"] = yr; zrows.append(z)
        pd.concat(zrows).to_csv(PART, index=False)
    for f in [3, 10, 17, 33]:
        with rasterio.open(f"{OUT}/GLC_f{f}_{yr}_class.tif") as r: cls = r.read(1); T = r.transform; crs = r.crs
        with rasterio.open(f"{OUT}/GLC_f{f}_{yr}_urbfrac.tif") as r: fr = r.read(1)
        with rasterio.open(f"{OUT}/GLC_f{f}_landfrac.tif") as r: lf = r.read(1)
        px = row_areas_km2(T, *cls.shape).astype(np.float32)
        cell_area = (px[:, None] * lf).astype(np.float32)
        run(f"GLC {FACTORS[f]} majority", yr, cls == 1, lf > 0, T, cls.shape, crs, cell_area, frac=fr)
    with rasterio.open(f"{OUT}/GHSL_f1_{yr}_builtfrac.tif") as r: fr = r.read(1); T = r.transform; crs = r.crs
    with rasterio.open(f"{OUT}/GHSL_land100.tif") as r: land = r.read(1).astype(bool)
    ca = np.full(fr.shape, 0.01, dtype=np.float32)
    run("GHSL 100 m built>=0.2", yr, fr >= T_GHSL, land, T, fr.shape, crs, ca, frac=fr)
    with rasterio.open(f"{OUT}/GHSL_f3_{yr}_majcat20.tif") as r: mj = r.read(1).astype(bool); T3 = r.transform
    with rasterio.open(f"{OUT}/GHSL_f3_landfrac.tif") as r: lf3 = r.read(1)
    with rasterio.open(f"{OUT}/GHSL_f3_{yr}_meanfrac.tif") as r: mf3 = r.read(1)
    run("GHSL 300 m majority", yr, mj, lf3 > 0, T3, mj.shape, crs, (0.09 * lf3).astype(np.float32), frac=mf3)

zz = pd.concat(zrows); zz.to_csv(f"{OUT}/T_zones_ladder.csv", index=False); print("DONE")
