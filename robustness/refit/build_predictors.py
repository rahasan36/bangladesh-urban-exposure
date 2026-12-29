# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import sys, numpy as np, rasterio
from rasterio.warp import reproject, Resampling
from rasterio.merge import merge
TPL, WC33, WC34, OUTD = sys.argv[1:5]
LC = "/vsicurl/https://zenodo.org/api/records/3939050/files/PROBAV_LC100_global_v3.0.1_2019-nrt_Discrete-Classification-map_EPSG-4326.tif/content"
with rasterio.open(TPL) as t: prof = t.profile; valid = t.read(1) != t.nodata; dst_tr, crs, H, W = t.transform, t.crs, t.height, t.width
prof.update(dtype="float32", nodata=-9999, count=1, compress="lzw")
srcs = [rasterio.open(WC33), rasterio.open(WC34)]
for b in [1, 3, 9, 11, 14, 15, 17, 18]:
    mos, tr = merge(srcs, indexes=[b], bounds=(87.5, 20.0, 93.5, 27.2))
    out = np.full((H, W), np.nan, "float32")
    reproject(mos[0].astype("float32"), out, src_transform=tr, src_crs=srcs[0].crs, src_nodata=srcs[0].nodata, dst_transform=dst_tr, dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.bilinear)
    out[~valid | np.isnan(out)] = -9999
    with rasterio.open(f"{OUTD}/bio{b}.tif", "w", **prof) as o: o.write(out, 1)
    print("bio", b, np.nanmin(np.where(out == -9999, np.nan, out)), np.nanmax(np.where(out == -9999, np.nan, out)), flush=True)
with rasterio.open(LC) as s:
    win = rasterio.windows.from_bounds(87.9, 20.6, 92.8, 26.8, s.transform)
    a = s.read(1, window=win); tr = s.window_transform(win)
    out = np.zeros((H, W), "float32")
    reproject(a, out, src_transform=tr, src_crs=s.crs, src_nodata=s.nodata, dst_transform=dst_tr, dst_crs=crs, dst_nodata=0, resampling=Resampling.nearest)
out[~valid] = -9999
with rasterio.open(f"{OUTD}/lc_up.tif", "w", **prof) as o: o.write(out, 1)
print("lc classes", np.unique(out[valid], return_counts=True))
