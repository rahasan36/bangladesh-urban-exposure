# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "multires"))
from mr_common import *
from rcfg import IUCN_RANGES
OUTA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
with rasterio.open(f"{OUT}/GHSL_land100.tif") as r: land = r.read(1).astype(bool); T = r.transform; crs = r.crs
sp = gpd.read_file(IUCN_RANGES); ca = np.full(land.shape, 0.01, dtype=np.float32)
yr = int(sys.argv[1])
with rasterio.open(f"{OUT}/GHSL_f1_{yr}_builtfrac.tif") as r: cat = (r.read(1) >= T_GHSL) & land
s = species_share(sp, T, land.shape, crs, cat, land, ca); s["year"] = yr; s["threshold"] = T_GHSL
s.to_csv(os.path.join(OUTA, f"iucn_ghsl_{yr}.csv"), index=False); print(yr, T_GHSL, len(s), round(s.urban_maj_pct.median(), 3))
