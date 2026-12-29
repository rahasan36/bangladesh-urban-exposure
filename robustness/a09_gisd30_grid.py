# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, glob, time, numpy as np, rasterio
from rasterio.warp import reproject, Resampling
from rasterio.windows import Window
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import ROOT, HARM, WORK
TILES = sorted(glob.glob(os.path.join(ROOT, "GISD30", "*.tif")))
OUT = os.path.join(WORK, "gisd30_on_glc30.tif"); CH = 1500

if __name__ == "__main__":
    with rasterio.open(os.path.join(HARM, "mask_glc30.tif")) as m: prof = m.profile; T = m.transform; H, W = m.height, m.width
    prof.update(dtype="uint8", nodata=255, compress="deflate", tiled=True, blockxsize=512, blockysize=512, BIGTIFF="YES")
    done = int(open(OUT + ".rows").read()) if os.path.exists(OUT + ".rows") else 0
    mode = "r+" if done else "w"
    t0 = time.time()
    with rasterio.open(OUT, mode, **(prof if mode == "w" else {})) as dst, rasterio.open(os.path.join(HARM, "mask_glc30.tif")) as m:
        srcs = [rasterio.open(t) for t in TILES]
        for r0 in range(done, H, CH):
            if time.time() - t0 > 140: break
            n = min(CH, H - r0); win = Window(0, r0, W, n); wt = rasterio.windows.transform(win, T)
            out = np.full((n, W), 255, np.uint8)
            for s in srcs:
                tmp = np.full((n, W), 255, np.uint8)
                reproject(rasterio.band(s, 1), tmp, src_nodata=None, dst_transform=wt, dst_crs=prof["crs"], dst_nodata=255, resampling=Resampling.nearest)
                sel = (tmp != 255) & (out == 255); out[sel] = tmp[sel]
            out[m.read(1, window=win) == 0] = 255
            dst.write(out, 1, window=win); open(OUT + ".rows", "w").write(str(r0 + n)); print(r0 + n, "of", H, f"{time.time()-t0:.0f}s", flush=True)
