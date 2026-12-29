# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, rasterio
from rasterio.warp import reproject, Resampling
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import WORK, OUT, GH
GH = GH
TS = np.round(np.arange(0.01, 1.0, 0.01), 2)

def quantity_threshold(f, land):
    v = f[land]; B = v.sum(); A = np.array([(v >= t).sum() for t in TS])
    i = int(np.argmin(np.abs(A - B))); return TS[i], B * 0.01, A * 0.01

def test_quantity():
    f = np.array([0.0, 0.25, 0.25, 0.25, 0.25, 1.0]); land = np.ones(6, bool)
    t, B, A = quantity_threshold(f, land); assert abs(B - 0.02) < 1e-12 and A[int(np.where(TS == t)[0][0])] * 100 in (1, 2)

def gisd_on_ghsl_all(budget=85):
    import time
    from rasterio.warp import transform_bounds
    from rasterio.windows import from_bounds, Window
    cache = os.path.join(WORK, "gisd30_on_ghsl100_cache.npz")
    with rasterio.open(f"{GH}/GHSL_land100.tif") as g: GT, gcrs, shp = g.transform, g.crs, g.shape
    if os.path.exists(cache):
        c = np.load(cache); S4, S8, N, start = c["S4"], c["S8"], c["N"], int(c["next"])
    else:
        S4 = np.zeros(shp, np.float32); S8 = np.zeros(shp, np.float32); N = np.zeros(shp, np.float32); start = 0
    t0 = time.time()
    with rasterio.open(os.path.join(WORK, "gisd30_on_glc30.tif")) as r:
        r0 = start
        while r0 < r.height and time.time() - t0 < budget:
            n = min(1000, r.height - r0); win = Window(0, r0, r.width, n); a = r.read(1, window=win); wt = r.window_transform(win)
            b = transform_bounds(r.crs, gcrs, *rasterio.windows.bounds(win, r.transform))
            dw = from_bounds(*b, transform=GT).round_offsets().round_lengths()
            c0, rr0 = max(int(dw.col_off) - 2, 0), max(int(dw.row_off) - 2, 0)
            c1, rr1 = min(int(dw.col_off + dw.width) + 2, shp[1]), min(int(dw.row_off + dw.height) + 2, shp[0])
            if c1 > c0 and rr1 > rr0:
                dwin = Window(c0, rr0, c1 - c0, rr1 - rr0); dt = rasterio.windows.transform(dwin, GT)
                for arr, acc in (((a >= 1) & (a <= 4)).astype(np.float32), S4), (((a >= 1) & (a <= 8)).astype(np.float32), S8), ((a != 255).astype(np.float32), N):
                    o = np.zeros((rr1 - rr0, c1 - c0), np.float32)
                    reproject(arr, o, src_transform=wt, src_crs=r.crs, dst_transform=dt, dst_crs=gcrs, resampling=Resampling.sum, src_nodata=None, dst_nodata=None)
                    acc[rr0:rr1, c0:c1] += o
            r0 += n
        with open(cache, "wb") as fh: np.savez(fh, S4=S4, S8=S8, N=N, next=r0)
        return (r0 >= r.height), S4, S8, N

if __name__ == "__main__":
    test_quantity()
    with rasterio.open(f"{GH}/GHSL_land100.tif") as g: land = g.read(1).astype(bool)
    done, S4, S8, N = gisd_on_ghsl_all()
    if not done: print("CONTINUE"); sys.exit(0)
    rows = []
    for y, code in ((2000, 4), (2020, 8)):
        with rasterio.open(f"{GH}/GHSL_f1_{y}_builtfrac.tif") as r: f = r.read(1)
        t, B, A = quantity_threshold(f, land)
        S = S4 if code == 4 else S8; ok = land & (N > 0)
        ref = (S[ok] / N[ok]) >= 0.5; fv = f[ok]
        f1 = []
        for tt in TS:
            p = fv >= tt; tp = (p & ref).sum(); fp = (p & ~ref).sum(); fn = (~p & ref).sum()
            f1.append(2 * tp / (2 * tp + fp + fn))
        f1 = np.array(f1); j = int(np.argmax(f1))
        rows.append(dict(year=y, ghsl_built_km2=B, quantity_threshold=t, area_at_20=A[int(np.where(TS == 0.2)[0][0])], f1_best_threshold=TS[j], f1_best=f1[j], f1_at_20=f1[int(np.where(TS == 0.2)[0][0])],
                         gisd_majority_cells_km2=ref.sum() * 0.01))
        pd.DataFrame(dict(threshold=TS, area_km2=A, f1_vs_gisd30=f1)).to_csv(os.path.join(OUT, f"ghsl_threshold_curve_{y}.csv"), index=False)
    out = pd.DataFrame(rows); out.to_csv(os.path.join(OUT, "ghsl_threshold_choice.csv"), index=False); print(out.round(3).to_string(index=False))
