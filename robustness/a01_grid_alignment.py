# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, rasterio
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import GLC_LATE, HARM, OUT
sys.path.insert(0, os.path.join(os.path.dirname(HARM), "..", "..", "pipeline"))
from common import GLC_XWALK, make_lut

F = 10

def plurality_urban(cls, ox, oy, rowkm2, f=F, ncls=10):
    a = cls[oy:, ox:]; H, W = (a.shape[0] // f) * f, (a.shape[1] // f) * f; a = a[:H, :W]
    cnt = np.stack([(a == c).reshape(H // f, f, W // f, f).sum(axis=(1, 3), dtype=np.int16) for c in range(1, ncls + 1)])
    land = cnt.sum(0); best = cnt.argmax(0) + 1
    urb = (best == 1) & (land > 0)
    rk = rowkm2[oy:oy + H].reshape(H // f, f).mean(1)[:, None]
    return float((urb * land * rk).sum()), float((cnt[0] * rk).sum())

def test():
    t = np.full((40, 40), 2, np.uint8); t[:10, :10] = 1; t[10:20, :6] = 1; t[10:20, 6:] = 2
    rk = np.ones(40)
    u, n = plurality_urban(t, 0, 0, rk)
    assert u == 200 and n == 160, (u, n)
    u1, n1 = plurality_urban(t, 5, 0, rk)
    assert n1 == 60 and u1 == 100, (u1, n1)

if __name__ == "__main__":
    test()
    with rasterio.open(GLC_LATE) as r: raw = r.read(21)
    cls = make_lut(GLC_XWALK)[raw]; del raw
    with rasterio.open(os.path.join(HARM, "mask_glc30.tif")) as m: cls[m.read(1) == 0] = 0
    with rasterio.open(GLC_LATE) as r: T = r.transform; H = r.height
    R = 6371.0072; lat = T.f + T.e * np.arange(H + 1)
    rowkm2 = R ** 2 * np.radians(T.a) * np.abs(np.sin(np.radians(lat[:-1])) - np.sin(np.radians(lat[1:])))
    part = os.path.join(OUT, "grid_alignment.csv")
    done = pd.read_csv(part) if os.path.exists(part) else pd.DataFrame(columns=["ox", "oy", "plurality_km2", "native_km2"])
    order = np.random.default_rng(7).permutation(F * F)
    todo = [(int(i % F), int(i // F)) for i in order if not ((done.ox == i % F) & (done.oy == i // F)).any()]
    import time; t0 = time.time(); rows = done.to_dict("records")
    for ox, oy in todo:
        if time.time() - t0 > 140: break
        u, n = plurality_urban(cls, ox, oy, rowkm2); rows.append(dict(ox=ox, oy=oy, plurality_km2=u, native_km2=n))
        pd.DataFrame(rows).to_csv(part, index=False)
    print(len(rows), "offsets done")
