# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, rasterio
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import OUT, GH
GH = GH
TS = np.round(np.arange(0.10, 0.40001, 0.005), 3); YEARS = [2000, 2005, 2010, 2015, 2020]

def test():
    f = np.array([0.1, 0.3, 0.3, 0.3]); B = f.sum()
    A = np.array([(f >= t).sum() for t in TS]); assert TS[np.argmin(np.abs(A - B))] > 0.1

if __name__ == "__main__":
    test()
    with rasterio.open(f"{GH}/GHSL_land100.tif") as g: land = g.read(1).astype(bool)
    rows = []
    for y in YEARS:
        with rasterio.open(f"{GH}/GHSL_f1_{y}_builtfrac.tif") as r: v = r.read(1)[land]
        v = v[v > 0]; vs = np.sort(v); B = v.sum()
        for t in TS: rows.append(dict(year=y, threshold=t, built_km2=B * 0.01, binary_km2=(len(vs) - np.searchsorted(vs, t, side="left")) * 0.01))
    d = pd.DataFrame(rows); d["rel_err"] = (d.binary_km2 - d.built_km2) / d.built_km2
    s = d.groupby("threshold").rel_err.apply(lambda x: np.abs(x).mean()).rename("mean_abs_rel_err").reset_index()
    best = s.loc[s.mean_abs_rel_err.idxmin()]
    per = d.loc[d.groupby("year").rel_err.apply(lambda x: x.abs().idxmin())][["year", "threshold", "built_km2", "binary_km2"]]
    d.to_csv(os.path.join(OUT, "ghsl_quantity_threshold_curve.csv"), index=False)
    print(per.round(2).to_string(index=False)); print("single threshold minimizing mean |relative error| over 5 epochs:", best.threshold, round(best.mean_abs_rel_err, 4))
    print(d[d.threshold.isin([best.threshold, 0.2])].round(3).to_string(index=False))
