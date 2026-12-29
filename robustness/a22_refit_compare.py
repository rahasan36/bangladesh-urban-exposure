# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, glob, numpy as np, pandas as pd, rasterio
from scipy.stats import spearmanr, mannwhitneyu
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from config import SDM_WORK, RES
from rcfg import SDM_RASTERS
HERE = os.path.dirname(os.path.abspath(__file__))
UNM = UNM
RF = REFIT
z = np.load(os.path.join(SDM_WORK, "urban_sdm_grid.npz")); L, CA = z["L"], z["CA"]
nval = np.load(os.path.join(SDM_WORK, "nval.npy")); irr = np.load(os.path.join(SDM_WORK, "irr.npy"))
meta = pd.read_csv(os.path.join(SDM_RASTERS, "targetRepresentation_taxonomicDetails_up3.csv"))
iv = irr > -1e30; valid = nval == len(meta); half = L / CA > 0.5
with rasterio.open(os.path.join(UNM, f"Binary{meta.species.iloc[0]}.tif")) as r: uvalid = r.read(1) != r.nodata
mask = uvalid & ~valid; A0 = valid & iv & half; A1 = A0 | (mask & half)
c = np.load(os.path.join(SDM_WORK, "urban_layers.npz")); U = {k: c[k] for k in c.files}
P = ["GLC30", "GHSL100", "ESA300"]
res = pd.read_csv(os.path.join(RF, "refit_results.csv")) if os.path.exists(os.path.join(RF, "refit_results.csv")) else pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(RF, "res_*.csv"))], ignore_index=True)
rows = []
for sp in res.species:
    f = os.path.join(RF, f"Binary_refit_{sp}.tif")
    if not os.path.exists(f): continue
    with rasterio.open(f) as r: b = r.read(1) == 1
    with rasterio.open(os.path.join(UNM, f"Binary{sp}.tif")) as r: a = r.read(1) == 1
    o = dict(species=sp, jaccard=(a & b & uvalid).sum() / max((a | b)[uvalid].sum(), 1), prev_orig=a[uvalid].mean(), prev_refit=b[uvalid].mean())
    po, pr, pe = a[uvalid].mean(), b[uvalid].mean(), (a & b)[uvalid].mean() + (~a & ~b)[uvalid].mean()
    ex = po * pr + (1 - po) * (1 - pr); o["kappa"] = (pe - ex) / (1 - ex)
    for lab, D in [("unmasked", A1), ("masked", A0)]:
        for src, m in [("orig", a), ("refit", b)]:
            mm = m & D; h = L[mm].sum(); o[f"{lab}_{src}_habitat_km2"] = h
            for p in P:
                o[f"{lab}_{src}_{p}_2020"] = 100 * U[f"{p}_2020"][mm].sum() / h if h > 0 else np.nan
                o[f"{lab}_{src}_{p}_gain"] = 100 * (U[f"{p}_2020"] - U[f"{p}_2000"])[mm].sum() / h if h > 0 else np.nan
    rows.append(o)
C = res.merge(pd.DataFrame(rows), on="species", how="left").merge(meta[["species", "group", "threatStatus"]], on="species", how="left")
C.to_csv(os.path.join(RES, "sdm_refit_comparison.csv"), index=False)
ok = C.dropna(subset=["jaccard"]); print("refit", len(C), "with maps", len(ok))
print(ok[["auc_val", "or10p_val", "auc_train", "sens_train", "spec_train", "jaccard", "kappa"]].describe().round(3).to_string())
S = []
for lab in ["unmasked", "masked"]:
    for p in P:
        for v in ["2020", "gain"]:
            x, y = ok[f"{lab}_orig_{p}_{v}"], ok[f"{lab}_refit_{p}_{v}"]; k = x.notna() & y.notna()
            t = ok.threatStatus == "Threatened"; n = ok.threatStatus == "Non-threatened"
            S.append(dict(models=lab, product=p, measure=v, n=int(k.sum()), spearman=spearmanr(x[k], y[k]).statistic, median_orig=x.median(), median_refit=y.median(),
                          med_abs_diff=(y - x).abs().median(), thr_orig=x[t].median(), non_orig=x[n].median(), thr_refit=y[t].median(), non_refit=y[n].median(),
                          p_refit=mannwhitneyu(y[t & k], y[n & k]).pvalue, above1_orig=int((x > 1).sum()) if v == "2020" else np.nan, above1_refit=int((y > 1).sum()) if v == "2020" else np.nan))
S = pd.DataFrame(S); S.to_csv(os.path.join(RES, "sdm_refit_summary.csv"), index=False); print(S.round(3).to_string())
