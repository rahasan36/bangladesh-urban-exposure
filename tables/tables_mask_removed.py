# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [REPO]
from config import REV, RES, OUT_TABLES
PN = {"GLC30": "GLC_FCS30D 30 m", "GHSL100": "GHSL 100 m", "ESA300": "ESA CCI 300 m"}; P3 = ["GLC30", "GHSL100", "ESA300"]; LB = dict(zip(P3, ["30 m", "100 m", "300 m"]))
sp = pd.read_csv(os.path.join(RES, "sdm_species_unmasked.csv")); ts = pd.read_csv(os.path.join(RES, "sdm_tests_unmasked.csv")); mo = pd.read_csv(os.path.join(RES, "sdm_models_unmasked.csv"))
thr, non = sp.threatStatus == "Threatened", sp.threatStatus == "Non-threatened"
rows = []
for lab, meas in [("All species, share 2020", "2020"), ("All species, gain 2000 to 2020", "gain")]:
    row = [lab, int(thr.sum()), int(non.sum())]
    for p in P3:
        c = f"{p}_{meas}"; row += [sp[thr][c].median(), sp[non][c].median(), ts[(ts.rep == p) & (ts.measure == meas)].MWU_P.iloc[0]]
    rows.append(row)
gg = []
for p in P3:
    for grp in ["Birds", "Butterflies", "Freshwater fishes", "Mammals", "Reptiles", "Crustaceans", "Amphibians"]:
        a = sp[thr & (sp.group == grp)][f"{p}_gain"]; b = sp[non & (sp.group == grp)][f"{p}_gain"]
        if len(a) < 3 or len(b) < 3: continue
        u, pv = mannwhitneyu(a, b, alternative="two-sided"); gg.append(dict(product=LB[p], group=grp, n_thr=len(a), n_non=len(b), median_thr=a.median(), median_non=b.median(), rank_biserial=1 - 2 * u / (len(a) * len(b)), p=pv))
gg = pd.DataFrame(gg)
for lab in gg["product"].unique():
    m = gg["product"] == lab; gg.loc[m, "q_BH"] = multipletests(gg.loc[m, "p"], method="fdr_bh")[1]
for grp in ["Birds", "Butterflies", "Freshwater fishes", "Mammals", "Reptiles", "Crustaceans"]:
    a = gg[gg.group == grp]; r30 = a[a["product"] == "30 m"].iloc[0]; row = [f"{grp}, gain (r = {r30.rank_biserial:.2f})", int(r30.n_thr), int(r30.n_non)]
    for pr in ["30 m", "100 m", "300 m"]: x = a[a["product"] == pr].iloc[0]; row += [x.median_thr, x.median_non, x.q_BH]
    rows.append(row)
t4 = pd.DataFrame(rows, columns=["Comparison", "n threatened", "n non-threatened"] + [f"{l} {k}" for l in ["30 m", "100 m", "300 m"] for k in ["thr.", "non", "P or q"]])
rows = []
for c in ["CR", "EN", "VU", "NT", "LC", "DD"]:
    g = sp[sp.nationalStatus == c]; row = [c, len(g)]
    for p in P3: row += [g[f"{p}_2020"].median(), g[f"{p}_gain"].median(), 100 * (g[f"{p}_2020"] > 1).mean()]
    rows.append(row)
t5a = pd.DataFrame(rows, columns=["Category", "n"] + [f"{l} {k}" for l in ["30 m", "100 m", "300 m"] for k in ["share", "gain", ">1%"]])
fm = pd.read_csv(os.path.join(REV, "family_mixed_model_unmasked.csv")).set_index("product"); sh = pd.read_csv(os.path.join(REV, "share2020_models_unmasked.csv")).set_index("product"); rows = []
for lab, src, est, lo, hi in [("Gain, least squares (HC3): threatened", fm, "ols_thr", "ols_lo", "ols_hi"), ("Gain, family random intercept: threatened", fm, "mixed_thr", "mixed_lo", "mixed_hi"),
                              ("Share 2020, least squares (HC3): threatened", sh, "ols", "lo", "hi"), ("Share 2020, family random intercept: threatened", sh, "mixed", "mlo", "mhi")]:
    for pr, p in zip(["30 m", "100 m", "300 m"], P3): rows.append([lab, PN[p], src.loc[pr, est], src.loc[pr, lo], src.loc[pr, hi]])
for p in P3:
    x = mo[(mo.rep == p) & (mo.model == "OLS gain, HC3") & (mo.term == "log_area")].iloc[0]; rows.append(["Gain, least squares (HC3): tenfold habitat area", PN[p], x.est, x.lo, x.hi])
t5b = pd.DataFrame(rows, columns=["Estimate (percentage points)", "Product", "Estimate", "Lower 95%", "Upper 95%"])
rows = []
for p in ["GLC30", "GLCp300", "GHSL100", "ESA300"]:
    for t in (0.5, 1.0, 2.0, 3.0): rows.append(dict(product=p, threshold_pct=t, all_species=int((sp[f"{p}_2020"] > t).sum()), threatened=int(((sp[f"{p}_2020"] > t) & thr).sum())))
t6 = pd.DataFrame(rows)
for k, v in {"TableS7_threatened_species_mask_removed": t4, "TableS10_red_list_categories_mask_removed": t5a, "TableS8_model_estimates_mask_removed": t5b, "TableS6_species_thresholds_mask_removed": t6}.items():
    v.to_csv(os.path.join(OUT_TABLES, f"{k}.csv"), index=False, encoding="utf-8-sig"); print(k, len(v))
print(t4.round(3).to_string()); print(t5a.round(2).to_string())
