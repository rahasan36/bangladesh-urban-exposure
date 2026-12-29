# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config import SDM_DATA, RES, PKG
REC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(PKG, "data", "raw", "combinedRecords_thinned_up.csv")
OUTT = os.path.join(PKG, "outputs", "tables"); os.makedirs(OUTT, exist_ok=True)
n = pd.read_csv(REC).species.str.replace(" ", "_").value_counts()
V = {"Mask in place": pd.read_csv(os.path.join(SDM_DATA, "sdm_species.csv")), "Mask removed": pd.read_csv(os.path.join(RES, "sdm_species_unmasked.csv"))}
rows = []
for m in [4, 10, 20, 50]:
    for v, d in V.items():
        d = d.copy(); d["records"] = d.species.map(n).fillna(0).astype(int); d = d[d.records >= m]
        t, u = d[d.threatStatus == "Threatened"], d[d.threatStatus == "Non-threatened"]
        r = {"Minimum records": m, "Habitat models": v, "Species": len(d), "Threatened": len(t)}
        for c, lab in [("GLC30_2020", "30 m"), ("ESA300_2020", "300 m")]:
            r[f"{lab} median, threatened (%)"] = round(t[c].median(), 2); r[f"{lab} median, non-threatened (%)"] = round(u[c].median(), 2)
            r[f"{lab} Mann-Whitney P"] = float(f"{mannwhitneyu(t[c], u[c], alternative='two-sided').pvalue:.2g}")
        for c, lab in [("GLC30_2020", "30 m"), ("GHSL100_2020", "100 m"), ("ESA300_2020", "300 m")]: r[f"Species above 1%, {lab}"] = int((d[c] > 1).sum())
        r["Spearman rho, records and 30 m share"] = round(spearmanr(d.records, d.GLC30_2020).statistic, 2)
        rows.append(r)
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUTT, "TableS18_record_subsets.csv"), index=False); print(T.to_string())
