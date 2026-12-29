# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, pandas as pd
from scipy.stats import ks_2samp, chi2_contingency
HERE = os.path.dirname(os.path.abspath(__file__))
u = pd.read_csv(os.path.join(OUT, "sdm_species_unmasked.csv")); u = u[u.species != "Hemidactylus_flaviviridis"]
rec = pd.read_csv(REC); u["records"] = u.species.map(rec.species.value_counts())
m = pd.read_csv(os.path.join(SDM_DATA0, "sdm_species.csv"))[["species", "GLC30_2020", "ESA300_2020"]].rename(columns={"GLC30_2020": "masked_GLC30_2020", "ESA300_2020": "masked_ESA300_2020"})
u = u.merge(m, on="species"); s = u.species.isin(pd.read_csv(os.path.join(OUT, "sdm_refit_comparison.csv")).species)
rows = [dict(variable=c, pool_median=u[c].median(), sample_median=u.loc[s, c].median(), test="Kolmogorov-Smirnov", p=ks_2samp(u.loc[s, c], u.loc[~s, c]).pvalue)
        for c in ["records", "habitat_km2", "GLC30_2020", "ESA300_2020", "masked_GLC30_2020", "masked_ESA300_2020"]]
for c in ["group", "threatStatus"]:
    rows.append(dict(variable=c, pool_median=None, sample_median=None, test="chi-squared", p=chi2_contingency(pd.crosstab(u[c], s))[1]))
R = pd.DataFrame(rows); R.to_csv(os.path.join(OUT, "sdm_refit_sample_check.csv"), index=False); print(R.round(3).to_string())
