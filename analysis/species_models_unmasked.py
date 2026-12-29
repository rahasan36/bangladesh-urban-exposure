# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [REPO]
from config import REV, RES
import pandas as pd, numpy as np, statsmodels.formula.api as smf, warnings; warnings.filterwarnings("ignore")
d = pd.read_csv(os.path.join(RES, "sdm_species_unmasked.csv"))
d = d[d.threatStatus != "Data Deficient"].copy()
d["thr"] = (d.threatStatus == "Threatened").astype(int); d["la"] = np.log10(d.habitat_km2); d["grp"] = d.group; d["fam"] = d.family
s_rows, g_rows = [], []
for p, lab in [("GLC30", "30 m"), ("GHSL100", "100 m"), ("ESA300", "300 m")]:
    for meas, col in [("share 2020", f"{p}_2020"), ("gain", f"{p}_gain")]:
        d["y"] = d[col]
        ols = smf.ols("y ~ thr + la + C(grp)", d).fit(cov_type="HC3"); oci = ols.conf_int().loc["thr"]
        mm = smf.mixedlm("y ~ thr + la + C(grp)", d, groups=d["fam"]).fit(reml=True); ci = mm.conf_int().loc["thr"]
        if meas == "share 2020":
            s_rows.append(dict(product=lab, measure=meas, ols=ols.params["thr"], lo=oci[0], hi=oci[1], mixed=mm.params["thr"], mlo=ci[0], mhi=ci[1], conv=mm.converged))
        else:
            g_rows.append(dict(product=lab, n=len(d), families=d.fam.nunique(), ols_thr=ols.params["thr"], ols_lo=oci[0], ols_hi=oci[1], mixed_thr=mm.params["thr"], mixed_lo=ci[0], mixed_hi=ci[1],
                               ols_area=ols.params["la"], ols_area_lo=ols.conf_int().loc["la"][0], ols_area_hi=ols.conf_int().loc["la"][1], family_var=float(mm.cov_re.iloc[0, 0]), converged=mm.converged))
pd.DataFrame(s_rows).to_csv(os.path.join(REV, "share2020_models_unmasked.csv"), index=False); pd.DataFrame(g_rows).to_csv(os.path.join(REV, "family_mixed_model_unmasked.csv"), index=False)
print(pd.DataFrame(s_rows).round(3).to_string(index=False)); print(pd.DataFrame(g_rows).round(3).to_string(index=False))
