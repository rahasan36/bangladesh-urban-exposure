# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import REPO, OUT
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")

z = pd.read_csv(f"{OUT}/ghsl_thresholds_zones.csv")
a = z[(z.name == "ALL") & (z.year == 2020)].pivot_table(index="T", columns=["ft", "zone"], values="pct")
zr = pd.DataFrame({"PA core": a[("PA", "core")], "PA 5-10 km": a[("PA", "r5_10")], "PA ratio": a[("PA", "r5_10")] / a[("PA", "core")],
                   "KBA core": a[("KBA", "core")], "KBA 5-10 km": a[("KBA", "r5_10")], "KBA ratio": a[("KBA", "r5_10")] / a[("KBA", "core")]})
s = pd.read_csv(f"{D}/analysis/sites.csv"); s = s[s.incl_core_land_30m_ge_half_km2 & s.incl_all_three_grids]
c = z[(z.name != "ALL") & (z.zone == "core") & (z.year == 2020)].groupby(["ft", "name", "T"]).agg(u=("urban_km2", "sum"), l=("land_km2", "sum")).reset_index()
c["pct"] = 100 * c.u / c.l; w = c.pivot_table(index=["ft", "name"], columns="T", values="pct")
m = s.merge(w, left_on=["feature_type", "name"], right_index=True, how="left")
zr["sites matched"] = m[0.225].notna().sum()
zr["rho vs 22.5%"] = [stats.spearmanr(m[t], m[0.225], nan_policy="omit")[0] for t in zr.index]
zr["rho vs 30 m"] = [stats.spearmanr(m[t], m.core_pct_GLC30, nan_policy="omit")[0] for t in zr.index]
zr["check rho main vs 30 m"] = stats.spearmanr(m.core_pct_GHSL100, m.core_pct_GLC30)[0]
sp = pd.read_csv(f"{OUT}/ghsl_thresholds_species.csv"); th = sp.threatStatus == "Threatened"; nt = sp.threatStatus == "Non-threatened"
for t in zr.index:
    k = f"T{int(round(t * 100))}_2020"; g = sp[k] - sp[f"T{int(round(t * 100))}_2000"]
    zr.loc[t, "species >1%"] = (sp[k] > 1).sum(); zr.loc[t, "threatened >1%"] = (sp[k][th] > 1).sum()
    zr.loc[t, "median thr"] = sp[k][th].median(); zr.loc[t, "median non"] = sp[k][nt].median()
    zr.loc[t, "MW p share"] = stats.mannwhitneyu(sp[k][th], sp[k][nt]).pvalue; zr.loc[t, "MW p gain"] = stats.mannwhitneyu(g[th], g[nt]).pvalue
h = pd.read_csv(f"{OUT}/ghsl_thresholds_hotspots.csv").set_index("T")
zr = zr.join(h[["national_2000", "national_2020", "hotspot_km2", "irr_ratio", "rich_ratio"]])
zr.T.to_csv(f"{OUT}/summary_ghsl_thresholds.csv"); print(zr.T.round(3).to_string())

q = pd.read_csv(f"{D}/sdm/sdm_species.csv"); q = q[q.threatStatus != "Data Deficient"] if False else q
rows = []
for p in ["GLC30", "GHSL100", "ESA300", "GLCp300"]:
    for t in [0.5, 1, 2, 3]:
        rows.append(dict(product=p, threshold_pct=t, all_species=int((q[f"{p}_2020"] > t).sum()), threatened=int((q[f"{p}_2020"][q.threatStatus == "Threatened"] > t).sum()),
                         all_2000=int((q[f"{p}_2000"] > t).sum())))
tc = pd.DataFrame(rows); tc.to_csv(f"{OUT}/summary_species_thresholds.csv", index=False); print(tc.pivot_table(index="threshold_pct", columns="product", values=["all_species", "threatened"]).to_string())
mm = pd.read_csv(f"{D}/analysis/matched_species.csv"); r2 = []
for t in [0.5, 1, 2, 3]:
    a_, b_ = mm.share_habitat_2020 > t, mm.share_range_2020 > t
    r2.append(dict(threshold_pct=t, n=len(mm), habitat_above=int(a_.sum()), range_above=int(b_.sum()), both=int((a_ & b_).sum()), agreement=float((a_ == b_).mean())))
pd.DataFrame(r2).to_csv(f"{OUT}/summary_matched_thresholds.csv", index=False); print(pd.DataFrame(r2).to_string(index=False))
