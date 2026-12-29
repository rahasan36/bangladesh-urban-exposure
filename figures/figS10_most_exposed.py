# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
sp = sp3(); th = sp[sp.thr == 1]
raw = pd.read_excel(os.path.join(SUPP, "Data_S3_species_IUCN_ranges.xlsx"), sheet_name="Data S3", header=None).iloc[2:]
iu = pd.DataFrame({"name": raw[1], "cat": raw[3], "range": raw[4].astype(float), "a": raw[6].astype(float), "b": raw[7].astype(float)})
GRP = lambda c: {"CR": "Threatened", "EN": "Threatened", "VU": "Threatened", "NT": "Near Threatened", "DD": "Data Deficient"}.get(c, "Least Concern")
fig, axs = plt.subplots(1, 2, figsize=(W, 3.6), gridspec_kw=dict(wspace=1.05, left=0.17, right=0.97, top=0.95, bottom=0.27))
rng_ = lambda v: f"{v:,.1f}" if v < 1 else f"{v:,.0f}"
for k, (d, nmc, ac, bc, catc, area, xl) in enumerate([(iu, "name", "a", "b", "cat", "range", "Urban share of range, 2020 (%)\nIUCN range polygons, 420 vertebrates"),
                                                    (sp.assign(name=sp.species.map(lambda s: " ".join(s.split("_")[:2]))), "name", "GLC30_2000", "GLC30_2020", "nationalStatus", "habitat_km2", "Urban share of habitat, 2020 (%)\nHabitat models, 1,097 species")]):
    ax = axs[k]; top = d.sort_values(bc, ascending=False).head(12).reset_index(drop=True)
    for i, r in top.iterrows():
        ax.barh(i, r[bc], color=SCOL[GRP(r[catc])], height=0.62); ax.plot([r[ac]] * 2, [i - 0.31, i + 0.31], color="k", lw=1.6)
        ax.text(r[bc] + 1.5, i, f"{r[bc]:.1f}%  ·  {rng_(r[area])} km²  ·  {r[catc]}", va="center", fontsize=7.5)
    ax.set_yticks(range(12)); ax.set_yticklabels(top[nmc], fontstyle="italic", fontsize=7.5); ax.set_ylim(11.6, -0.6); ax.set_xlim(0, 120); ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel(xl); ax.text(-0.02, 1.02, "ab"[k], transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
h = [Patch(color=SCOL[g]) for g in ["Threatened", "Near Threatened", "Least Concern", "Data Deficient"]] + [Line2D([], [], color="k", lw=1.6)]
fig.legend(h, ["Threatened", "Near Threatened", "Least Concern", "Data Deficient", "Value in 2000"], loc="lower center", ncol=5, fontsize=7.5, bbox_to_anchor=(0.55, 0.0))
save(fig, "FigureS10_most_exposed", supp=True)
