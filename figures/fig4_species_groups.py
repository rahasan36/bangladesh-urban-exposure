# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
UNM = len(sys.argv) > 1 and sys.argv[1] == "unmasked"
sp = pd.read_csv(os.path.join(RES, "sdm_species_unmasked.csv")) if UNM else sp3()
mo = pd.read_csv(os.path.join(RES, "sdm_models_unmasked.csv")) if UNM else pd.read_csv(os.path.join(SDM_DATA, "sdm_models.csv"))
LIM = dict(b=(0, 4.0), c=(-2.2, 0.3), cx=[-2, -1, 0], d=(0.015, 30), e=(0, 4.0), ey=3.95) if UNM else dict(b=(0, 1.6), c=(-0.5, 0.12), cx=[-0.4, -0.2, 0.0], d=(0.015, 10), e=(0, 1.5), ey=1.5)
GO = ["Birds", "Butterflies", "Freshwater fishes", "Reptiles", "Mammals", "Crustaceans", "Amphibians"]
GN = {"Freshwater fishes": "Fishes"}
GC = {"Birds": BLUE, "Butterflies": YELLOW, "Freshwater fishes": TEAL, "Reptiles": GREEN, "Mammals": PINK, "Crustaceans": PURPLE, "Amphibians": ORANGE}
CATS = ["CR", "EN", "VU", "NT", "LC", "DD"]
fig = plt.figure(figsize=(W, 6.5))
gs = GridSpec(2, 3, figure=fig, hspace=0.34, wspace=0.40, left=0.075, right=0.99, top=0.975, bottom=0.075)
ax = fig.add_subplot(gs[0, 0]); fl = lambda v: np.maximum(v, 0.001)
nt = sp[sp.thr == 0]; ax.scatter(nt.habitat_km2, fl(nt.GLC30_gain), s=4, color="#cfcfcf", lw=0, label="Non-threatened")
for g_ in GO:
    t_ = sp[(sp.thr == 1) & (sp.group == g_)]; ax.scatter(t_.habitat_km2, fl(t_.GLC30_gain), s=6, color=GC[g_], lw=0, label=GN.get(g_, g_))
rho = mo[(mo.rep == "GLC30") & (mo.model == "Spearman gain vs log area")].est.iloc[0]
ax.text(0.96, 0.04, "\u03c1 = " + f"{rho:.2f}", transform=ax.transAxes, va="bottom", ha="right", fontsize=7.5)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(40, 150000); ax.set_ylim(0.0007, 60)
ax.set_xticks([100, 1000, 10000, 100000]); ax.set_xticklabels(["100", "1000", "10000", "100000"]); ax.set_yticks([0.001, 0.01, 0.1, 1, 10]); ax.set_yticklabels(["0.001", "0.01", "0.1", "1", "10"])
ax.set_xlabel("Modeled habitat (km²)"); ax.set_ylabel("Gain in urban share, 2000 to 2020 (pp)")
h, l = ax.get_legend_handles_labels(); order = list(range(1, 8)) + [0]
ax.set_ylim(top=900); ax.legend([h[i] for i in order], [l[i] for i in order], ncol=2, loc="upper left", fontsize=6.5, columnspacing=0.6, handletextpad=0.1, labelspacing=0.15, markerscale=1.6)
ax = fig.add_subplot(gs[0, 1])
for i, g_ in enumerate(GO):
    for st, dx, c in [(1, -0.15, PURPLE), (0, 0.15, GRAY)]:
        v = sp[(sp.group == g_) & (sp.thr == st) & (sp.threatStatus != "Data Deficient")].GLC30_gain
        if st == 1 and len(v) < 5: continue
        q1, md, q3 = v.quantile([0.25, 0.5, 0.75]); ax.plot([i + dx] * 2, [q1, q3], color=c, lw=1.4); ax.plot(i + dx, md, "o", color=c, ms=5)
ax.set_xticks(range(7)); ax.set_xticklabels([GN.get(g_, g_) for g_ in GO], rotation=35, ha="right", fontsize=7.5); ax.set_ylim(*LIM["b"])
ax.set_ylabel("Gain at 30 m (pp)"); ax.legend([Line2D([], [], color=PURPLE, marker="o", ms=5, lw=1.4), Line2D([], [], color=GRAY, marker="o", ms=5, lw=1.4)], ["Threatened", "Non-threatened"], loc="upper right", fontsize=7.5)
ax = fig.add_subplot(gs[0, 2])
for i, term in enumerate(["thr", "log_area"]):
    for j, p in enumerate(P3):
        r = mo[(mo.rep == p) & (mo.model == "OLS gain, HC3") & (mo.term == term)].iloc[0]; y = i + (j - 1) * 0.22
        ax.errorbar(r.est, y, xerr=[[r.est - r.lo], [r.hi - r.est]], fmt="o", color=PC[p], ms=5, lw=1.2, capsize=2.5)
ax.axvline(0, color="k", ls=":", lw=1.0); ax.set_yticks([0, 1]); ax.set_yticklabels(["Threatened", "Habitat\narea, ×10"], fontsize=7.5); ax.set_ylim(2.6, -0.6)
ax.grid(False); ax.set_xlabel("Effect on gain (pp, 95% CI)"); ax.set_xlim(*LIM["c"]); ax.set_xticks(LIM["cx"])
ax.legend([Line2D([], [], color=PC[p], marker="o", ms=5, lw=1.2) for p in P3], [PN[p] for p in P3], loc="lower left", fontsize=7.5, borderaxespad=0.0, handlelength=1.6)
for k, (col, ylab, logy) in enumerate([("2020", "Urban share, 2020 (%)", True), ("gain", "Gain, 2000 to 2020 (pp)", False)]):
    ax = fig.add_subplot(gs[1, k])
    for i, cat in enumerate(CATS):
        for j, p in enumerate(P3):
            v = sp[sp.nationalStatus == cat][f"{p}_{col}"]; q1, md, q3 = v.quantile([0.25, 0.5, 0.75]); x = i + (j - 1) * 0.22
            ax.plot([x, x], [q1, q3], color=PC[p], lw=1.4); ax.plot(x, md, "o", color=PC[p], ms=5)
        if k == 0: ax.text(i, 0.023, f"{(sp.nationalStatus == cat).sum()}", ha="center", fontsize=7)
    ax.set_xticks(range(6)); ax.set_xticklabels(CATS); ax.set_xlabel("National Red List category"); ax.set_ylabel(ylab)
    if logy: ax.set_yscale("log"); ax.set_ylim(*LIM["d"]); ax.set_yticks([0.1, 1, 10]); ax.set_yticklabels(["0.1", "1", "10"])
    else:
        ax.set_ylim(*LIM["e"]); ax.legend([Line2D([], [], color=PC[p], marker="o", ms=5, lw=1.4) for p in P3], [PN[p] for p in P3], loc="upper left", bbox_to_anchor=(0.5, LIM["ey"]), bbox_transform=ax.transData, borderaxespad=0.0, fontsize=7.5)
ax = fig.add_subplot(gs[1, 2])
for i, cat in enumerate(CATS):
    for j, p in enumerate(P3):
        v = 100 * (sp[sp.nationalStatus == cat][f"{p}_2020"] > 1).mean(); y = i + (j - 1) * 0.3
        ax.barh(y, v, height=0.28, color=PC[p]); ax.text(v + 1.5, y, f"{v:.0f}", ha="left", va="center", fontsize=7)
ax.set_yticks(range(6)); ax.set_yticklabels(CATS); ax.set_ylim(5.55, -0.55); ax.set_xlim(0, 112); ax.set_xticks([0, 25, 50, 75, 100])
ax.set_ylabel("National Red List category"); ax.set_xlabel("Above 1% urban (% of category)")
for a_, l_ in zip(fig.axes, "abcdef"): a_.text(-0.02, 1.02, l_, transform=a_.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
save(fig, "FigureS9_species_groups_mask_removed", supp=True) if UNM else save(fig, "Figure4_species_groups")
