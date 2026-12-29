# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
ga = pd.read_csv(os.path.join(RES, "grid_alignment.csv"))
ev = pd.read_csv(os.path.join(RES, "esa_versions_national.csv")); eh = pd.read_csv(os.path.join(RES, "esa_versions_hotspots.csv"))
dt = pd.read_csv(os.path.join(RES, "species_dependence_tests.csv"))
fig = plt.figure(figsize=(W, 2.9))
gs = GridSpec(1, 3, figure=fig, wspace=0.40, left=0.08, right=0.985, top=0.9, bottom=0.2)
ax = fig.add_subplot(gs[0, 0])
ax.scatter(np.arange(len(ga)), np.sort(ga.plurality_km2), s=9, color=BLUE)
ax.set_ylim(1600, 1700); ax.set_xlabel("Grid origin (ranked)"); ax.set_ylabel("Urban land after aggregation (km²)")
ax.text(0.03, 0.06, f"{len(ga)} origins, {ga.plurality_km2.min():,.0f} to {ga.plurality_km2.max():,.0f} km²\n30 m map: {ga.native_km2.iloc[0]:,.0f} km²", transform=ax.transAxes, fontsize=8)
ax = fig.add_subplot(gs[0, 1])
for p in P3:
    s = ev[ev["product"] == p].dropna(subset=["growth_km2_per_yr"]); mid = (s.year.values + s.year.shift(1).values) / 2 if False else s.year.values - np.diff(np.r_[2000, s.year.values]) / 2
    ax.plot(mid, s.growth_km2_per_yr, color=PC[p], marker=PM[p], label=PN[p])
ax.axvspan(2012, 2016, color="#EEEEEE", lw=0); 
ax.set_xticks([2000, 2010, 2020]); ax.set_xlim(2000, 2020); ax.set_ylim(0, 200); ax.set_xlabel("Interval midpoint"); ax.set_ylabel("Urban growth (km² per year)"); h_, l_ = ax.get_legend_handles_labels(); ax.legend(h_ + [Patch(facecolor="#EEEEEE")], l_ + ["Version change"], loc="upper right", handlelength=1.6, fontsize=8, borderaxespad=0.2)
ax = fig.add_subplot(gs[0, 2]); yy = 0; yl = []
for w_, wl in [("2020", "Share 2020"), ("gain", "Gain")]:
    for p in P3:
        b = dt[(dt.stat == f"{p}_{w_}") & dt.test.str.startswith("spatial block")].iloc[0]
        m = dt[(dt.stat == f"{p}_{w_}") & dt.test.str.startswith("mixed")].iloc[0]
        ax.errorbar(b.observed, yy, xerr=[[b.observed - b.ci_low], [b.ci_high - b.observed]], fmt="o", color=PC[p], ms=4, lw=1.2, capsize=0)
        ax.errorbar(m.observed, yy + 0.32, xerr=[[m.observed - m.ci_low], [m.ci_high - m.observed]], fmt="s", color=PC[p], mfc="white", ms=4, lw=1.0, capsize=0)
        yy += 1
    yl.append((yy - 2, wl)); yy += 0.6
ax.axvline(0, color="black", lw=0.6, ls=":"); ax.set_yticks([y for y, _ in yl]); ax.set_yticklabels([l for _, l in yl]); ax.set_ylim(yy + 1.4, -0.7)
ax.set_xlabel("Threatened minus\nnon-threatened (pp)"); ax.set_xlim(-0.75, 0.1)
ax.legend([Line2D([], [], color="black", marker="o", ls="", ms=4), Line2D([], [], color="black", marker="s", mfc="white", ls="", ms=4)], ["Block bootstrap", "Habitat-cluster model"], loc="lower left", fontsize=8)
for a_, l in zip(fig.axes, "abc"): a_.text(-0.02, 1.04, l, transform=a_.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
save(fig, "FigureS2_robustness", supp=True)
