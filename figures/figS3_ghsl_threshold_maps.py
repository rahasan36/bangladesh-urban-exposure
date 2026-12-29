# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
nat = pd.read_csv(os.path.join(RES, "ghsl_threshold_sensitivity_national.csv"))
G = np.load(os.path.join(RES, "work", "ghsl_threshold_maps_2020.npz"))
with rasterio.open(os.path.join(H, "LandArea300_GLC30.tif")) as r: land = r.read(1); ext = [r.bounds.left, r.bounds.right, r.bounds.bottom, r.bounds.top]
land = np.where(land > 0, land, 0.0)
n20 = nat[nat.year == 2020].set_index("threshold")
fig = plt.figure(figsize=(W, 9.4))
gm = GridSpec(2, 3, figure=fig, hspace=0.05, wspace=0.09, left=0.06, right=0.995, top=0.99, bottom=0.355)
gb = GridSpec(1, 2, figure=fig, width_ratios=[1.15, 1], wspace=0.3, left=0.085, right=0.99, top=0.285, bottom=0.06)
MAPS = [("built", "GHSL built-up surface", float(n20.loc["any", "built_km2"])), ("T100", "Built-up fraction ≥ 10%", float(n20.loc["0.1", "area_km2"])),
        ("T200", "Built-up fraction ≥ 20%", float(n20.loc["0.2", "area_km2"])), ("T225", "Built-up fraction ≥ 22.5%", float(n20.loc["0.225", "area_km2"])),
        ("T250", "Built-up fraction ≥ 25%", float(n20.loc["0.25", "area_km2"])), ("any", "Any built-up surface (> 0%)", float(n20.loc["any", "area_km2"]))]
cmap, norm, cols = class_cmap("Greens")
for i, (k, lbl, a_km) in enumerate(MAPS):
    ax = fig.add_subplot(gm[i // 3, i % 3])
    ax.imshow(agg_km(np.nan_to_num(G[k]) * 100, land), extent=ext, cmap=cmap, norm=norm, interpolation="nearest")
    draw_bounds(ax); mapax(ax); ax.set_ylim(20.0, 26.68)
    ax.text(0.93, 0.985, f"{lbl}\n{a_km:,.0f} km² (used)" if k == "T225" else f"{lbl}\n{a_km:,.0f} km²", transform=ax.transAxes, ha="right", va="top", fontsize=8, fontweight="bold" if k == "built" else "normal", color=GREEN if k == "T225" else "black")
    if i < 2: class_legend(ax, cols, "Built-up surface (% of land)" if i == 0 else "Labeled urban (% of land)", loc="lower right", anchor=(0.80, 0.0))
    geo_axes(ax, left=(i % 3 == 0), bottom=(i // 3 == 1))
    ax.text(-0.03, 1.0, "abcdef"[i], transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="top")
ax = fig.add_subplot(gb[0, 0])
TL = [("0.1", "≥ 10%", "#c8c8c8", "o"), ("0.2", "≥ 20%", "#a0a0a0", "o"), ("0.225", "≥ 22.5% (used)", GREEN, "s"),
      ("0.25", "≥ 25%", "#6e6e6e", "o"), ("0.5", "≥ 50%", "#3c3c3c", "o")]
h = []
for t, nm, c, mk in TL:
    s = nat[nat.threshold == t].sort_values("year")
    h.append(ax.plot(s.year, s.area_km2, color=c, marker=mk, ms=4 if t != "0.225" else 4.5, lw=1.0 if t != "0.225" else 1.6, label=nm, zorder=3 if t == "0.225" else 2)[0])
s = nat[nat.threshold == "any"].sort_values("year")
h.append(ax.plot(s.year, s.built_km2, color="black", ls="--", lw=1.2, label="Built-up surface", zorder=4)[0])
ax.set_xticks([2000, 2005, 2010, 2015, 2020]); ax.set_xlim(1998.5, 2021.5); ax.set_ylim(0, 10500); ax.set_ylabel("Area (km\u00b2)")
ax.set_xlabel("GHSL epoch"); ax.legend(handles=h, loc="upper left", ncol=2, fontsize=8, columnspacing=0.8, handlelength=1.6, labelspacing=0.25, borderaxespad=0.1)
ax = fig.add_subplot(gb[0, 1])
CAT = [("any", "> 0"), ("0.1", "10"), ("0.2", "20"), ("0.225", "22.5"), ("0.25", "25"), ("0.5", "50")]
x = np.arange(len(CAT)); wd = 0.38
cap = [float(n20.loc[c, "built_captured_pct"]) for c, _ in CAT]; wit = [float(n20.loc[c, "built_within_labeled_pct"]) for c, _ in CAT]
ax.bar(x - wd / 2, cap, wd, color=GREEN, label="Built-up surface inside labeled cells\n(% of national built-up surface)")
ax.bar(x + wd / 2, wit, wd, color="#a6a6a6", label="Built-up share of labeled area (%)")
for xi, v in zip(x - wd / 2, cap): ax.text(xi, v + 1.5, f"{v:.0f}", ha="center", va="bottom", fontsize=7)
for xi, v in zip(x + wd / 2, wit): ax.text(xi, v + 1.5, f"{v:.0f}", ha="center", va="bottom", fontsize=7)
ax.set_xticks(x); ax.set_xticklabels([n for _, n in CAT]); ax.set_xlabel("Built-up fraction threshold (%), 2020"); ax.set_ylabel("Percent"); ax.set_ylim(0, 150); ax.set_yticks([0, 25, 50, 75, 100])
ax.legend(loc="upper left", fontsize=8, handlelength=1.2, labelspacing=0.3, borderaxespad=0.1)
for a_, l_ in zip(fig.axes[6:], "gh"): a_.text(-0.02, 1.04, l_, transform=a_.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
save(fig, "FigureS3_ghsl_threshold_maps", supp=True)
