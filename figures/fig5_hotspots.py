# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "sdm")); from gistar import gistar
z = np.load(os.path.join(SDM_WORK, "urban_sdm_grid.npz")); L, CA = z["L"], z["CA"]
irr = np.load(os.path.join(SDM_WORK, "irr.npy")); nval = np.load(os.path.join(SDM_WORK, "nval.npy")); rt = np.load(os.path.join(SDM_WORK, "rich_t.npy")).astype(float)
A = (nval == 1098) & (irr > -1e30) & (L / CA > 0.5)
RH = (gistar(np.where(A, rt, 0.0), A) > 2.58) & A; IH = A & (irr >= 1)
with rasterio.open(os.path.join(SDM_WORK, "hotspots_sdm_GLC30.tif")) as r: UH = (r.read(1) == 1) & A; ext = [r.bounds.left, r.bounds.right, r.bounds.bottom, r.bounds.top]
fig = plt.figure(figsize=(W, 7.4))
G0 = GridSpec(2, 1, figure=fig, height_ratios=[1.85, 1], hspace=0.17, left=0.075, right=0.985, top=0.98, bottom=0.075)
GT = G0[0].subgridspec(1, 2, wspace=0.22); GB = G0[1].subgridspec(1, 2, wspace=0.22)
for k, (S, nm, col) in enumerate([(RH, "Threatened richness hotspot", "#CC79A7"), (IH, "Irreplaceability ≥ 1", "#009E73")]):
    ax = fig.add_subplot(GT[0, k]); cls = np.where(A, 1, 0); cls[S] = 2; cls[UH] = 3; cls[S & UH] = 4
    ax.imshow(np.ma.masked_equal(cls, 0), extent=ext, cmap=ListedColormap(["#e6e6e6", col, "#0072B2", "#ffe000"]), vmin=0.5, vmax=4.5, interpolation="nearest")
    adm.boundary.plot(ax=ax, color="k", linewidth=0.6); bnd.boundary.plot(ax=ax, color="k", linewidth=0.6); mapax(ax); ax.set_ylim(20.0, 26.7); ax.set_anchor("E" if k == 0 else "W"); geo_axes(ax, left=(k == 0), bottom=True)
    ax.legend([Patch(color=col), Patch(color="#0072B2"), Patch(color="#ffe000")], [nm, "Urban expansion hotspot, 30 m", "Both"], loc="lower right", bbox_to_anchor=(0.80, 0.0), fontsize=8, handlelength=1.4, labelspacing=0.3)
    ax.text(-0.03, 1.0, "ab"[k], transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="top")
hs = pd.read_csv(os.path.join(SDM_DATA, "hotspot_sensitivity_sdm.csv")); hs = hs[(hs.neighborhood == "3x3") & (hs["rule"] == "z>2.58")]
NUL = pd.read_csv(os.path.join(RES, "hotspot_null_toroidal.csv"))
ax = fig.add_subplot(GB[0, 0])
for i, surf in enumerate(["threatened richness", "irreplaceability>=1"]):
    for j, p in enumerate(P3):
        v = hs[(hs.surface == surf) & (hs["product"] == p)].ratio.iloc[0]; x = i + (j - 1) * 0.26
        ax.bar(x, v, width=0.25, color=PC[p], label=PN[p] if i == 0 else None); ax.text(x, (max(v, 1.0) + 0.05) if v < 1.25 else v + 0.04, f"{v:.2f}", ha="center", va="bottom", fontsize=8, path_effects=[PEF.withStroke(linewidth=2.2, foreground="white")])
        nr = NUL[(NUL["product"] == p) & (NUL.surface == {"threatened richness": "threatened richness hotspots", "irreplaceability>=1": "irreplaceability>=1"}[surf])].iloc[0]
        ax.hlines(nr.null_p95, x - 0.125, x + 0.125, color="black", lw=1.6)
ax.axhline(1, color="k", ls="--", lw=0.9); ax.set_xticks([0, 1]); ax.set_xticklabels(["Threatened richness", "Irreplaceability ≥ 1"]); ax.set_ylim(0, 3.75); ax.set_yticks([0, 0.5, 1, 1.5, 2, 2.5, 3])
ax.set_ylabel("Observed ÷ expected overlap"); ax.legend(handles=ax.get_legend_handles_labels()[0] + [Line2D([], [], color="black", lw=1.6)], labels=ax.get_legend_handles_labels()[1] + ["Null, 95th percentile"], loc="upper right", ncol=2, fontsize=8, columnspacing=0.8, handlelength=1.4)
ax.text(-0.02, 1.02, "c", transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
ic = pd.read_csv(os.path.join(SDM_DATA, "irreplaceability_class_gain.csv"))
ax = fig.add_subplot(GB[0, 1])
for i, r in ic.iterrows():
    for j, p in enumerate(P3):
        v = r[f"{p}_ratio"]; x = i + (j - 1) * 0.26; ax.bar(x, v, width=0.25, color=PC[p]); ax.text(x, (max(v, 1.0) + 0.1) if v < 1.35 else v + 0.08, f"{v:.1f}", ha="center", va="bottom", rotation=90, fontsize=7, path_effects=[PEF.withStroke(linewidth=2, foreground="white")])
ax.axhline(1, color="k", ls="--", lw=0.9); ax.set_xticks(range(len(ic))); ax.set_xticklabels(ic.irreplaceability_class); ax.set_xlabel("Irreplaceability score")
ax.set_ylabel("Share of urban gain ÷ share of land"); ax.set_ylim(0, max(4.6, ic[[f"{p}_ratio" for p in P3]].values.max() * 1.1))
ax.text(-0.02, 1.02, "d", transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
save(fig, "Figure5_hotspots")
