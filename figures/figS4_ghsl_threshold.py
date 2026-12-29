# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
gz = pd.read_csv(os.path.join(RES, "summary_ghsl_thresholds.csv"), index_col=0)
qc = pd.read_csv(os.path.join(RES, "ghsl_quantity_threshold_curve.csv"))
eh = pd.read_csv(os.path.join(RES, "esa_versions_hotspots.csv"))
T = [float(c) * 100 for c in gz.columns]; tv = lambda r: [float(gz.loc[r, c]) for c in gz.columns]; T0 = 22.5
def zr(f):
    z = pd.read_csv(os.path.join(RES, f)); c = "pct" if "pct" in z.columns else "pct2020"
    if "year" in z.columns: z = z[z.year == 2020]
    g = lambda t, k: float(z[(z.feature_type == t) & (z.zone == k)][c].iloc[0])
    return g("PA", "r5_10") / g("PA", "core"), g("KBA", "r5_10") / g("KBA", "core")
def sp(f):
    s = pd.read_csv(os.path.join(RES, f)); return int((s.s2020 > 1).sum()), int(((s.s2020 > 1) & (s.threatStatus == "Threatened")).sum())
def hs(f):
    h = pd.read_csv(os.path.join(RES, f)); return float(h[h.surface.str.startswith("irrep")].observed.iloc[0])
REF = {"built": ("GHSL built-up surface", "black", "--", zr("ghsl_built_zones.csv"), sp("ghsl_built_species.csv"), hs("ghsl_built_hotspots.csv")),
       "gisd": ("GISD30 30 m", PURPLE, "-.", zr("gisd30_zones.csv"), sp("gisd30_species.csv"), hs("gisd30_hotspots.csv"))}
fig = plt.figure(figsize=(W, 5.8))
gs = GridSpec(2, 2, figure=fig, hspace=0.34, wspace=0.27, left=0.09, right=0.985, top=0.95, bottom=0.1)
ax = fig.add_subplot(gs[0, 0]); yc = plt.get_cmap("Greens")(np.linspace(0.35, 1.0, 5))
for (y, s), c in zip(qc.groupby("year"), yc):
    ax.plot(s.threshold * 100, s.rel_err * 100, color=c, lw=1.1, label=str(y))
ax.axhline(0, color="black", lw=0.6, ls=":"); ax.axvline(T0, color=GRAY, lw=0.6, ls=":"); ax.text(T0, 1.0, "22.5", transform=ax.get_xaxis_transform(), fontsize=8, color=GRAY, ha="center", va="bottom")
ax.set_xlim(10, 40); ax.set_ylim(-60, 220); ax.set_xlabel("GHSL built-up fraction threshold (%)"); ax.set_ylabel("Binary area minus built-up area\n(% of built-up area)")
ax.legend(loc="upper right", fontsize=8, ncol=2, title="Epoch", title_fontsize=8)
ax = fig.add_subplot(gs[0, 1])
ax.plot(T, tv("PA ratio"), color=GREEN, marker="o", label="Protected areas"); ax.plot(T, tv("KBA ratio"), color=GREEN, marker="s", ls="--", mfc="white", label="KBAs")
for k, (n, c, ls, z, s_, h) in REF.items():
    ax.axhline(z[0], color=c, lw=0.9, ls=ls); ax.text(51, z[0] + (0.3 if k == "built" else -0.3), n, color=c, fontsize=8, ha="right", va="bottom" if k == "built" else "top")
ax.axvline(T0, color=GRAY, lw=0.6, ls=":"); ax.set_xticks([10, 20, 30, 40, 50]); ax.text(T0, 1.0, "22.5", transform=ax.get_xaxis_transform(), fontsize=8, color=GRAY, ha="center", va="bottom"); ax.set_xlim(7, 52)
ax.set_xlabel("GHSL built-up fraction threshold (%)"); ax.set_ylabel("Urban share, 5 to 10 km buffer ÷ core"); ax.set_ylim(0, 26); ax.legend(loc="upper left", fontsize=8)
ax = fig.add_subplot(gs[1, 0])
ax.plot(T, tv("species >1%"), color="black", marker="o", label="All species"); ax.plot(T, tv("threatened >1%"), color=PURPLE, marker="o", label="Threatened")
i0 = T.index(T0)
for r, c, xt, yt, ha in [("species >1%", "black", 30, 1500, "left"), ("threatened >1%", PURPLE, 16, 30, "right")]:
    v = tv(r)[i0]; ax.annotate(f"{v:,.0f}", (T0, v), xytext=(xt, yt), textcoords="data", color=c, fontsize=8, ha=ha, va="center",
                               arrowprops=dict(arrowstyle="-", color=c, lw=0.6, shrinkA=2, shrinkB=3))
ax.set_yscale("symlog", linthresh=1); ax.set_yticks([0, 1, 10, 100, 1000]); ax.set_yticklabels(["0", "1", "10", "100", "1000"]); ax.set_ylim(0, 2500)
ax.axvline(T0, color=GRAY, lw=0.6, ls=":"); ax.set_xticks([10, 20, 30, 40, 50]); ax.text(T0, 1.0, "22.5", transform=ax.get_xaxis_transform(), fontsize=8, color=GRAY, ha="center", va="bottom"); ax.set_xlim(7, 52)
ax.set_xlabel("GHSL built-up fraction threshold (%)"); ax.set_ylabel("Species with more than 1% urban habitat"); ax.legend(loc="lower left", fontsize=8)
ax = fig.add_subplot(gs[1, 1])
ax.plot(T, tv("irr_ratio"), color=GREEN, marker="o", label="GHSL-derived map")
for p in ["GLC30", "ESA300"]:
    v = eh[(eh["product"] == p) & (eh.window == "2000-2020")].irr_ratio.iloc[0]; ax.axhline(v, color=PC[p], lw=1.0, ls="--"); ax.text(8, v + 0.05, PN[p], color=PC[p], fontsize=8, va="bottom", ha="left")
for k, (n, c, ls, z, s_, h) in REF.items():
    ax.axhline(h, color=c, lw=0.9, ls=ls); ax.text(51, h + (0.05 if k == "built" else -0.03), n, color=c, fontsize=8, ha="right", va="bottom" if k == "built" else "top")
ax.axhline(1, color="black", lw=0.6, ls=":"); ax.axvline(T0, color=GRAY, lw=0.6, ls=":"); ax.set_xticks([10, 20, 30, 40, 50]); ax.text(T0, 1.0, "22.5", transform=ax.get_xaxis_transform(), fontsize=8, color=GRAY, ha="center", va="bottom"); ax.set_xlim(7, 52); ax.set_ylim(0, 3.2)
ax.set_xlabel("GHSL built-up fraction threshold (%)"); ax.set_ylabel("Hotspot overlap with irreplaceable land\n(observed ÷ expected)"); ax.legend(loc="lower right", fontsize=8)
for a_, l in zip(fig.axes, "abcd"): a_.text(-0.02, 1.04, l, transform=a_.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
save(fig, "FigureS4_ghsl_threshold", supp=True)
print(REF)
