# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
from scipy.stats import gaussian_kde
sp = sp3(); FLOOR = 0.003
SC = {"Threatened": PURPLE, "Non-threatened": PEACH, "Data Deficient": GRAY}
fig = plt.figure(figsize=(W, 5.7))
gs = GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.30, left=0.08, right=0.985, top=0.97, bottom=0.1)
rng = np.random.default_rng(7)
su = pd.read_csv(os.path.join(RES, "sdm_species_unmasked.csv"))
def boxplot(ax, x, v, st, hollow):
    lv = np.log10(v); q1, md, q3 = np.percentile(lv, [25, 50, 75]); iqr = q3 - q1
    lo = lv[lv >= q1 - 1.5 * iqr].min(); hi = lv[lv <= q3 + 1.5 * iqr].max(); w = 0.075
    ax.scatter(x + rng.uniform(-0.06, 0.06, len(v)), v, s=3.0, color=SC[st], alpha=0.25 if hollow else 0.5, lw=0, zorder=2)
    ax.add_patch(plt.Rectangle((x - w, 10 ** q1), 2 * w, 10 ** q3 - 10 ** q1, facecolor=(1, 1, 1, 0.6), edgecolor="k", lw=0.9, ls="--" if hollow else "-", zorder=3))
    ax.plot([x - w, x + w], [10 ** md] * 2, color="k", lw=1.1, zorder=4)
    for a_, b_ in [(lo, q1), (q3, hi)]: ax.plot([x] * 2, [10 ** a_, 10 ** b_], color="k", lw=0.8, ls="--" if hollow else "-", zorder=3)
    for e_ in (lo, hi): ax.plot([x - 0.035, x + 0.035], [10 ** e_] * 2, color="k", lw=0.8, zorder=3)
    grid = np.linspace(lv.min(), lv.max(), 300); dens = gaussian_kde(lv)(grid); keep = dens >= 0.02 * dens.max(); grid, dens = grid[keep], dens[keep]; dens = dens / dens.max() * 0.13; x0 = x + w + 0.02
    ax.fill_betweenx(10 ** grid, x0, x0 + dens, color=SC[st], alpha=0.25 if hollow else 0.55, lw=0, zorder=1)
    ax.plot(x0 + dens, 10 ** grid, color=SC[st] if st != "Data Deficient" else "#6f6f6f", lw=0.8, ls="--" if hollow else "-", zorder=1)
for k, p in enumerate(P3):
    ax = fig.add_subplot(gs[0, k])
    for i, st in enumerate(["Threatened", "Non-threatened", "Data Deficient"]):
        boxplot(ax, i - 0.33, np.maximum(sp[sp.threatStatus == st][f"{p}_2020"].values, FLOOR), st, False)
        boxplot(ax, i + 0.05, np.maximum(su[su.threatStatus == st][f"{p}_2020"].values, FLOOR), st, True)
    ax.set_yscale("log"); ax.set_ylim(0.002, 500); ax.set_xlim(-0.5, 2.5)
    ax.set_yticks([0.01, 0.1, 1, 10, 100]); ax.set_yticklabels(["0.01", "0.1", "1", "10", "100"]); ax.grid(False)
    NS = sp.threatStatus.value_counts(); ax.set_xticks([-0.08, 0.92, 1.92]); ax.set_xticklabels([f"Threatened\n\nn = {NS['Threatened']}", f"Non-\nthreatened\nn = {NS['Non-threatened']}", f"Data\nDeficient\nn = {NS['Data Deficient']}"], fontsize=7.5)
    ax.text(0.5, 1.02, PN[p], color=PC[p], transform=ax.transAxes, va="bottom", ha="center", fontsize=9)
    if k == 0:
        ax.set_ylabel("Urban share of modeled habitat, 2020 (%)")
        ax.legend([Patch(facecolor="white", edgecolor="k", lw=0.9), Patch(facecolor="white", edgecolor="k", lw=0.9, ls="--")], ["Mask in place", "Mask removed"], loc="upper left", fontsize=7, ncol=1, handlelength=1.2, labelspacing=0.25, borderaxespad=0.2)
    ax.text(-0.02, 1.02, "abc"[k], transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
ax = fig.add_subplot(gs[1, 0])
s = pd.read_csv(os.path.join(REV, "share2020_models.csv")).set_index("product"); g = pd.read_csv(os.path.join(REV, "family_mixed_model.csv")).set_index("product")
su_ = pd.read_csv(os.path.join(REV, "share2020_models_unmasked.csv")).set_index("product"); gu_ = pd.read_csv(os.path.join(REV, "family_mixed_model_unmasked.csv")).set_index("product")
rows = [("Share 2020,\nleast squares", s, su_, "ols", "lo", "hi"), ("Share 2020,\nfamily intercept", s, su_, "mixed", "mlo", "mhi"),
        ("Gain,\nleast squares", g, gu_, "ols_thr", "ols_lo", "ols_hi"), ("Gain,\nfamily intercept", g, gu_, "mixed_thr", "mixed_lo", "mixed_hi")]
LAB = {"30 m": "GLC30", "100 m": "GHSL100", "300 m": "ESA300"}
for i, (lab_, t_, tu_, e, lo, hi) in enumerate(rows):
    for j, pr in enumerate(["30 m", "100 m", "300 m"]):
        y = i + (j - 1) * 0.26; p = LAB[pr]
        ax.plot([t_.loc[pr, lo], t_.loc[pr, hi]], [y - 0.06] * 2, color=PC[p], lw=1.1); ax.plot(t_.loc[pr, e], y - 0.06, "o", color=PC[p], ms=3.8)
        ax.plot([tu_.loc[pr, lo], tu_.loc[pr, hi]], [y + 0.06] * 2, color=PC[p], lw=1.0, ls="--"); ax.plot(tu_.loc[pr, e], y + 0.06, "o", color=PC[p], mfc="white", mew=1.0, ms=3.8)
ax.axvline(0, color="k", ls=":", lw=0.9); ax.set_yticks(range(4)); ax.set_yticklabels([r[0] for r in rows], fontsize=7.5); ax.invert_yaxis()
ax.set_ylim(7.4, -0.6); ax.set_xlim(-4.3, 0.4); ax.set_xticks([-4, -3, -2, -1, 0]); ax.set_xlabel("Threatened minus\nnon-threatened (pp)")
ax.legend([Line2D([], [], color=PC[p], marker="o", ms=4, lw=1.2) for p in P3] + [Line2D([], [], color=GRAY, marker="o", ms=4, lw=1.1), Line2D([], [], color=GRAY, marker="o", mfc="white", ms=4, lw=1.0, ls="--")],
          [PN[p] for p in P3] + ["Mask in place", "Mask removed"], loc="lower left", fontsize=6.5, ncol=1, handlelength=1.6, labelspacing=0.15, borderaxespad=0.2)
ax.text(-0.02, 1.02, "d", transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
ax = fig.add_subplot(gs[1, 1]); c = pd.read_csv(os.path.join(SDM_DATA, "sdm_counts_ladder.csv")).set_index("rep"); z = lambda v: np.maximum(v, 0.5)
cu = pd.read_csv(os.path.join(RES, "sdm_counts_ladder_unmasked.csv")).set_index("rep")
glc = ["GLC30", "GLCp90", "GLCp300", "GLCp510", "GLCp990"]; gh = ["GHSL100", "GHSLm300", "GHSLm500", "GHSLm1000"]
for col, colr in [("n_all_gt1", "#9a9a9a"), ("n_thr_gt1", "#b9a6d3")]:
    ax.plot(cu.loc[glc, "cell"], cu.loc[glc, col], "-o", color=colr, ms=3.5, lw=1.0)
    ax.plot(cu.loc[gh, "cell"], cu.loc[gh, col], "--s", color=colr, ms=3.5, lw=0.9, mfc="white")
    ax.plot(300, cu.loc["ESA300", col], "^", color="#f2c97a", mec=colr, mew=0.9, ms=5.5, zorder=5)
for col, colr in [("n_all_gt1", "k"), ("n_thr_gt1", PURPLE)]:
    ax.plot(c.loc[glc, "cell"], z(c.loc[glc, col]), "-o", color=colr, ms=4, lw=1.2)
    ax.plot(c.loc[gh, "cell"], z(c.loc[gh, col]), "--s", color=colr, ms=4, lw=1.0, mfc="white")
    ax.plot(300, z(c.loc["ESA300", col]), "^", color=ORANGE, mec=colr, mew=1.0, ms=6, zorder=5)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(20, 1300); ax.set_ylim(0.4, 20000); ax.minorticks_off()
ax.set_xticks([30, 100, 300, 1000]); ax.set_xticklabels(["30", "100", "300", "1000"]); ax.set_yticks([1, 10, 100, 1000]); ax.set_yticklabels(["1", "10", "100", "1000"])
ax.grid(False); ax.set_xlabel("Cell size (m)"); ax.set_ylabel("Species above 1% urban")
h = [Line2D([], [], color="k", lw=1.2), Line2D([], [], color=PURPLE, lw=1.2), Line2D([], [], color="k", marker="o", ms=4, lw=1.2),
     Line2D([], [], color="k", ls="--", marker="s", mfc="white", ms=4, lw=1.0), Line2D([], [], ls="", marker="^", color=ORANGE, mec="k", ms=6)]
h += [Line2D([], [], color="#9a9a9a", lw=1.0)]
ax.legend([h[0], h[1], h[5], h[2], h[3], h[4]], ["All species", "Threatened", "Mask removed", "GLC ladder", "GHSL ladder", "ESA CCI"], loc="upper center", ncol=2, fontsize=7, labelspacing=0.2, handlelength=1.2, handletextpad=0.3, columnspacing=0.5, borderaxespad=0.2, borderpad=0.2)
ax.text(-0.02, 1.02, "e", transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
ax = fig.add_subplot(gs[1, 2]); acc = pd.read_csv(os.path.join(REV, "domain_accounting.csv")).set_index("zone")
segs = [("analysis domain", "#08519c", "In modeled habitat"), ("removed as built-up by the models", "#6baed6", "Removed as built-up"), ("outside model extent", "#c6dbef", "Outside model extent")]
for i, (p, nm) in enumerate([("GLC30", "30 m"), ("GHSL100", "100 m"), ("ESA300", "300 m")]):
    left = 0
    for z_, colr, _ in segs:
        v = acc.loc[z_, f"{p}_urban2020_km2"]; ax.barh(i, v, left=left, color=colr, height=0.6, edgecolor="white", lw=0.5); left += v
    ax.text(left + 50, i, f"{100 * acc.loc['analysis domain', f'{p}_urban2020_km2'] / acc.loc['national land', f'{p}_urban2020_km2']:.0f}%", va="center", fontsize=7.5)
ax.set_yticks([0, 1, 2]); ax.set_yticklabels(["30 m", "100 m", "300 m"]); ax.invert_yaxis(); ax.set_xlim(0, 4800); ax.set_ylim(3.6, -0.6)
ax.set_xticks([0, 1000, 2000, 3000, 4000]); ax.set_xlabel("Urban land in 2020 (km²)")
ax.legend([Patch(color=c_) for _, c_, _ in segs], [l_ for _, _, l_ in segs], loc="lower right", fontsize=7, labelspacing=0.25)
ax.text(-0.02, 1.02, "f", transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
save(fig, "Figure3_species_status")
