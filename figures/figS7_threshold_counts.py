# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
sp = sp3(); th = sp[sp.thr == 1]
fig, axs = plt.subplots(1, 3, figsize=(W, 3.1), gridspec_kw=dict(wspace=0.21, left=0.075, right=0.995, top=0.92, bottom=0.17))
CM = {"GLC30": "Blues", "GHSL100": "Greens", "ESA300": "Oranges"}
for k, p in enumerate(P3):
    ax = axs[k]; ys = sorted(int(c[-4:]) for c in sp.columns if c.startswith(f"traj_{p}_"))
    ax.axhline(288, color="k", ls=":", lw=1.0); ax.text(2000, 293, "All 288 threatened species", fontsize=7, va="bottom")
    ends = []
    for j, t in enumerate([0.5, 1, 2, 3]):
        n = [int((th[f"traj_{p}_{y}"] > t).sum()) for y in ys]; c = plt.get_cmap(CM[p])(0.3 + 0.23 * j)
        ax.plot(ys, n, marker=PM[p], color=c, ms=3.5, lw=1.2); ends.append((n[-1], f"> {t:g}%: {n[-1]}", c, t))
    ends.sort(key=lambda e: (e[0], -e[3])); pos = []
    for v, _, _, _ in ends: pos.append(max(v, pos[-1] + 22) if pos else max(v, 30 if p == "ESA300" else v))
    for (v, txt, c, _), py in zip(ends, pos):
        ax.plot([2020.6, 2022.6], [v, py], color=c, lw=0.6); ax.text(2023, py, txt, color=c, fontsize=7, va="center")
    ax.set_ylim(-40, 320); ax.set_xlim(1998, 2034); ax.set_xticks([2000, 2010, 2020]); ax.tick_params(axis="x", labelsize=7)
    ax.set_xlabel("Year")
    if k == 0: ax.set_ylabel("Number of threatened species")
    ax.text(0.03, 0.03, {"GLC30": "GLC_FCS30D, 30 m", "GHSL100": "GHSL, 100 m", "ESA300": "ESA CCI, 300 m"}[p], transform=ax.transAxes, fontsize=7.5)
    ax.text(-0.02, 1.02, "abc"[k], transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
save(fig, "FigureS7_threshold_counts", supp=True)
