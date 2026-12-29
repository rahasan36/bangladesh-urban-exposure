# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
sp = sp3(); th = sp[sp.thr == 1]
t5 = th.sort_values("GLC30_2020", ascending=False).reset_index(drop=True); FL = 0.01; per = int(np.ceil(len(t5) / 3))
fig, axs = plt.subplots(1, 3, figsize=(W, 10.2), gridspec_kw=dict(left=0.2, right=0.985, top=0.995, bottom=0.07))
for k in range(3):
    ax = axs[k]; s = t5.iloc[k * per:(k + 1) * per].reset_index(drop=True)
    for i, r in s.iterrows():
        v = [max(r[f"{p}_2020"], FL) for p in P3]; ax.plot([min(v), max(v)], [i, i], color="#d9d9d9", lw=0.6, zorder=1)
        for p, x in zip(P3, v): ax.plot(x, i, PM[p], color=PC[p], ms=3.2 if p != "ESA300" else 3.0, zorder=2, lw=0)
    ax.axvline(1, color="k", ls="--", lw=0.9); ax.set_xscale("log"); ax.set_xlim(0.007, 15); ax.minorticks_off()
    ax.set_xticks([FL, 0.1, 1, 10]); ax.set_xticklabels(["None", "0.1", "1", "10"], fontsize=7)
    ax.set_yticks(range(len(s))); ax.set_yticklabels([f"{' '.join(n.split('_')[:2])} ({c})" for n, c in zip(s.species, s.nationalStatus)], fontsize=6.3, fontstyle="italic")
    ax.set_ylim(len(s) - 0.4, -0.6); ax.tick_params(axis="y", length=0, pad=1)
    if k == 1: ax.set_xlabel("Urban share of modeled habitat, 2020 (%)")
h = [Line2D([], [], ls="", marker=PM[p], color=PC[p], ms=5) for p in P3] + [Line2D([], [], color="k", ls="--", lw=0.9)]
fig.legend(h, ["GLC_FCS30D, 30 m", "GHSL, 100 m", "ESA CCI, 300 m", "1% threshold"], loc="lower center", ncol=4, fontsize=7.5, bbox_to_anchor=(0.55, 0.0))
fig.canvas.draw(); rd = fig.canvas.get_renderer(); DPI = fig.dpi
LW = [max(t.get_window_extent(rd).width for t in ax.get_yticklabels()) / DPI + 0.04 for ax in axs]
PW, GAP, LM, RM = 0.785 / 5.5 * W, 0.1, 0.03, 0.08
FWI = LM + sum(LW) + 3 * PW + 2 * GAP + RM; fig.set_size_inches(FWI, 10.2); x = LM
for ax, lw in zip(axs, LW):
    b = ax.get_position(); ax.set_position([(x + lw) / FWI, b.y0, PW / FWI, b.height]); x += lw + PW + GAP
save(fig, "FigureS8_threatened_species", supp=True)