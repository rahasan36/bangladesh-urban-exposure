# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
z = np.load(os.path.join(SDM_WORK, "urban_sdm_grid.npz")); L, CA = z["L"], z["CA"]
irr = np.load(os.path.join(SDM_WORK, "irr.npy")); nval = np.load(os.path.join(SDM_WORK, "nval.npy"))
A = (nval == 1098) & (irr > -1e30) & (L / CA > 0.5); IH = A & (irr >= 1); outside = (L > 0) & ~A
dr = np.load(os.path.join(RES, "hotspot_null_draws_irreplaceable.npz")); nu = pd.read_csv(os.path.join(RES, "hotspot_null_irreplaceable_five_maps.csv")).set_index("product")
ov = pd.read_csv(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "outputs", "tables", "TableS13_hotspot_overlap.csv"))
ev = pd.read_csv(os.path.join(RES, "esa_versions_hotspots.csv"))
from matplotlib.patches import Rectangle
from config import PA_SHP
pa = gpd.read_file(PA_SHP).to_crs(4326)
INS = [("Dhaka", 90.15, 90.65, 23.55, 24.30), ("Cox’s Bazar", 91.88, 92.38, 20.75, 21.50)]
HF = 8.55 - 0.48
SH = 0.48
fig = plt.figure(figsize=(W, HF))
gm = GridSpec(1, 3, figure=fig, wspace=0.09, left=0.06, right=0.995, top=(0.99 * 8.55 - SH) / HF, bottom=(0.595 * 8.55 - SH) / HF)
gb = GridSpec(1, 3, figure=fig, wspace=0.36, width_ratios=[1.75, 1, 1], left=0.075, right=0.99, top=0.30 * 8.55 / HF, bottom=0.06 * 8.55 / HF)
CMAPS = {}; INSET_AX = []
for k, p in enumerate(P3):
    with rasterio.open(os.path.join(SDM_WORK, f"hotspots_sdm_{p}.tif")) as r: UH = (r.read(1) == 1) & A; ext = [r.bounds.left, r.bounds.right, r.bounds.bottom, r.bounds.top]
    cls = np.zeros(A.shape, int); cls[outside] = 1; cls[A] = 2; cls[IH] = 3; cls[UH] = 4; cls[UH & IH] = 5
    ax = fig.add_subplot(gm[0, k])
    ax.imshow(np.ma.masked_equal(cls, 0), extent=ext, cmap=ListedColormap(["#ffffff", "#e6e6e6", "#a3a3a3", PC[p], "#111111"]), vmin=0.5, vmax=5.5, interpolation="nearest")
    draw_bounds(ax, color="#7a7a7a", lw=0.4); mapax(ax); ax.set_ylim(20.0, 26.68); geo_axes(ax, left=(k == 0), bottom=True)
    ax.text(0.93, 0.985, PN[p], transform=ax.transAxes, ha="right", va="top", fontsize=8, color=PC[p])
    ax.legend([Patch(color=PC[p]), Patch(color="#a3a3a3"), Patch(color="#111111"), Patch(facecolor="white", edgecolor="#9a9a9a", lw=0.5)],
              [f"Hotspot, {L[UH].sum():,.0f} km²", "Irreplaceability ≥ 1", "Both", "Outside analysis domain"], loc="lower right", bbox_to_anchor=(0.80, 0.0),
              fontsize=8, handlelength=1.2, labelspacing=0.25, borderaxespad=0.1)
    ax.text(-0.03, 1.0, "abc"[k], transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="top")
    for n, (nm_, x0, x1, y0, y1) in enumerate(INS):
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec="black", lw=0.8, zorder=5))
        ax.text(x0 - 0.04, y1, str(n + 1), ha="right", va="top", fontsize=8, fontweight="bold", zorder=5)
        ax.apply_aspect(); pos = ax.get_position(); cx = pos.x0 + pos.width / 2
        iw, ih, ig = 0.93 / W, 1.40 / HF, 0.12 / W
        ia = fig.add_axes([cx - ig / 2 - iw if n == 0 else cx + ig / 2, (0.41 * 8.55 - SH) / HF, iw, ih]); INSET_AX.append(ia)
        ia.imshow(np.ma.masked_equal(cls, 0), extent=ext, cmap=ListedColormap(["#ffffff", "#e6e6e6", "#a3a3a3", PC[p], "#111111"]), vmin=0.5, vmax=5.5, interpolation="nearest")
        draw_bounds(ia, color="#7a7a7a", lw=0.4); pa.boundary.plot(ax=ia, color=PURPLE, linewidth=0.9)
        ia.set_xlim(x0, x1); ia.set_ylim(y0, y1); ia.set_aspect("equal"); ia.set_xticks([]); ia.set_yticks([])
        for sp in ia.spines.values(): sp.set_visible(True); sp.set_linewidth(0.8); sp.set_color("black")
        dx = (ext[1] - ext[0]) / A.shape[1]; dy = (ext[3] - ext[2]) / A.shape[0]; rows = slice(int((ext[3] - y1) / dy), int(np.ceil((ext[3] - y0) / dy))); cols = slice(int((x0 - ext[0]) / dx), int(np.ceil((x1 - ext[0]) / dx)))
        bk = float(L[rows, cols][(UH & IH)[rows, cols]].sum())
        ia.text(0.0, 1.03, f"{n + 1}  {nm_}", transform=ia.transAxes, ha="left", va="bottom", fontsize=8, fontweight="bold")
        ia.text(0.5, -0.03, f"Both, {bk:,.0f} km²", transform=ia.transAxes, ha="center", va="top", fontsize=8)
        if k == 0 and n == 1:
            kmdeg = 10 / (111.32 * np.cos(np.radians((y0 + y1) / 2))); bx = x0 + 0.10 * (x1 - x0); by = y0 + 0.07 * (y1 - y0)
            ia.plot([bx, bx + kmdeg], [by, by], color="black", lw=1.5, solid_capstyle="butt", zorder=7); ia.text(bx + kmdeg / 2, by + 0.012, "10 km", ha="center", va="bottom", fontsize=8, zorder=7)
M5 = [("GLC30", "GLC\n30 m", BLUE), ("GISD30", "GISD30\n30 m", PINK), ("GHSL100", "GHSL\n100 m", GREEN), ("GHSLbuilt", "Built-up\n100 m", "black"), ("ESA300", "ESA\n300 m", ORANGE)]
ax = fig.add_subplot(gb[0, 0])
for i, (p, nm, c) in enumerate(M5):
    v = ax.violinplot([dr[p]], positions=[i], widths=0.7, showextrema=False)
    for b in v["bodies"]: b.set_facecolor("#d9d9d9"); b.set_edgecolor("#9a9a9a"); b.set_alpha(1); b.set_linewidth(0.5)
    ax.hlines(nu.loc[p, "null_p95"], i - 0.3, i + 0.3, color="#555555", lw=1.2)
    ax.plot(i, nu.loc[p, "observed"], "o", color=c, ms=6, zorder=4)
ax.axhline(1, color="black", lw=0.6, ls=":"); ax.set_xticks(range(5)); ax.set_xticklabels([nm for _, nm, _ in M5], fontsize=8); ax.set_xlim(-0.6, 4.6); ax.set_ylim(0, 5.0)
for i, (p, nm, c) in enumerate(M5):
    ax.annotate(f"P = {nu.loc[p, 'p_greater']:.2f}", (i, 0), xycoords=("data", "axes fraction"), xytext=(0, -26), textcoords="offset points", ha="center", va="top", fontsize=7)
ax.set_ylabel("Hotspot overlap with irreplaceable land\n(observed ÷ expected)")
ax.legend([Line2D([], [], color="black", marker="o", ls="", ms=6), Patch(facecolor="#d9d9d9", edgecolor="#9a9a9a"), Line2D([], [], color="#555555", lw=1.2)],
          ["Observed", "999 toroidal shifts", "Null, 95th percentile"], loc="upper right", fontsize=8, handlelength=1.2, labelspacing=0.2, borderaxespad=0.1)
ax = fig.add_subplot(gb[0, 1]); ir = ov[ov.Surface.str.startswith("irrep")]
RL = [("3 by 3", "z>2.58", "o", "3×3, z"), ("3 by 3", "FDR q=0.01", "s", "3×3, FDR"), ("5 by 5", "z>2.58", "^", "5×5, z"),
      ("5 by 5", "FDR q=0.01", "v", "5×5, FDR"), ("3 by 3", "z>2.58, all land", "D", "3×3, all land"), ("5 by 5", "z>2.58, all land", "P", "5×5, all land")]
PNM = {"GLC30": "GLC_FCS30D 30 m", "GHSL100": "GHSL 100 m", "ESA300": "ESA CCI 300 m"}
for i, p in enumerate(P3):
    for j, (nb, rl, mk, _) in enumerate(RL):
        r = ir[(ir.Neighborhood == nb) & (ir.Rule == rl) & (ir.Product == PNM[p])].iloc[0]
        ax.plot(i + (j - 2.5) * 0.145, r.Ratio, mk, color=PC[p], ms=5, mfc=PC[p] if j < 4 else "white", mew=1.0)
ax.axhline(1, color="black", lw=0.6, ls=":"); ax.set_xticks(range(3)); ax.set_xticklabels(["GLC\n30 m", "GHSL\n100 m", "ESA\n300 m"], fontsize=8); ax.set_xlim(-0.62, 2.62); ax.set_ylim(0, 4.3); ax.set_yticks(range(5))
ax.set_ylabel("Observed ÷ expected")
ax.legend([Line2D([], [], color="#555555", marker=m, ls="", ms=5, mfc="#555555" if j < 4 else "white") for j, (_, _, m, _) in enumerate(RL)], [l for *_, l in RL],
          loc="upper left", fontsize=8, ncol=2, columnspacing=0.5, handletextpad=0.2, labelspacing=0.2, borderaxespad=0.1)
ax = fig.add_subplot(gb[0, 2]); EVP = {"GLC30": 0, "GHSL100": 1, "ESA300": 2}
for p, g in ev.groupby("product"):
    g = g.reset_index(drop=True); i = EVP[p]
    for j, r in g.iterrows():
        mk = {0: "o", 1: "s", 2: "^"}[j]; ax.plot(i + (j - 1) * 0.2, r.irr_ratio, mk, color=PC[p], ms=5.5, mfc=PC[p] if j == 0 else "white", mew=1.1)
ax.axhline(1, color="black", lw=0.6, ls=":"); ax.set_xticks(range(3)); ax.set_xticklabels(["GLC\n30 m", "GHSL\n100 m", "ESA\n300 m"], fontsize=8); ax.set_xlim(-0.55, 2.55); ax.set_ylim(0, 4.9)
ax.set_ylabel("Observed ÷ expected")
ax.legend([Line2D([], [], color="#555555", marker="o", ls="", ms=5.5), Line2D([], [], color="#555555", marker="s", ls="", ms=5.5, mfc="white"), Line2D([], [], color="#555555", marker="^", ls="", ms=5.5, mfc="white")],
          ["2000 to 2020", "First period", "Second period"], loc="upper left", fontsize=8, labelspacing=0.2, borderaxespad=0.1, handletextpad=0.2)
INSET_AX[3].legend([Patch(facecolor="none", edgecolor=PURPLE, lw=0.9)], ["PAs"], loc="center left", bbox_to_anchor=(0.07, 0.08), handlelength=1.2, handleheight=0.8, handletextpad=0.4, borderaxespad=0.0, borderpad=0.0, frameon=False)
for a_, l_ in zip([a for a in fig.axes if a not in INSET_AX][3:], "def"): a_.text(-0.02, 1.03, l_, transform=a_.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
MAPS = [a for a in fig.axes if a not in INSET_AX][:3]; ROW3 = [a for a in fig.axes if a not in INSET_AX][3:]
def shift(axes, dy):
    for a in axes:
        b = a.get_position(); a.set_position([b.x0, b.y0 + dy, b.width, b.height])
fig.canvas.draw(); rr = fig.canvas.get_renderer(); FH = fig.bbox.height
m_lo = min(a.get_tightbbox(rr).y0 for a in MAPS); i_hi = max(max(t.get_window_extent(rr).y1 for t in a.texts) for a in INSET_AX)
shift(INSET_AX, (m_lo - 0.10 * fig.dpi - i_hi) / FH)
fig.canvas.draw()
i_lo = min(min(t.get_window_extent(rr).y0 for t in a.texts) for a in INSET_AX); r_hi = max(a.get_tightbbox(rr).y1 for a in ROW3)
shift(ROW3, (i_lo - 0.08 * fig.dpi - r_hi) / FH)
save(fig, "Figure6_hotspot_robustness")
