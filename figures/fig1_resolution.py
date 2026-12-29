# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
t = pd.read_csv(os.path.join(TAB_MS, "decomposition_300m.csv"))
g20 = t[(t["product"] == "GLC_FCS30D 30 m") & (t.year == 2020)].iloc[0]; h20 = t[(t["product"] == "GHSL 100 m") & (t.year == 2020)].iloc[0]
fig = plt.figure(figsize=(W, 9.7))
top = GridSpec(1, 3, figure=fig, width_ratios=[1.65, 1, 1], wspace=0.55, left=0.075, right=0.985, top=0.978, bottom=0.79)
gm = GridSpec(2, 3, figure=fig, hspace=0.05, wspace=0.09, left=0.06, right=0.995, top=0.735, bottom=0.025)
ax = fig.add_subplot(top[0, 0])
vals = [g20["fine resolution km²"], g20["aggregated to 300 m km²"], h20["fine resolution km²"], h20["aggregated to 300 m km²"], g20["ESA CCI km²"]]
cols = [BLUE, "#9dbbe8", GREEN, "#82c99f", ORANGE]; x = [0, 1, 2, 3, 4]
ax.bar(x, vals, color=cols, width=0.5)
for xi, v in zip(x, vals): ax.text(xi, v + 40, f"{v:,.0f}", ha="center", va="bottom", fontsize=8)
for (x0, x1, v0, v1, c, rc) in [(0, 1, vals[0], vals[1], BLUE, g20["resolution component km²"]), (2, 3, vals[2], vals[3], GREEN, h20["resolution component km²"])]:
    ly = v1 + 400
    ax.annotate("", xy=(x1 - 0.12, ly + 560), xytext=(x0 + 0.28, v0 - 60), arrowprops=dict(arrowstyle="->", color=c, lw=0.9))
    ax.text(x1, ly, "Aggregation\n\u2212" + f"{abs(rc):,.0f} km\u00b2", ha="center", va="bottom", fontsize=8, color=c, linespacing=1.0)
sg = lambda v: ("\u2212" if v < 0 else "+") + f"{abs(v):,.0f}"
ax.text(4.4, 4380, "Product against ESA CCI\nGLC_FCS30D " + sg(g20['product component km²']) + " km\u00b2\nGHSL " + sg(h20['product component km²']) + " km\u00b2", ha="right", va="top", fontsize=8, linespacing=1.15)
ax.set_xticks(x); ax.set_xticklabels(["30 m", "300 m", "100 m", "300 m", "300 m"], fontsize=7)
for xc, nm in [(0.5, "GLC_FCS30D"), (2.5, "GHSL"), (4, "ESA CCI")]: ax.text(xc, -0.12, nm, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=7)
ax.set_ylim(0, 4400); ax.set_xlim(-0.5, 4.5); ax.set_ylabel("Urban land (km²)"); ax.tick_params(axis="x", length=0)
ax = fig.add_subplot(top[0, 1])
ca = {"GLC30": pd.read_csv(os.path.join(T, "class_areas_GLC30.csv")), "ESA300": pd.read_csv(os.path.join(T, "class_areas_ESA300.csv")),
      "GHSL100": pd.read_csv(os.path.join(MR_TAB, "class_areas_GHSL100.csv"))}
for p in P3:
    s = ca[p]; s = s[(s.class_id == 1) & (s.year >= 2000)].sort_values("year")
    ax.plot(s.year, s.area_km2, color=PC[p], marker=PM[p], markersize=4)
    nm = {"GLC30": "GLC_FCS30D\n30 m", "GHSL100": "GHSL\n100 m", "ESA300": "ESA CCI\n300 m"}[p]
    ax.text(2022.3, s.area_km2.iloc[-1] + {"GHSL100": -230}.get(p, 0), nm, color=PC[p], fontsize=8, va="center", ha="left", linespacing=1.0)
gd = pd.read_csv(os.path.join(RES, "gisd30_national.csv")).sort_values("year")
ax.plot(gd.year, gd.native_km2, "--", color=PINK, marker="D", markersize=3.5, lw=1.1)
ax.text(2022.3, gd.native_km2.iloc[-1] + 330, "GISD30\n30 m", color=PINK, fontsize=8, va="center", ha="left", linespacing=1.0)
ax.set_xlim(1998, 2032); ax.set_ylim(0, 4400); ax.set_xticks([2000, 2010, 2020]); ax.set_xlabel("Year"); ax.set_ylabel("Urban land (km²)")
ax = fig.add_subplot(top[0, 2])
for prod, p, ls, mk in [("GLC_FCS30D 30 m", "GLC30", "-", "o"), ("GHSL 100 m", "GHSL100", "--", "s")]:
    s = t[t["product"] == prod].sort_values("year")
    ax.plot(s.year, s["resolution share (%)"], ls, color=PC[p], marker=mk, markersize=4, label={"GLC30": "30 m vs 300 m", "GHSL100": "100 m vs 300 m"}[p])
ax.set_ylim(0, 112); ax.set_yticks([0, 20, 40, 60, 80, 100]); ax.set_xticks([2000, 2010, 2020]); ax.set_xlabel("Year"); ax.set_ylabel("Aggregation share of the gap (%)")
ax.legend(loc="lower left", fontsize=7.5)
for a_, l in zip(fig.axes, "abc"): a_.text(-0.02, 1.04, l, transform=a_.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
with rasterio.open(os.path.join(H, "LandArea300_GLC30.tif")) as r: land = r.read(1); ext = [r.bounds.left, r.bounds.right, r.bounds.bottom, r.bounds.top]
land = np.where(land > 0, land, 0.0)
def rd(p):
    with rasterio.open(p) as r: return np.clip(r.read(1).astype(float), 0, 1)
fg = rd(os.path.join(H, "UrbanFrac300_GLC30_2020.tif")) * 100
with rasterio.open(os.path.join(H, "GLC300maj_2020.tif")) as r: cg = (r.read(1) == 1) * 100.0
fh = rd(os.path.join(MR_HARM, "UrbanFrac300_GHSL100_2020.tif")) * 100; ch = (fh > 50) * 100.0
rows = [("GLC_FCS30D, 30 m", fg, "Blues", "Urban land (% of land)"), ("GLC_FCS30D, aggregated\nto 300 m", cg, "Blues", "Urban land (% of land)"),
        ("Removed by\naggregation", np.clip(fg - cg, 0, None), "Purples", "Removed (% of land)"),
        ("GHSL, 100 m", fh, "Greens", "Urban land (% of land)"), ("GHSL, aggregated\nto 300 m", ch, "Greens", "Urban land (% of land)"),
        ("Removed by\naggregation", np.clip(fh - ch, 0, None), "Purples", "Removed (% of land)")]
for i, (lbl, a, cm, lt) in enumerate(rows):
    ax = fig.add_subplot(gm[i // 3, i % 3]); cmap, norm, cols = class_cmap(cm)
    ax.imshow(agg_km(a, land), extent=ext, cmap=cmap, norm=norm, interpolation="nearest")
    draw_bounds(ax); mapax(ax); ax.set_ylim(20.0, 26.68)
    ax.text(0.93, 0.985, lbl, transform=ax.transAxes, ha="right", va="top", fontsize=8)
    class_legend(ax, cols, lt, loc="lower right", anchor=(0.80, 0.0)); geo_axes(ax, left=(i % 3 == 0), bottom=(i // 3 == 1))
    ax.text(-0.03, 1.0, "defghi"[i], transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="top")
save(fig, "Figure1_resolution")
