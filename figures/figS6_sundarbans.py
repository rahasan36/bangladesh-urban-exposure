# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
from PIL import Image
import tempfile
from rasterio.features import rasterize
base = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "figure_inputs", "FigureS3_panels_ab.png"); b = sp3()
z = np.load(os.path.join(SDM_WORK, "urban_sdm_grid.npz")); Lg, CA = z["L"], z["CA"]
A = (np.load(os.path.join(SDM_WORK, "nval.npy")) == 1098) & (np.load(os.path.join(SDM_WORK, "irr.npy")) > -1e30) & (Lg / CA > 0.5)
ref = rasterio.open(os.path.join(SDM_RASTERS, "irreplacecable_areas_up2.tif"))
sund = rasterize([(pa[pa.NAME_ENG.str.contains("Sundarban", case=False)].geometry.union_all(), 1)], out_shape=ref.shape, transform=ref.transform, fill=0, dtype="uint8").astype(bool)
share = []
for s in b.species:
    with rasterio.open(os.path.join(SDM_RASTERS, f"{s}.tif")) as r: h = (r.read(1) == 1) & A
    share.append(Lg[h & sund].sum() / Lg[h].sum())
b["share_sundarbans"] = share; o = b[b.share_sundarbans > 0.5].copy()
o = o.sort_values("GLC30_2020").reset_index(drop=True)
STC = {"CR": PURPLE, "EN": PURPLE, "VU": PURPLE, "NT": PINK, "LC": PEACH, "DD": GRAY}
im = Image.open(base); Wpx, Hpx = im.size; CUT = int(round(Hpx * 0.535))
fig = plt.figure(figsize=(Wpx / 300, (Hpx - CUT) / 300), dpi=300)
ax = fig.add_axes([0.235, 0.115, 0.74, 0.84])
for i, r in o.iterrows():
    c = STC[r.nationalStatus]
    ax.plot([r.GLC30_2000, r.GLC30_2020], [i, i], color=c, lw=1.4, zorder=2)
    ax.plot(r.GHSL100_2020, i, "s", color=c, ms=4.5, zorder=3); ax.plot(r.ESA300_2020, i, "^", color=c, ms=5, zorder=3)
    ax.plot(r.GLC30_2000, i, "o", mfc="white", mec=c, mew=1.3, ms=5, zorder=4); ax.plot(r.GLC30_2020, i, "o", color=c, ms=5.5, zorder=4)
    xm = max(r.GLC30_2020, r.GLC30_2000, r.GHSL100_2020, r.ESA300_2020)
    ax.text(xm + 0.03, i, f"{r.nationalStatus}, {100 * r.share_sundarbans:.0f}% in Sundarbans", va="center", fontsize=7)
ax.set_yticks(range(len(o))); ax.set_yticklabels([" ".join(s.split("_")[:2]) for s in o.species], fontstyle="italic", fontsize=7.5)
ax.set_xlim(0, 1.3); ax.set_ylim(-0.6, len(o) - 0.4); ax.set_xlabel("Urban share of modeled habitat (%)")
h = [Line2D([], [], ls="", marker="o", mfc="white", mec="k", mew=1.3, ms=5), Line2D([], [], ls="", marker="o", color="k", ms=5.5),
     Line2D([], [], ls="", marker="s", color="k", ms=4.5), Line2D([], [], ls="", marker="^", color="k", ms=5)] + [Patch(color=c) for c in [PURPLE, PINK, PEACH, GRAY]]
ax.legend(h, ["GLC_FCS30D 30 m, 2000", "GLC_FCS30D 30 m, 2020", "GHSL 100 m, 2020", "ESA CCI 300 m, 2020", "Threatened", "Near Threatened", "Least Concern", "Data Deficient"],
          loc="lower right", fontsize=7, labelspacing=0.25, handlelength=1.4)
ax.text(-0.02, 1.0, "c", transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
tmp = os.path.join(tempfile.gettempdir(), "_s3c_tmp.png"); fig.savefig(tmp, dpi=300, facecolor="white"); plt.close(fig)
c_ = Image.open(tmp).convert("RGB").resize((Wpx, Hpx - CUT)); out = im.convert("RGB").copy(); out.paste(c_, (0, CUT))
XA = int(round(Wpx * 0.44)); sb = pd.read_csv(os.path.join(RES, "sundarbans_buffers.csv"))
fb = plt.figure(figsize=((Wpx - XA) / 300, CUT / 300), dpi=300); axb = fb.add_axes([0.17, 0.115, 0.8, 0.83])
ZC = {"r5_10": "#2CA25F", "r10_25": "#8FD19E", "r0_5": "#1B7A45", "core": "black"}; ZN = {"r5_10": "5 to 10 km", "r10_25": "10 to 25 km", "r0_5": "0 to 5 km", "core": "Core"}
PL = {"GLC30": ("-", "o"), "GHSL100": ("--", "s"), "ESA300": (":", "^")}
for (ds, zn), g in sb.groupby(["dataset", "zone"]):
    g = g.sort_values("year"); axb.plot(g.year, g.urban_pct, ls=PL[ds][0], marker=PL[ds][1], color=ZC[zn], ms=3.5, lw=1.2)
hz = [Line2D([], [], color=ZC[k], lw=1.6) for k in ZC]; hp = [Line2D([], [], color="black", ls=PL[k][0], marker=PL[k][1], ms=3.5) for k in PL]
axb.legend(hz + hp, [ZN[k] for k in ZC] + [PN[k] for k in PL], ncol=2, loc="upper left", fontsize=7, handlelength=2.2, columnspacing=0.8, labelspacing=0.25)
axb.set_xticks([2000, 2005, 2010, 2015, 2020]); axb.set_xlim(1999, 2021); axb.set_ylim(0, 1.75); axb.set_xlabel("Year"); axb.set_ylabel("Urban share of land (%)")
axb.text(-0.02, 1.0, "b", transform=axb.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
tb = os.path.join(tempfile.gettempdir(), "_s3b_tmp.png"); fb.savefig(tb, dpi=300, facecolor="white"); plt.close(fb)
b_ = Image.open(tb).convert("RGB").resize((Wpx - XA, CUT)); out.paste(Image.new("RGB", (Wpx - XA, CUT), "white"), (XA, 0)); out.paste(b_, (XA, 0)); os.remove(tb)
from rasterio.windows import from_bounds
from config import HARM
BB = (88.9, 21.5, 90.45, 23.1)
with rasterio.open(os.path.join(HARM, "GLC30_2000.tif")) as r0, rasterio.open(os.path.join(HARM, "GLC30_2020.tif")) as r1:
    win = from_bounds(*BB, transform=r0.transform).round_offsets().round_lengths(); wt = r0.window_transform(win)
    a0 = r0.read(1, window=win); a1 = r1.read(1, window=win)
uw = np.zeros(a0.shape, np.uint8); uw[a0 > 0] = 1; uw[(a0 == 1)] = 2; uw[(a0 != 1) & (a1 == 1)] = 3
F_ = 3; hh, ww = uw.shape[0] // F_, uw.shape[1] // F_; ab = uw[:hh * F_, :ww * F_].reshape(hh, F_, ww, F_).max(axis=(1, 3)).astype(float); ab[ab == 0] = np.nan
ext = [wt.c, wt.c + wt.a * uw.shape[1], wt.f + wt.e * uw.shape[0], wt.f]
core = gpd.GeoSeries([pa[pa.NAME_ENG.str.contains("Sundarban", case=False)].geometry.union_all()], crs=pa.crs).to_crs(32646)
RZ = [(0, "black", "-", "Sundarbans core"), (5000, "#1B7A45", "--", "0 to 5 km"), (10000, "#2CA25F", "--", "5 to 10 km"), (25000, "#8FD19E", "--", "10 to 25 km")]
fa = plt.figure(figsize=(XA / 300, CUT / 300), dpi=300); axa = fa.add_axes([0.005, 0.15, 0.99, 0.80]); axa.set_axis_off()
axa.imshow(ab, extent=ext, cmap=ListedColormap(["#e9e9e6", NAVY, "#d7191c"]), vmin=0.5, vmax=3.5, interpolation="nearest")
draw_bounds(axa, color="#9a9a9a", lw=0.4)
for d, c, ls, _ in RZ:
    g = core if d == 0 else core.buffer(d)
    g.to_crs(4326).boundary.plot(ax=axa, color=c, lw=1.0 if d == 0 else 0.9, ls=ls)
axa.set_xlim(ext[0], ext[1]); axa.set_ylim(ext[2], ext[3]); axa.set_aspect("equal"); axa.set_anchor("N")
for nm, xy in [("Khulna", (89.56, 22.86)), ("Mongla", (89.60, 22.50)), ("Satkhira", (89.07, 22.74)), ("Bagerhat", (89.79, 22.68)), ("Barishal", (90.35, 22.72))]:
    axa.text(xy[0], xy[1], nm, fontsize=8, ha="center", color="black", path_effects=[PEF.withStroke(linewidth=2, foreground="white")])
axa.legend([Patch(color=NAVY), Patch(color="#d7191c")] + [Line2D([], [], color=c, lw=1.0, ls=ls) for _, c, ls, _ in RZ],
           ["Urban in 2000", "Urban gain, 2000 to 2020"] + [l for *_, l in RZ], loc="upper left", bbox_to_anchor=(0.0, -0.005), ncol=2, fontsize=7, frameon=False,
           handlelength=2.2, columnspacing=1.2, labelspacing=0.25, borderaxespad=0.0)
fa.text(0.012, 0.995, "a", fontsize=13, fontweight="bold", ha="left", va="top")
ta = os.path.join(tempfile.gettempdir(), "_s3a_tmp.png"); fa.savefig(ta, dpi=300, facecolor="white"); plt.close(fa)
a_ = Image.open(ta).convert("RGB").resize((XA, CUT)); out.paste(a_, (0, 0)); os.remove(ta)
out.save(os.path.join(FIG_SUPP, "FigureS6_sundarbans.png")); out.save(os.path.join(FIG_SUPP, "FigureS6_sundarbans.pdf"), resolution=300); os.remove(tmp)
print(o[["species", "share_sundarbans", "GLC30_2020"]].round(3).to_string())
