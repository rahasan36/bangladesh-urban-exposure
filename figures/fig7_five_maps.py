# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

from figcommon import *
OUTA = os.path.join(RES)
dec = pd.read_csv(os.path.join(TAB_MS, "decomposition_300m.csv")); dec = dec[dec.year == 2020].set_index("product")
gn = pd.read_csv(os.path.join(OUTA, "gisd30_national.csv")).set_index("year").loc[2020]
bn = pd.read_csv(os.path.join(OUTA, "ghsl_built_national.csv")).set_index("year").loc[2020]
zb = pd.read_csv(os.path.join(TAB_MS, "pa_kba_core_buffer.csv")); zb = zb[zb.year == 2020]
zg = pd.read_csv(os.path.join(OUTA, "gisd30_zones.csv")); zh = pd.read_csv(os.path.join(OUTA, "ghsl_built_zones.csv")); zh = zh[zh.year == 2020]
s3 = sp3(); sg = pd.read_csv(os.path.join(OUTA, "gisd30_species.csv")); sb = pd.read_csv(os.path.join(OUTA, "ghsl_built_species.csv"))
su = pd.read_csv(os.path.join(OUTA, "sdm_species_unmasked.csv")); UCOL = {"GLC30": "GLC30_2020", "GISD30": "GISD30_2020", "GHSL100": "GHSL100_2020", "GHSLbuilt": "GHSLbuilt_2020", "ESA300": "ESA300_2020"}
hn = pd.read_csv(os.path.join(OUTA, "hotspot_null_irreplaceable_five_maps.csv")).set_index("product")
def zr(z, ft, col):
    g = lambda k: float(z[(z.feature_type == ft) & (z.zone == k)][col].iloc[0]); return g("r5_10") / g("core")
M = [("GLC30", "GLC_FCS30D\n30 m", BLUE, dec.loc["GLC_FCS30D 30 m", "fine resolution km²"], dec.loc["GLC_FCS30D 30 m", "aggregated to 300 m km²"], zb[zb["product"] == "GLC30"], "urban_pct", s3, "GLC30_2020"),
     ("GISD30", "GISD30\n30 m", PINK, gn.native_km2, gn.majority300_km2, zg, "pct2020", sg, "s2020"),
     ("GHSL100", "GHSL\n100 m", GREEN, dec.loc["GHSL 100 m", "fine resolution km²"], dec.loc["GHSL 100 m", "aggregated to 300 m km²"], zb[zb["product"] == "GHSL100"], "urban_pct", s3, "GHSL100_2020"),
     ("GHSLbuilt", "GHSL built-up\nsurface, 100 m", "black", bn.built_km2, bn.majority300_km2, zh, "pct", sb, "s2020"),
     ("ESA300", "ESA CCI\n300 m", ORANGE, dec.loc["GLC_FCS30D 30 m", "ESA CCI km²"], np.nan, zb[zb["product"] == "ESA300"], "urban_pct", s3, "ESA300_2020")]
rng = np.random.default_rng(20261125)
def med_ratio(d, c, B=2000):
    t = d[d.threatStatus == "Threatened"][c].to_numpy(); n = d[d.threatStatus == "Non-threatened"][c].to_numpy()
    bt = np.median(rng.choice(t, (B, t.size)), axis=1) / np.median(rng.choice(n, (B, n.size)), axis=1)
    return np.median(t) / np.median(n), np.percentile(bt, 2.5), np.percentile(bt, 97.5)
fig = plt.figure(figsize=(W, 4.9))
gs = GridSpec(2, 2, figure=fig, wspace=0.10, hspace=0.42, left=0.12, right=0.99, top=0.97, bottom=0.10)
y = np.arange(len(M))[::-1] * 1.0; AX = [fig.add_subplot(gs[i // 2, i % 2]) for i in range(4)]
for k, (p, nm, c, nat, agg, z, zc, sd, scol) in enumerate(M):
    yy = y[k]
    a = AX[0]; a.plot(nat, yy, "o", color=c, ms=6, zorder=3)
    if np.isfinite(agg):
        a.plot(agg, yy, "o", color=c, mfc="white", mew=1.2, ms=6, zorder=3); a.plot([agg, nat], [yy, yy], color=c, lw=1.0, zorder=2)
        sh = agg / nat * 100; a.text(nat + 160, yy, (f"{sh:.0f}%" if sh >= 1 else "<1%") + " retained", va="center", ha="left", fontsize=8, color=c)
    a = AX[1]; pa, kb = zr(z, "PA", zc), zr(z, "KBA", zc)
    a.plot([kb, pa], [yy, yy], color=c, lw=0.8, alpha=0.6); a.plot(pa, yy, "o", color=c, ms=6, zorder=3); a.plot(kb, yy, "s", color=c, mfc="white", mew=1.2, ms=5.5, zorder=3)
    a = AX[2]; v1 = int((sd[scol] > 1).sum()); v2 = int(((sd[scol] > 1) & (sd.threatStatus == "Threatened")).sum())
    uc = UCOL[p]; u1 = int((su[uc] > 1).sum()); u2 = int(((su[uc] > 1) & (su.threatStatus == "Threatened")).sum())
    for (aa, tt, dy, filled) in [(v1, v2, 0.17, True), (u1, u2, -0.17, False)]:
        a.plot([max(tt, 0.8), max(aa, 0.8)], [yy + dy] * 2, color=c, lw=0.8, ls="-" if filled else "--")
        a.plot(max(aa, 0.8), yy + dy, "o", color=c, ms=5.5, mfc=c if filled else "white", mew=1.2, zorder=3)
        a.plot(max(tt, 0.8), yy + dy, "D", color=c, ms=4.6, mfc=c if filled else "white", mew=1.2, zorder=3)
    a = AX[3]; r, lo, hi = med_ratio(sd, scol); a.plot([lo, hi], [yy + 0.17] * 2, color=c, lw=1.3); a.plot(r, yy + 0.17, "o", color=c, ms=5.5, zorder=3)
    ru, lou, hiu = med_ratio(su, uc); a.plot([lou, hiu], [yy - 0.17] * 2, color=c, lw=1.2, ls="--"); a.plot(ru, yy - 0.17, "o", color=c, mfc="white", mew=1.2, ms=5.5, zorder=3)
    print(p, round(nat), agg, round(pa, 1), round(kb, 1), v1, v2, u1, u2, [round(v, 2) for v in (r, lo, hi, ru, lou, hiu)])
for i, a in enumerate(AX):
    a.set_yticks(y); a.set_ylim(-0.6, len(M) - 0.4); a.tick_params(axis="y", length=0)
    if i % 2 == 0:
        a.set_yticklabels([m[1] for m in M])
        for t, m in zip(a.get_yticklabels(), M): t.set_color(m[2] if m[2] != "black" else "black")
    else: a.set_yticklabels([])
AX[0].set_xlim(-100, 5200); AX[0].set_xticks([0, 1000, 2000, 3000, 4000]); AX[0].set_xlabel("Urban land, 2020 (km²)")
AX[1].set_xlim(0, 20); AX[1].set_xticks([0, 5, 10, 15, 20]); AX[1].set_xlabel("Urban share of the 5 to 10 km buffer ÷ core share")
AX[2].set_xscale("log"); AX[2].set_xlim(0.6, 2500); AX[2].set_xticks([1, 10, 100, 1000]); AX[2].set_xticklabels(["1", "10", "100", "1,000"]); AX[2].set_xlabel("Species above 1% urban habitat")
AX[3].axvline(1, color="black", lw=0.6, ls=":"); AX[3].set_xlim(0.15, 1.25); AX[3].set_xticks([0.25, 0.5, 0.75, 1.0]); AX[3].set_xlabel("Threatened ÷ non-threatened median urban share")
G = "#555555"
AX[0].legend([Line2D([], [], color=G, marker="o", ls="", ms=6), Line2D([], [], color=G, marker="o", mfc="white", mew=1.2, ls="", ms=6)], ["Native resolution", "Aggregated to 300 m"], loc="lower right", handletextpad=0.3, borderaxespad=0.2)
AX[1].legend([Line2D([], [], color=G, marker="o", ls="", ms=6), Line2D([], [], color=G, marker="s", mfc="white", mew=1.2, ls="", ms=5.5)], ["PAs", "KBAs"], loc="lower right", handletextpad=0.3, borderaxespad=0.2)
AX[2].legend([Line2D([], [], color=G, marker="o", ls="", ms=5.5), Line2D([], [], color=G, marker="D", ls="", ms=4.6), Line2D([], [], color=G, ls="-", lw=0.8), Line2D([], [], color=G, ls="--", lw=0.8, marker="o", mfc="white", ms=5)],
             ["All species", "Threatened", "Mask in place", "Mask removed"], loc="upper left", ncol=1, handlelength=1.6, handletextpad=0.3, borderaxespad=0.2)
AX[3].legend([Line2D([], [], color=G, marker="o", ls="-", ms=5.5), Line2D([], [], color=G, marker="o", mfc="white", mew=1.2, ls="--", ms=5.5)], ["Mask in place", "Mask removed"], loc="center left", bbox_to_anchor=(0.0, (y[3] + 0.6) / (len(M) + 0.2)), handlelength=1.8, handletextpad=0.3, borderaxespad=0.2, frameon=True, edgecolor="#9a9a9a", facecolor="white", framealpha=1, fancybox=False)
for a, l in zip(AX, "abcd"): a.text(-0.02 if a in (AX[1], AX[3]) else -0.33, 1.02, l, transform=a.transAxes, fontsize=13, fontweight="bold", ha="right", va="bottom")
save(fig, "Figure7_five_maps")
