# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, rasterio
from pyproj import Transformer

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
from config import HARM, MR, VAL, RES
KEY = os.path.join(VAL, "validation_sample_key.csv")
LAB = os.path.join(VAL, "validation_points_labeled.csv")
WTS = os.path.join(VAL, "strata_weights.csv")
MASK, GLC, ESA = (os.path.join(HARM, f) for f in ("mask_glc30.tif", "GLC30_2020.tif", "ESA300_2020.tif"))
GHSL = os.path.join(MR, "GHSL_f1_2020_builtfrac.tif")
OUT = VAL
POST = os.path.join(OUT, "poststrata_weights.csv")
T_GHSL, SEED, POOL, B = 0.225, 20261228, 1_500_000, 2000
MAPS = [("glc30", "GLC_FCS30D 30 m"), ("ghsl100", "GHSL-derived 100 m"), ("esa300", "ESA CCI 300 m")]

def read_maps(lon, lat):
    with rasterio.open(ESA) as r:
        a = r.read(1); rr, cc = rasterio.transform.rowcol(r.transform, lon, lat); e = a[np.clip(rr, 0, r.height - 1), np.clip(cc, 0, r.width - 1)]
    with rasterio.open(GHSL) as r:
        a = r.read(1); x, y = Transformer.from_crs(4326, r.crs, always_xy=True).transform(lon, lat); rr, cc = rasterio.transform.rowcol(r.transform, x, y)
        f = a[np.clip(rr, 0, r.height - 1), np.clip(cc, 0, r.width - 1)]
    return (e == 1).astype(int), (f >= T_GHSL).astype(int), f

def poststrata_weights():
    rng = np.random.default_rng(SEED)
    with rasterio.open(MASK) as m: W, S, E, N = m.bounds; T = m.transform; H = m.height
    lat = np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(S)), np.sin(np.radians(N)), POOL))); lon = rng.uniform(W, E, POOL)
    row = np.floor((lat - T.f) / T.e).astype(int); col = np.floor((lon - T.c) / T.a).astype(int)
    k = (row >= 0) & (row < H); lat, lon, row, col = lat[k], lon[k], row[k], col[k]
    ins = np.zeros(lat.size, bool); g = np.zeros(lat.size, np.uint8)
    with rasterio.open(MASK) as m, rasterio.open(GLC) as r:
        for r0 in range(0, H, 1000):
            sel = (row >= r0) & (row < r0 + 1000)
            if not sel.any(): continue
            win = rasterio.windows.Window(0, r0, m.width, min(1000, H - r0))
            mk = m.read(1, window=win); gl = r.read(1, window=win)
            ins[sel] = mk[row[sel] - r0, col[sel]] > 0; g[sel] = gl[row[sel] - r0, col[sel]]
    lat, lon, g = lat[ins], lon[ins], (g[ins] == 1).astype(int)
    e, h, _ = read_maps(lon, lat)
    p = pd.DataFrame(dict(glc30=g, esa300=e, ghsl100=h)).value_counts().rename("pool_n").reset_index()
    p["share"] = p.pool_n / p.pool_n.sum(); p.to_csv(POST, index=False)

def cell_key(df): return df.glc30.astype(str) + df.esa300.astype(str) + df.ghsl100.astype(str)

def ps_weights(df, dw, P):
    c = cell_key(df).values; out = np.zeros(len(df))
    for k, s in P.items():
        sel = c == k
        if sel.any(): out[sel] = s * dw[sel] / dw[sel].sum()
    return out / out.sum()

def metrics(df, w, maps):
    r = df.built_up.values; res = {}
    for c, _ in maps:
        m = df[c].values
        res[c] = dict(OA=(w * (m == r)).sum(), UA=(w * m * r).sum() / (w * m).sum(), PA=(w * m * r).sum() / (w * r).sum(),
                      UA_non=(w * (1 - m) * (1 - r)).sum() / (w * (1 - m)).sum(), PA_non=(w * (1 - m) * (1 - r)).sum() / (w * (1 - r)).sum(),
                      map_share=(w * m).sum())
    res["ref"] = dict(ref_share=(w * r).sum(), built_surface=(w * df.built_pct_30m.values / 100).sum())
    return res

def boot(df, dw, P, fn):
    rng = np.random.default_rng(SEED + 1); h = df.stratum.values; idx = {s: np.where(h == s)[0] for s in np.unique(h)}; reps = []
    for _ in range(B):
        i = np.concatenate([rng.choice(v, v.size, replace=True) for v in idx.values()]); d = df.iloc[i].reset_index(drop=True)
        reps.append(fn(d, ps_weights(d, dw[i], P)))
    return reps

def flat(res): return {(a, b): v for a, dd in res.items() for b, v in dd.items()}

def test():
    rng = np.random.default_rng(3); N = 300000
    old = rng.random(N) < 0.10; new = np.where(old, rng.random(N) < 0.6, rng.random(N) < 0.01)
    ref = np.where(new, rng.random(N) < 0.4, rng.random(N) < 0.01).astype(int)
    pop = pd.DataFrame(dict(glc30=new.astype(int), esa300=0, ghsl100=0, built_up=ref, built_pct_30m=ref * 60, stratum=np.where(old, "B", "A")))
    P = (cell_key(pop).value_counts() / N).to_dict(); true_ua = ref[new].mean(); true_ref = ref.mean()
    wh = pop.stratum.value_counts(normalize=True).to_dict(); est = []
    for _ in range(300):
        i = np.r_[rng.choice(np.where(~old)[0], 250, replace=False), rng.choice(np.where(old)[0], 250, replace=False)]
        d = pop.iloc[i].reset_index(drop=True); dw = d.stratum.map(wh).values / 250
        m = metrics(d, ps_weights(d, dw, P), [("glc30", "")]); est.append([m["glc30"]["UA"], m["ref"]["ref_share"]])
    e = np.array(est)
    assert abs(e[:, 0].mean() - true_ua) < 0.02 and abs(e[:, 1].mean() - true_ref) < 0.003
    print("synthetic check passed: UA true", round(true_ua, 3), "est", round(e[:, 0].mean(), 3), " ref share true", round(true_ref, 4), "est", round(e[:, 1].mean(), 4))

if __name__ == "__main__":
    test()
    if not os.path.exists(POST): poststrata_weights(); print("post-strata weights written"); raise SystemExit
    P = pd.read_csv(POST, dtype={"glc30": str, "esa300": str, "ghsl100": str}); P = dict(zip(P.glc30 + P.esa300 + P.ghsl100, P.share))
    k = pd.read_csv(KEY); lab = pd.read_csv(LAB); lab = lab.loc[:, ~lab.columns.str.startswith("Unnamed")]
    d = k.merge(lab[["point_id", "built_up", "built_pct_30m", "wayback_release", "image_date", "confidence", "notes"]], on="point_id", validate="1:1")
    with rasterio.open(GLC) as r: d["glc30"] = (np.array([v[0] for v in r.sample(zip(d.lon, d.lat))]) == 1).astype(int)
    d["esa300"], d["ghsl100"], d["ghsl_frac"] = read_maps(d.lon.values, d.lat.values)
    assert (d.glc30 == d.glc_urban).all() and (d.esa300 == d.esa_urban).all()
    d["img_year"] = pd.to_datetime(d.image_date).dt.year
    wh = pd.read_csv(WTS).set_index("stratum").pool_share
    d.to_csv(os.path.join(OUT, "validation_joined.csv"), index=False)
    rows = []
    for sn, sel in [("all", np.ones(len(d), bool)), ("image 2019-2021", d.img_year.between(2019, 2021).values), ("confidence 2 or 3", (d.confidence >= 2).values)]:
        dd = d[sel].reset_index(drop=True); dw = (dd.stratum.map(wh) / dd.groupby("stratum").stratum.transform("size")).values
        est = flat(metrics(dd, ps_weights(dd, dw, P), MAPS)); reps = [flat(x) for x in boot(dd, dw, P, lambda a, b: metrics(a, b, MAPS))]
        for key, v in est.items():
            bs = np.array([x[key] for x in reps]); rows.append(dict(subset=sn, n=len(dd), item=key[0], measure=key[1], est=100 * v, lo=100 * np.nanpercentile(bs, 2.5), hi=100 * np.nanpercentile(bs, 97.5)))
    acc = pd.DataFrame(rows); acc.to_csv(os.path.join(OUT, "accuracy_by_map.csv"), index=False)
    pd.set_option("display.width", 250); print(acc.round(2).to_string())
    dw = (d.stratum.map(wh) / d.groupby("stratum").stratum.transform("size")).values
    ZONES = [("core", ["core"]), ("0-5 km", ["0-5 km"]), ("5-10 km", ["5-10 km"]), ("10-25 km", ["10-25 km"]), ("0-25 km", ["0-5 km", "5-10 km", "10-25 km"]), ("outside 25 km", ["outside"])]
    def zfn(a, w):
        out = {}
        for zn, zs in ZONES:
            x = a.zone.isin(zs).values
            for c in ["built_up", "glc30", "ghsl100", "esa300"]: out[(zn, c)] = (w * x * a[c].values).sum() / (w * x).sum()
        return out
    est = zfn(d, ps_weights(d, dw, P)); reps = boot(d, dw, P, zfn); zr = []
    for (zn, c), v in est.items():
        bs = np.array([x[(zn, c)] for x in reps]); zr.append(dict(zone=zn, n=int(d.zone.isin(dict(ZONES)[zn]).sum()), layer=c, est=100 * v, lo=100 * np.nanpercentile(bs, 2.5), hi=100 * np.nanpercentile(bs, 97.5)))
    zr = pd.DataFrame(zr); zr.to_csv(os.path.join(OUT, "urban_share_by_zone.csv"), index=False); print(zr.round(2).to_string())
    w = ps_weights(d, dw, P)
    for c, nm in MAPS:
        m = d[c].values == 1; ww = w[m]
        print(nm, "map-urban cells: mean built share", round((ww * d.built_pct_30m.values[m]).sum() / ww.sum(), 1), "with some built-up", round(100 * (ww * (d.built_pct_30m.values[m] > 0)).sum() / ww.sum(), 1),
              "20-40 percent", round(100 * (ww * d.built_pct_30m.between(20, 40).values[m]).sum() / ww.sum(), 1), "confidence 1", round(100 * (ww * (d.confidence.values[m] == 1)).sum() / ww.sum(), 1))
    print("labels:", int(d.built_up.sum()), "built-up;", int(d.img_year.between(2019, 2021).sum()), "with image dates 2019-2021; years", d.img_year.min(), "to", d.img_year.max(), "; releases", d.wayback_release.value_counts().to_dict())

    def comp(a, w, m):
        r = a.built_up.values; bp = a.built_pct_30m.values; out = {}
        out["ref_share"] = (w * m * r).sum() / (w * m).sum(); out["built_surface"] = (w * m * bp / 100).sum() / (w * m).sum()
        for c, _ in MAPS:
            u = a[c].values * m; ru = r * m
            out[(c, "map_share")] = (w * u).sum() / (w * m).sum()
            out[(c, "OA")] = (w * m * (a[c].values == r)).sum() / (w * m).sum()
            out[(c, "UA")] = (w * u * r).sum() / (w * u).sum() if (w * u).sum() > 0 else np.nan
            out[(c, "PA")] = (w * u * r).sum() / (w * ru).sum() if (w * ru).sum() > 0 else np.nan
            out[(c, "any_built")] = (w * u * (bp > 0)).sum() / (w * u).sum() if (w * u).sum() > 0 else np.nan
            out[(c, "built_20_40")] = (w * u * ((bp >= 20) & (bp <= 40))).sum() / (w * u).sum() if (w * u).sum() > 0 else np.nan
            out[(c, "mean_built")] = (w * u * bp).sum() / (w * u).sum() / 100 if (w * u).sum() > 0 else np.nan
        return out
    groups = [("All points", np.ones(len(d), bool), "subset"), ("Images 2019 to 2021", d.img_year.between(2019, 2021).values, "subset"),
              ("Confidence 2 or 3", (d.confidence >= 2).values, "subset"), ("Within 25 km of PAs and KBAs", d.zone.isin(["0-5 km", "5-10 km", "10-25 km"]).values, "domain"),
              ("PA and KBA cores", (d.zone == "core").values, "domain")]
    tab = []
    for gn, sel, kind in groups:
        if kind == "subset":
            dd = d[sel].reset_index(drop=True); dwx = (dd.stratum.map(wh) / dd.groupby("stratum").stratum.transform("size")).values
            fn = lambda a, w: comp(a, w, np.ones(len(a), bool)); est = fn(dd, ps_weights(dd, dwx, P)); reps = boot(dd, dwx, P, fn)
        else:
            col = sel
            fn = lambda a, w, z=gn: comp(a, w, a.zone.isin(["0-5 km", "5-10 km", "10-25 km"]).values if z.startswith("Within") else (a.zone == "core").values)
            est = fn(d, ps_weights(d, dw, P)); reps = boot(d, dw, P, fn)
        for k, v in est.items():
            bs = np.array([x[k] for x in reps], float)
            tab.append(dict(group=gn, n=int(sel.sum()), layer=k[0] if isinstance(k, tuple) else "interpreted", measure=k[1] if isinstance(k, tuple) else k,
                            est=100 * v, lo=100 * np.nanpercentile(bs, 2.5), hi=100 * np.nanpercentile(bs, 97.5), n_map_urban=int((d[k[0]].values[sel] == 1).sum()) if isinstance(k, tuple) else np.nan))
    tab = pd.DataFrame(tab); tab.to_csv(os.path.join(OUT, "validation_table.csv"), index=False); print(tab.round(2).to_string())
