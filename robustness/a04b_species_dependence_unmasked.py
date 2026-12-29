# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd, rasterio
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import SDM_RASTERS, WORK, OUT
UNM = UNM
DROP = {"Hemidactylus_flaviviridis"}
P = ["GLC30", "GHSL100", "ESA300"]; BLOCK = 50; CL = 10; SEED = 20261125

def stage_matrix():
    z = np.load(f"{WORK}/urban_sdm_grid.npz"); L, CA = z["L"], z["CA"]; nval = np.load(f"{WORK}/nval.npy"); irr = np.load(f"{WORK}/irr.npy")
    meta = pd.read_csv(os.path.join(SDM_RASTERS, "targetRepresentation_taxonomicDetails_up3.csv"))
    valid = nval == len(meta); half = L / CA > 0.5
    with rasterio.open(os.path.join(UNM, f"Binary{meta.species.iloc[0]}.tif")) as rr: uvalid = rr.read(1) != rr.nodata
    A = (valid & (irr > -1e30) & half) | (uvalid & ~valid & half)
    r, c = np.indices(L.shape); bid = (r // BLOCK) * (L.shape[1] // BLOCK + 1) + c // BLOCK; cid = (r // CL) * (L.shape[1] // CL + 1) + c // CL
    nb, nc = bid.max() + 1, cid.max() + 1
    lay = {f"{p}_{y}": z[f"{p}_{y}"] for p in P for y in (2000, 2020)}
    sp, H, Hc, Um = [], [], [], {k: [] for k in lay}
    for s in meta.species:
        if s in DROP: continue
        with rasterio.open(os.path.join(UNM, f"Binary{s}.tif")) as rr: m = (rr.read(1) == 1) & A
        if L[m].sum() <= 0: continue
        sp.append(s); H.append(np.bincount(bid[m], L[m], nb)); Hc.append(np.bincount(cid[m], L[m], nc))
        for k, v in lay.items(): Um[k].append(np.bincount(bid[m], v[m], nb))
    np.savez_compressed(f"{WORK}/species_blocks_unmasked.npz", species=np.array(sp), H=np.array(H), Hc=np.array(Hc), **{k: np.array(v) for k, v in Um.items()})

def test_block_bootstrap():
    rng = np.random.default_rng(1)
    H = rng.uniform(1, 2, (6, 5)); U = H * np.array([0.01, 0.01, 0.01, 0.03, 0.03, 0.03])[:, None]
    s = 100 * (U[:, [0, 0, 1]].sum(1) / H[:, [0, 0, 1]].sum(1))
    assert np.allclose(s, [1, 1, 1, 3, 3, 3])

def median_diff(x, thr): return np.median(x[thr]) - np.median(x[~thr])

def stage_tests():
    import statsmodels.formula.api as smf
    from scipy.cluster.hierarchy import linkage, fcluster
    test_block_bootstrap()
    d = np.load(f"{WORK}/species_blocks_unmasked.npz"); meta = pd.read_csv(os.path.join(SDM_RASTERS, "targetRepresentation_taxonomicDetails_up3.csv")).set_index("species")
    sp = d["species"]; H = d["H"]; st = meta.loc[sp, "threatStatus"].values; keep = st != "Data Deficient"
    H = H[keep]; sp = sp[keep]; thr = st[keep] == "Threatened"; grp = meta.loc[sp, "group"].values; fam = meta.loc[sp, "family"].values
    share = {f"{p}_{y}": 100 * d[f"{p}_{y}"][keep].sum(1) / H.sum(1) for p in P for y in (2000, 2020)}
    stats_ = {f"{p}_{w}": (share[f"{p}_2020"] if w == "2020" else share[f"{p}_2020"] - share[f"{p}_2000"]) for p in P for w in ("2020", "gain")}
    Hc = d["Hc"][keep]; X = Hc / Hc.sum(1, keepdims=True)
    Z = linkage(np.sqrt(X), method="average", metric="euclidean")
    part = sys.argv[2] if len(sys.argv) > 2 else "all"; KS = {"perm20": (20,), "perm50": (50,)}.get(part, (20, 50) if part == "all" else ())
    rng = np.random.default_rng(SEED + {"all": 0, "perm20": 0, "perm50": 50, "boot": 99, "mixed": 7}[part]); rows = []
    for k in KS:
        cl = fcluster(Z, k, criterion="maxclust"); groups = [np.where(cl == c)[0] for c in np.unique(cl)]
        names = list(stats_); obs = np.array([median_diff(stats_[n], thr) for n in names]); null = np.empty((9999, len(names)))
        for i in range(null.shape[0]):
            t = thr.copy()
            for idx in groups: t[idx] = rng.permutation(t[idx])
            null[i] = [median_diff(stats_[n], t) for n in names]
        for j, n in enumerate(names):
            rows.append(dict(test=f"within-cluster permutation, k={k}", stat=n, observed=obs[j], p_two_sided=(1 + (np.abs(null[:, j]) >= abs(obs[j])).sum()) / (1 + null.shape[0])))
    nb = H.shape[1]; occ = np.where(H.sum(0) > 0)[0]; B = 999 if part in ("all", "boot") else 0; boot = {n: np.empty(B) for n in stats_}
    for b in range(B):
        pick = rng.choice(occ, occ.size, replace=True); w = np.bincount(pick, minlength=nb).astype(float)
        hh = H @ w; ok = hh > 0
        for p in P:
            s20 = np.full(len(sp), np.nan); s00 = np.full(len(sp), np.nan)
            s20[ok] = 100 * (d[f"{p}_2020"][keep] @ w)[ok] / hh[ok]; s00[ok] = 100 * (d[f"{p}_2000"][keep] @ w)[ok] / hh[ok]
            for w_, x in (("2020", s20), ("gain", s20 - s00)):
                v = ~np.isnan(x); boot[f"{p}_{w_}"][b] = np.median(x[v & thr]) - np.median(x[v & ~thr])
    for name, x in (stats_.items() if B else []):
        lo, hi = np.percentile(boot[name], [2.5, 97.5])
        rows.append(dict(test=f"spatial block bootstrap, {BLOCK} km blocks, {occ.size} blocks", stat=name, observed=median_diff(x, thr), ci_low=lo, ci_high=hi))
    cl = fcluster(Z, 50, criterion="maxclust")
    df = pd.DataFrame(dict(thr=thr.astype(int), la=np.log10(H.sum(1)), grp=grp, fam=fam, cl=cl, **{n: v for n, v in stats_.items()}))
    for name in (stats_ if part in ("all", "mixed") else []):
        m = smf.mixedlm(f"{name} ~ thr + la + C(grp)", df, groups=df["cl"]).fit(reml=True)
        ci = m.conf_int().loc["thr"]
        rows.append(dict(test="mixed model, random intercept per habitat cluster (k=50)", stat=name, observed=m.params["thr"], ci_low=ci[0], ci_high=ci[1], p_two_sided=m.pvalues["thr"]))
    out = pd.DataFrame(rows); out.to_csv(f"{OUT}/species_dependence_tests_unmasked.csv" if part == "all" else f"{WORK}/dep_unmasked_{part}.csv", index=False); print(out.round(4).to_string(index=False))

def stage_combine():
    out = pd.concat([pd.read_csv(f"{WORK}/dep_unmasked_{p}.csv") for p in ("perm20", "perm50", "boot", "mixed")], ignore_index=True)
    out.to_csv(f"{OUT}/species_dependence_tests_unmasked.csv", index=False); print(out.round(4).to_string(index=False))

if __name__ == "__main__":
    {"matrix": stage_matrix, "tests": stage_tests, "combine": stage_combine}[sys.argv[1]]()
