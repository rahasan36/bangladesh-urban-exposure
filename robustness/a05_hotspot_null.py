# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rcfg import WORK, OUT, REPO
sys.path.insert(0, os.path.join(REPO, "sdm"))
from gistar import gistar
P = ["GLC30", "GHSL100", "ESA300"]; NSHIFT = 999; MINSHIFT = 20; SEED = 20261125

def ratio(UH, S, A, L):
    S = S & A
    return (L[UH & S].sum() / L[UH].sum()) / (L[S].sum() / L[A].sum())

def test_ratio():
    A = np.ones((10, 10), bool); L = np.ones((10, 10)); UH = np.zeros_like(A); UH[:2] = True; S = np.zeros_like(A); S[:5] = True
    assert np.isclose(ratio(UH, S, A, L), 2.0)
    assert np.isclose(ratio(UH, np.roll(S, 5, axis=0), A, L), 0.0)

if __name__ == "__main__":
    test_ratio()
    z = np.load(f"{WORK}/urban_sdm_grid.npz"); L, CA = z["L"], z["CA"]; nval = np.load(f"{WORK}/nval.npy"); irr = np.load(f"{WORK}/irr.npy")
    rt = np.load(f"{WORK}/rich_t.npy").astype(float); A = (nval == 1098) & (irr > -1e30) & (L / CA > 0.5)
    surf = {"irreplaceability>=1": A & (irr >= 1), "threatened richness hotspots": (gistar(np.where(A, rt, 0.0), A) > 2.58) & A}
    rng = np.random.default_rng(SEED); H, W = A.shape; shifts = []
    while len(shifts) < NSHIFT:
        dy, dx = int(rng.integers(0, H)), int(rng.integers(0, W))
        if min(dy, H - dy) ** 2 + min(dx, W - dx) ** 2 >= MINSHIFT ** 2: shifts.append((dy, dx))
    rows = []
    for p in P:
        UH = (gistar(z[f"{p}_2020"] - z[f"{p}_2000"], A) > 2.58) & A
        for sn, S in surf.items():
            obs = ratio(UH, S, A, L); null = np.array([ratio(UH, np.roll(S, (dy, dx), axis=(0, 1)), A, L) for dy, dx in shifts])
            rows.append(dict(product=p, surface=sn, observed=obs, null_median=np.median(null), null_p95=np.percentile(null, 95), null_p05=np.percentile(null, 5),
                             p_greater=(1 + (null >= obs).sum()) / (1 + NSHIFT), p_less=(1 + (null <= obs).sum()) / (1 + NSHIFT)))
    out = pd.DataFrame(rows); out.to_csv(f"{OUT}/hotspot_null_toroidal.csv", index=False); print(out.round(3).to_string(index=False))
