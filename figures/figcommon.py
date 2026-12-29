# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
from config import SDM_DATA, SDM_WORK, SDM_RASTERS, REV, TAB_MS, MR_HARM, MR_TAB, SUPP, RES
from matplotlib.patches import Patch
plt.rcParams.update({"lines.linewidth": 1.2, "lines.markersize": 4, "axes.grid": False})
P3 = ["GLC30", "GHSL100", "ESA300"]
PC = {"GLC30": BLUE, "GHSL100": GREEN, "ESA300": ORANGE}
PN = {"GLC30": "GLC_FCS30D 30 m", "GHSL100": "GHSL 100 m", "ESA300": "ESA CCI 300 m"}
PM = {"GLC30": "o", "GHSL100": "s", "ESA300": "^"}
BINS = [-1e-9, 1e-9, 1, 2.5, 5, 10, 25, 1e9]
BLAB = ["0", "0 to 1", "1 to 2.5", "2.5 to 5", "5 to 10", "10 to 25", "> 25"]
def class_cmap(name):
    cols = ["#f0f0f0"] + [plt.get_cmap(name)(v) for v in np.linspace(0.18, 1.0, 6)]
    return ListedColormap(cols), BoundaryNorm(BINS, 7), cols
def geo_axes(ax, left=True, bottom=True):
    ax.set_axis_on(); ax.grid(False)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_linewidth(0.5)
    ax.set_xticks([89, 90, 91, 92]); ax.set_xticklabels([f"{v}\u00b0E" for v in (89, 90, 91, 92)] if bottom else [])
    ax.set_yticks([21, 22, 23, 24, 25, 26]); ax.set_yticklabels([f"{v}\u00b0N" for v in (21, 22, 23, 24, 25, 26)] if left else [])
    ax.tick_params(length=2, width=0.5, labelsize=8, pad=1.5)
def class_legend(ax, cols, title_, loc="lower left", anchor=(-0.02, -0.02)):
    h = [Patch(facecolor=c, edgecolor="#bbbbbb", linewidth=0.3) for c in cols]
    leg = ax.legend(h, BLAB, title=title_, ncol=2, loc=loc, bbox_to_anchor=anchor, fontsize=8, title_fontsize=8,
                    handlelength=1.1, handleheight=0.8, columnspacing=0.6, labelspacing=0.2, handletextpad=0.4, borderaxespad=0.1)
    leg._legend_box.align = "left"
    return leg
def bd_layers():
    return bnd, adm
def draw_bounds(ax, color="#9a9a9a", lw=0.45):
    adm.boundary.plot(ax=ax, color=color, linewidth=lw); bnd.boundary.plot(ax=ax, color=color, linewidth=lw)
def sp3():
    return pd.read_csv(os.path.join(SDM_DATA, "sdm_species.csv"))
def lab(v, nd=0): return f"{v:,.{nd}f}"
def agg_km(a, land, f=3):
    h, w = a.shape[0] // f, a.shape[1] // f
    L = land[:h * f, :w * f].reshape(h, f, w, f).sum(axis=(1, 3)); U = (a * land)[:h * f, :w * f].reshape(h, f, w, f).sum(axis=(1, 3))
    return np.where(L > 0, U / np.where(L > 0, L, 1), np.nan)
