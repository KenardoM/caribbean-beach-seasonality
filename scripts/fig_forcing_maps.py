"""Figure 11: season of the annual peak in shore-normal wave power and in sea level.

Part of the archive for Matherson, "Carried Off or Covered Up?". Run from the repository root:
    python scripts/fig_forcing_maps.py
Reads results/tables/ and writes results/figures/Figure_11.png and .pdf.
Needs numpy, pandas and matplotlib and basemap.
"""
from pathlib import Path
import matplotlib as mpl
ROOT = Path(__file__).resolve().parents[1]
T = str(ROOT / "results" / "tables") + "/"
OUT = ROOT / "results" / "figures"
mpl.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                      "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                      "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
                      "axes.titleweight": "normal", "savefig.dpi": 300, "savefig.bbox": "tight", "pdf.fonttype": 42})


def panel_letter(ax, letter, dx=-0.18, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")

import numpy as np, pandas as pd, matplotlib.pyplot as plt, matplotlib as mpl
from matplotlib.lines import Line2D
from mpl_toolkits.basemap import Basemap
s17 = pd.read_csv(T + "TableS17_forcing_seasonality.csv"); t5 = pd.read_csv(T + "Table05_glint_aware_fits.csv")
d = s17.merge(t5[["site_id", "lat", "lon"]], on="site_id")
SEAS = [("Nov–Feb", [11, 12, 1, 2], "#1F5FA8", "o"), ("Mar–May", [3, 4, 5], "#4DAF4A", "^"), ("Jun–Aug", [6, 7, 8], "#E6C229", "s"), ("Sep–Oct", [9, 10], "#D9822B", "D")]
for col in ["Pn_peak_month", "sla_peak_month"]:
    mo = np.floor(d[col]).astype(int)
    print(col, {n: int(np.isin(mo, ms).sum()) for n, ms, _, _ in SEAS})
# Shows: Two maps of the 241 beaches with wave data, coloured by season of the peak: shore-normal wave power peaks Nov–Feb at 139 beaches, sea level peaks Sep–Oct at 187; the two peak in different seasons almost everywhere.
# Methods:
# 1. Hourly ERA5 waves at a point offshore of each beach were averaged by month and turned into shore-normal wave power, 0.49·Hs²·T projected on the beach normal (onshore only).
# 2. Monthly DUACS sea-level anomaly was taken at the nearest ocean cell.
# 3. An annual harmonic and trend were fitted to each monthly series, and its peak month is mapped as one of four seasons.
# 4. Coastlines: GSHHS intermediate resolution (basemap-data); 2 beaches without ERA5 waves are left out.
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw=dict(wspace=0.05))
for ax, col, title in zip(axs, ["Pn_peak_month", "sla_peak_month"], ["Peak of shore-normal wave power", "Peak of sea level"]):
    m = Basemap(projection="merc", llcrnrlon=-90.5, llcrnrlat=8, urcrnrlon=-59, urcrnrlat=27.8, resolution="i", ax=ax)
    m.fillcontinents(color="#E3E3E3", lake_color="white"); m.drawcoastlines(linewidth=0.25, color="#9A9A9A")
    m.drawmapboundary(linewidth=0.6, color="0.5")
    m.drawparallels([10, 15, 20, 25], labels=[ax is axs[0], 0, 0, 0], color="none", fontsize=7)
    m.drawmeridians([-85, -75, -65], labels=[0, 0, 0, 1], color="none", fontsize=7)
    mo = np.floor(d[col]).astype(int)
    for name, ms, c, mk in SEAS:
        sel = np.isin(mo, ms)
        xx, yy = m(d.lon.values[sel], d.lat.values[sel])
        ax.scatter(xx, yy, c=c, marker=mk, s=12, edgecolor="0.15", linewidth=0.3, zorder=5)
    ax.set_title(title, loc="left", fontsize=8)
for a, l in zip(axs, "ab"): panel_letter(a, l, dx=-0.06, dy=1.03)
h = [Line2D([], [], marker=mk, ls="", color=c, mec="0.15", mew=0.3, ms=5, label=n) for n, _, c, mk in SEAS]
fig.legend(handles=h, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.04), fontsize=7, title="Season of peak", title_fontsize=7)
for ext in ("png", "pdf"):
    fig.savefig(OUT / "Figure_11.{}".format(ext))
plt.close(fig)