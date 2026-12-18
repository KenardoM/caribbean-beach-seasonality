"""Figure 14: which beaches follow waves and which follow sea level (H5 classes).

Part of the archive for Matherson, "Carried Off or Covered Up?". Run from the repository root:
    python scripts/fig_which_beaches.py
Reads results/tables/ and writes results/figures/Figure_14.png and .pdf.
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

import numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.basemap import Basemap
s18 = pd.read_csv(T + "TableS18_forcing_classes.csv"); s17 = pd.read_csv(T + "TableS17_forcing_seasonality.csv")
t5 = pd.read_csv(T + "Table05_glint_aware_fits.csv")
d = s18.merge(s17[["site_id", "mean_Pn_kW_m"]], on="site_id").merge(t5[["site_id", "region_name"]], on="site_id")
d["cls"] = d.h5_class.replace({"unresolved (too few months)": "unresolved"})
d["reg"] = d.region_name.str.replace(" (Caribbean)", "", regex=False).str.replace("Lesser Antilles", "Lesser Ant.", regex=False)
CL = [("wave-dominated", "Wave-dominated", "#1F5FA8", "o", 16), ("sea-level-dominated", "Sea-level-dominated", "#D9822B", "s", 16),
      ("mixed", "Mixed (both)", "#5AAE9B", "D", 12), ("opposite sign", "Opposite sign", "#8C6BB1", "^", 12), ("unresolved", "Unresolved", "#BDBDBD", "o", 6)]
cnt = d.cls.value_counts()
# Shows: Which beaches follow waves and which follow sea level (H5, 241 beaches): 55 wave-, 46 sea-level-dominated, 73 mixed; sea-level-dominated beaches cluster on the ABC/Venezuelan, Quintana Roo and Cuban coasts and get median 0.09 vs 1.33 kW/m wave power.
# Methods:
# 1. Each beach's monthly glint-corrected Otsu shoreline (months with ≥ 2 optical images, ≥ 48 months) was regressed on standardised shore-normal wave power, standardised sea level and a trend.
# 2. Intervals: 12-month moving-block bootstrap, 2,000 replicates; a coefficient counts when it is negative and its 95% interval excludes 0 (pre-registered H5 classes).
# 3. Panel a maps the class of each beach; labels mark the four resolved (tier G) sea-level-dominated beaches narrowest in September–October.
# 4. Panel b gives the share of each class by region, regions ordered by the share of sea-level-dominated beaches.
# 5. Panel c shows each beach's mean shore-normal wave power (ERA5, 2013–2025, log scale; values below 0.005 kW/m drawn at 0.005) with class medians; this comparison is post hoc.
fig = plt.figure(figsize=(7.2, 6.3))
gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], width_ratios=[1.45, 1], hspace=0.26, wspace=0.5)
ax = fig.add_subplot(gs[0, :])
m = Basemap(projection="merc", llcrnrlon=-90.5, llcrnrlat=8, urcrnrlon=-59, urcrnrlat=27.8, resolution="i", ax=ax)
m.fillcontinents(color="#E3E3E3", lake_color="white"); m.drawcoastlines(linewidth=0.25, color="#9A9A9A"); m.drawmapboundary(linewidth=0.6, color="0.5")
m.drawparallels([10, 15, 20, 25], labels=[0, 1, 0, 0], color="none", fontsize=7); m.drawmeridians([-85, -80, -75, -70, -65, -60], labels=[0, 0, 0, 1], color="none", fontsize=7)
for key, lab, c, mk, s in reversed(CL):
    sel = d.cls == key; xx, yy = m(d.lon[sel].values, d.lat[sel].values)
    ax.scatter(xx, yy, c=c, marker=mk, s=s, edgecolor="0.15" if key != "unresolved" else "none", linewidth=0.3, zorder=5 if key != "unresolved" else 4)
lab_off = {"CUB_0073": (-5.0, 2.6), "CUB_0085": (3.0, 2.6), "VEN_0006": (1.0, 2.6), "BLZ_0151": (3.5, -2.3)}
for sid, (dx, dy) in lab_off.items():
    r = d[d.site_id == sid].iloc[0]; x0, y0 = m(r.lon, r.lat); x1, y1 = m(r.lon + dx, r.lat + dy)
    ax.annotate(sid, xy=(x0, y0), xytext=(x1, y1), fontsize=7, color="#8A4A0F", ha="center", va="center", arrowprops=dict(arrowstyle="-", lw=0.6, color="#8A4A0F", shrinkB=1), zorder=6,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
h = [Line2D([], [], marker=mk, ls="", color=c, mec="0.15" if k != "unresolved" else c, mew=0.3, ms=4.5 if k != "unresolved" else 3, label=f"{lab} ({cnt.get(k, 0)})") for k, lab, c, mk, s in CL]
ax.legend(handles=h, loc="center right", bbox_to_anchor=(-0.03, 0.5), fontsize=7, handletextpad=0.3, borderaxespad=0)
ax.set_title("Force that dominates each beach's monthly shoreline", loc="left")
ax = fig.add_subplot(gs[1, 0])
tab = pd.crosstab(d.reg, d.cls).reindex(columns=[k for k, *_ in CL], fill_value=0)
sh = tab.div(tab.sum(axis=1), axis=0).sort_values(["sea-level-dominated", "wave-dominated"], ascending=[True, False])
left = np.zeros(len(sh))
for k, lab, c, mk, s in CL:
    ax.barh(np.arange(len(sh)), sh[k].values * 100, left=left, color=c, edgecolor="white", linewidth=0.3, height=0.75); left += sh[k].values * 100
ax.set_yticks(np.arange(len(sh))); ax.set_yticklabels([f"{n} ({int(tab.loc[n].sum())})" for n in sh.index])
ax.set_xlim(0, 100); ax.set_xlabel("Share of beaches (%)"); ax.set_title("By region", loc="left"); ax.tick_params(axis="y", length=0)
ax = fig.add_subplot(gs[1, 1]); rng = np.random.default_rng(1)
for i, (k, lab, c, mk, s) in enumerate(CL):
    v = np.clip(d[d.cls == k].mean_Pn_kW_m.values, 0.005, None)
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=7, color=c, marker=mk, alpha=0.75, edgecolor="none")
    ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color="0.1", lw=1.6)
ax.set_yscale("log"); ax.set_yticks([0.01, 0.1, 1, 10]); ax.set_yticklabels(["0.01", "0.1", "1", "10"])
ax.set_xticks(range(len(CL))); ax.set_xticklabels(["Wave", "Sea level", "Mixed", "Opposite", "Unresolved"], rotation=35, ha="right")
ax.set_ylabel("Mean wave power (kW m$^{-1}$)"); ax.set_title("Wave exposure", loc="left"); ax.margins(x=0.06)
panel_letter(fig.axes[0], "a", dx=-0.07, dy=1.03); panel_letter(fig.axes[1], "b", dx=-0.62, dy=1.03); panel_letter(fig.axes[2], "c", dx=-0.42, dy=1.03)
for ext in ("png", "pdf"):
    fig.savefig(OUT / "Figure_14.{}".format(ext))
plt.close(fig)