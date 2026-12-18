"""Figure 1: two ways a beach can narrow (schematic).

Part of the archive for Matherson, "Carried Off or Covered Up?". Run from the repository root:
    python scripts/fig_mechanisms.py
Reads results/tables/ and writes results/figures/Figure_01.png and .pdf.
Needs numpy, pandas and matplotlib.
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

import numpy as np, matplotlib.pyplot as plt
WAVE, SEA, SAND, WATER = "#1F5FA8", "#D9822B", "#EFE3C2", "#DCEBF7"
beta = 0.095
# Shows: Two ways a beach can narrow, as sketches: waves cut the profile back by metres and store sand offshore (narrowest in winter); a 5.5 cm sea-level rise moves the waterline 0.6 m up an unchanged slope (narrowest in autumn).
# Methods:
# 1. Panels a and b are idealised sketches, not measurements, drawn with the median study beach slope (0.095).
# 2. Panel a removes sand from the beach face so the waterline retreats by the median tier G annual amplitude (4.0 m), and puts the same volume in an offshore bar.
# 3. Panel b raises still water by the median annual sea-level amplitude (5.5 cm), which moves the waterline by rise ÷ slope (0.6 m) on an unchanged profile.
# 4. Panel c draws idealised annual cycles peaking in the modal peak month of shore-normal wave power (January, 66 of 241 beaches) and of sea level (September–October, 187 beaches).
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5), gridspec_kw=dict(width_ratios=[1.15, 1, 1.1], wspace=0.38))
x = np.linspace(-22, 28, 2001)
zs = np.minimum(-beta * x, 1.5)
E = 0.38 / np.exp(-((-4 + 1) / 6) ** 2)
zw = zs - E * np.exp(-((x + 1) / 6) ** 2) + E * 6 / 4 * np.exp(-((x - 17) / 4) ** 2)
sel = (x > -10) & (x < 5); xw = x[sel][np.argmin(np.abs(zw[sel]))]
print("winter waterline at", round(xw, 2))
ax = axs[0]
ax.fill_between(x, -2.8, 0, color=WATER, lw=0); ax.fill_between(x, -2.8, zs, color=SAND, lw=0)
ax.plot(x, zs, color="#8C6D1F", lw=1.2); ax.plot(x, zw, color=WAVE, lw=1.4, ls="--")
ax.axhline(0, color="0.45", lw=0.7)
ax.plot([0], [0], "o", ms=3.5, color="#8C6D1F", zorder=5); ax.plot([xw], [0], "o", ms=3.5, color=WAVE, zorder=5)
for xx in (xw, 0): ax.plot([xx, xx], [0.1, 0.75], color="0.3", lw=0.6)
ax.annotate("", xy=(xw, 0.62), xytext=(0, 0.62), arrowprops=dict(arrowstyle="<->", color="0.2", lw=0.9, shrinkA=0, shrinkB=0))
ax.text(xw / 2, 0.85, "4 m", ha="center", fontsize=7, color="0.2")
ax.text(-21, 1.75, "summer profile", fontsize=7, color="#8C6D1F"); ax.text(-8, -1.9, "winter profile", fontsize=7, color=WAVE)
ax.text(17, -0.45, "bar", ha="center", fontsize=7, color=WAVE); ax.text(27, 0.12, "MSL", fontsize=7, color="0.35", ha="right")
ax.set_xlim(-22, 28); ax.set_ylim(-2.8, 2.4)
ax.set_title("Waves move sand", loc="left"); ax.set_xlabel("Cross-shore distance (m)"); ax.set_ylabel("Elevation (m)")
ax = axs[1]; xb = np.linspace(-3, 2, 300); d = 0.055
ax.fill_between(xb, -0.2, d, color=WATER, lw=0); ax.fill_between(xb, -0.2, -beta * xb, color=SAND, lw=0)
ax.plot(xb, -beta * xb, color="#8C6D1F", lw=1.2)
ax.axhline(0, color="0.45", lw=0.7); ax.axhline(d, color=SEA, lw=1.2, ls="--")
ax.text(1.95, -0.03, "MSL", fontsize=7, color="0.35", ha="right"); ax.text(1.95, d + 0.012, "MSL + Δη", fontsize=7, color=SEA, ha="right")
ax.annotate("", xy=(-d / beta, d / 2), xytext=(0.0, d / 2), arrowprops=dict(arrowstyle="->", color=SEA, lw=1.2))
ax.text(0.15, 0.14, "waterline moves\nΔη/tanβ ≈ 0.6 m", ha="left", fontsize=7, color=SEA)
ax.set_xlim(-3, 2); ax.set_ylim(-0.2, 0.25); ax.set_yticks([-0.2, -0.1, 0, 0.1, 0.2])
ax.set_title("Sea level floods the slope", loc="left"); ax.set_xlabel("Cross-shore distance (m)"); ax.set_ylabel("Elevation (m)")
ax = axs[2]; m = np.linspace(0.5, 12.5, 300)
ax.axvspan(0.5, 2.5, color=WAVE, alpha=0.10, lw=0); ax.axvspan(10.5, 12.5, color=WAVE, alpha=0.10, lw=0); ax.axvspan(8.5, 10.5, color=SEA, alpha=0.13, lw=0)
ax.plot(m, np.cos(2 * np.pi * (m - 1.5) / 12), color=WAVE, lw=1.6, label="Shore-normal wave power")
ax.plot(m, np.cos(2 * np.pi * (m - 10.0) / 12), color=SEA, lw=1.6, label="Sea level")
ax.text(1.9, 1.3, "waves:\nnarrow", ha="center", fontsize=7, color=WAVE, va="bottom"); ax.text(9.5, 1.3, "sea level:\nnarrow", ha="center", fontsize=7, color=SEA, va="bottom")
ax.set_xticks(range(1, 13)); ax.set_xticklabels(list("JFMAMJJASOND")); ax.set_yticks([])
ax.set_xlim(0.5, 12.5); ax.set_ylim(-2.0, 2.15)
ax.legend(loc="lower center", fontsize=7, ncol=1, handlelength=1.5, borderaxespad=0.2)
ax.set_title("Predicted narrowest season", loc="left"); ax.set_ylabel("Forcing (schematic)")
for a, l in zip(axs, "abc"): panel_letter(a, l, dx=-0.2)
for ext in ("png", "pdf"):
    fig.savefig(OUT / "Figure_01.{}".format(ext))
plt.close(fig)