#!/usr/bin/env python3
"""make_fig_null_bounds.py -- Figure 3: what the primary null can and cannot exclude (Table 2 as a figure). Orange bar = true rate ratios from 1.00 up to the
largest one still compatible with the observed interval; blue dot = smallest true rate ratio detectable with 80% power.
Values are copied from Table 2 (sim_power_v2.R output); edit ROWS if the simulation is rerun.
Run:  python scripts/make_fig_null_bounds.py [out.png]"""
import sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
BLUE, ORANGE, INK, MUTED, GRID = "#1f5aa6", "#b4530a", "#1b1f24", "#4a4f57", "#e3e6ea"
# (label, minimum detectable RR, largest true RR compatible with the observed 95% CrI)
ROWS = [("Error-free exposure",                       1.030, 1.018),
        ("Persistent county error, reliability 0.5",  1.037, 1.025),
        ("Persistent county error, reliability 0.3",  1.044, 1.034),
        ("Independent yearly error, reliability 0.5", 1.079, 1.110),
        ("Independent yearly error, reliability 0.3", 1.118, 1.250)]
out = sys.argv[1] if len(sys.argv) > 1 else "figure_null_bounds.png"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK, "axes.labelcolor": INK})
fig, ax = plt.subplots(figsize=(6.8, 3.6), dpi=300)
n = len(ROWS); ys = list(range(n))[::-1]
ax.axvline(1.0, color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=1)
for y, (lab, mde, hi) in zip(ys, ROWS):
    ax.barh(y, hi - 1.0, left=1.0, height=0.22, color=ORANGE, alpha=0.85, zorder=2, linewidth=0)
    ax.scatter([mde], [y], s=52, color=BLUE, zorder=3, edgecolor="white", linewidth=1.2)
    ax.text(1.285, y, f"{mde:.3f}", va="center", ha="left", fontsize=8.5, color=INK)
    ax.text(1.375, y, f"{hi:.3f}", va="center", ha="left", fontsize=8.5, color=INK)
ax.text(1.285, n - 0.35, "Detectable", va="bottom", ha="left", fontsize=7.5, color=MUTED)
ax.text(1.375, n - 0.35, "Not excluded up to", va="bottom", ha="left", fontsize=7.5, color=MUTED)
ax.set_yticks(ys); ax.set_yticklabels([r[0] for r in ROWS], fontsize=8.5)
ax.set_xlim(0.995, 1.27); ax.set_ylim(-0.6, n - 0.3)
ax.set_xticks([1.0, 1.05, 1.10, 1.15, 1.20, 1.25])
ax.set_xlabel("True rate ratio per IQR of exposure", fontsize=9)
ax.text(1.0, -0.55, " no effect", color=MUTED, fontsize=7.5, va="bottom", ha="left")
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color("#767676"); ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", colors=MUTED, length=3)
ax.grid(axis="x", color=GRID, lw=0.7, zorder=0); ax.set_axisbelow(True)
from matplotlib.patches import Patch
h1 = ax.scatter([], [], s=52, color=BLUE, label="Smallest true increase detectable with 80% power")
h2 = Patch(facecolor=ORANGE, alpha=0.85, label="Increases the data cannot exclude (up to the largest compatible rate ratio)")
ax.legend(handles=[h1, h2], loc="upper center", bbox_to_anchor=(0.30, 1.22), ncol=1, frameon=False, fontsize=8, handletextpad=0.4, labelspacing=0.3)
fig.subplots_adjust(left=0.38, right=0.71, top=0.82, bottom=0.16)
fig.savefig(out, facecolor="white"); print("wrote", out)
