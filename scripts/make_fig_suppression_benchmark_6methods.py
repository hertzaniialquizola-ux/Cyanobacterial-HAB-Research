"""Figure 4 (six-method version) for the suppression benchmark, spatial SD 0.37 only.
Usage (project root): python3 -I scripts/make_fig_suppression_benchmark_6methods.py [table_csv] [out_png]
Reads outputs/sim/table4_suppression_benchmark.csv (made by make_table_suppression_benchmark.py) and writes
outputs/sim/figure_suppression_benchmark_6methods.png. The SD 0.2 sensitivity runs have no subexp/mi fits, so they stay
in the older four-method figure and go to Supplement S7.
Panels: (a) each method vs the nothing-hidden fit on the same simulated data (100 x log-RR difference, about the %
change in the rate ratio; bars = 95% interval across replicates); (b) share of 95% intervals containing the true rate
ratio; (c) share of intervals excluding 1 (false positives when true RR is 1.00, power when 1.10). Bars in (b), (c)
are Monte Carlo 95% intervals. The RR 1.10, ~20% cell has 30 replicates; the others 100."""
import math, os, sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

TAB = sys.argv[1] if len(sys.argv) > 1 else "outputs/sim/table4_suppression_benchmark.csv"
OUT = sys.argv[2] if len(sys.argv) > 2 else "outputs/sim/figure_suppression_benchmark_6methods.png"
df = pd.read_csv(TAB)
CELLS = ["RR1.00 ~20%", "RR1.00 ~45%", "RR1.10 ~20%", "RR1.10 ~45%"]
TITLES = {"RR1.00 ~20%": "True RR 1.00, about 20% suppressed", "RR1.00 ~45%": "True RR 1.00, about 45% suppressed",
          "RR1.10 ~20%": "True RR 1.10, about 20% suppressed", "RR1.10 ~45%": "True RR 1.10, about 45% suppressed"}
# slots 1-5 of the validated categorical palette (validate_palette.js: adjacent CVD dE 9.1, normal-vision dE 19.6);
# three of these sit below 3:1 on the light surface, so every row also carries a text label and its own marker shape
METHODS = [("censored", "Interval-censored [1, 9]", "#2a78d6", "o"),
           ("drop", "Drop suppressed counties", "#eb6834", "s"),
           ("sub5", "Substitute 5", "#1baf7a", "D"),
           ("subexp", "Substitute from exposure model", "#eda100", "^"),
           ("mi", "Multiple imputation", "#e87ba4", "v")]
REF = ("truth", "Nothing hidden (reference)", "#52514e", "X")
SURF, INK, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e3e2de"

fig, axes = plt.subplots(1, 3, figsize=(15.5, 11.5), sharey=True,
                         gridspec_kw={"wspace": 0.05, "width_ratios": [1.2, 1, 1]})
fig.patch.set_facecolor(SURF)
a1, a2, a3 = axes
y = 0.0; ytick, ylab, groups = [], [], []
for cell in CELLS:
    s = df[df.cell == cell].set_index("method"); n = int(s.reps.iloc[0]); top = y
    for (m, nm, c, mk) in [REF] + METHODS:
        ytick.append(y); ylab.append(nm); x = s.loc[m]
        kw = dict(fmt=mk, color=c, ms=7.5, lw=1.6, capsize=2.5, zorder=3, mfc=c, mec=SURF, mew=1.1)
        mc = lambda p: 100 * 1.96 * math.sqrt(max(p * (1 - p), 1e-9) / n)
        clip = lambda v, ci: [[min(ci, v)], [min(ci, 100 - v)]]
        if m != "truth":
            a1.errorbar(x.paired_diff_pct, y, xerr=x.paired_diff_ci, **kw)
        a2.errorbar(x.coverage, y, xerr=clip(x.coverage, mc(x.coverage / 100)), **kw)
        a3.errorbar(x.excl1, y, xerr=clip(x.excl1, mc(x.excl1 / 100)), **kw)
        y += 1
    groups.append((top, y - 1, TITLES[cell], n)); y += 0.9

for gi, (t, b, title, n) in enumerate(groups):
    if gi % 2 == 0:
        for ax in axes: ax.axhspan(t - 0.6, b + 0.6, color="#f4f3ef", zorder=0, lw=0)
    a1.text(-3.15, t - 0.1, title, fontsize=10, fontweight="bold", color=INK, va="center", ha="left")
    a1.text(-3.15, t + 0.4, f"{n} replicates" + (" (noisy)" if n < 100 else ""), fontsize=8.5, color=MUTED, va="center", ha="left")

# direct number labels on the substitute-5 row in the RR 1.10, ~45% group (the result the text discusses)
t, *_ = groups[3]; yy = t + 3; s = df[df.cell == CELLS[3]].set_index("method").loc["sub5"]
a1.text(s.paired_diff_pct - s.paired_diff_ci - 0.1, yy, f"{s.paired_diff_pct:+.1f}".replace("-", "−"), fontsize=9, color=INK, ha="right", va="center")
mcf = lambda p, n: 100 * 1.96 * math.sqrt(p * (1 - p) / n)
a2.text(s.coverage - mcf(s.coverage / 100, 100) - 1, yy, f"{s.coverage:.0f}", fontsize=9, color=INK, ha="right", va="center")
a3.text(s.excl1 - mcf(s.excl1 / 100, 100) - 1, yy, f"{s.excl1:.0f}", fontsize=9, color=INK, ha="right", va="center")

a1.axvline(0, color=INK, lw=1, zorder=2); a1.set_xlim(-3.2, 2.2)
a2.axvspan(92, 98, color="#e6eefa", zorder=1, lw=0); a2.axvline(95, color=MUTED, lw=0.9, zorder=1); a2.set_xlim(62, 104)
a3.set_xlim(-2, 104)
a1.set_title("(a) Estimate vs. the fit with nothing hidden", fontsize=11, color=INK, loc="left")
a2.set_title("(b) 95% intervals containing the true value", fontsize=11, color=INK, loc="left")
a3.set_title("(c) 95% intervals excluding 1", fontsize=11, color=INK, loc="left")
a1.set_xlabel("% change in the rate ratio\nbars: 95% interval across replicates", fontsize=9.5, color=MUTED)
a2.set_xlabel("% of replicates\nbars: Monte Carlo 95% interval; shaded band 92 to 98%", fontsize=9.5, color=MUTED)
a3.set_xlabel("% of replicates\nfalse positives if true RR is 1.00; power if 1.10", fontsize=9.5, color=MUTED)
a1.set_yticks(ytick); a1.set_yticklabels(ylab, fontsize=9.5, color=INK); a1.invert_yaxis()
for ax in axes:
    ax.set_facecolor(SURF); ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9, length=0)
h = [Line2D([], [], marker=mk, color=c, ls="", ms=8, mec=SURF, label=nm) for _, nm, c, mk in METHODS]
h.append(Line2D([], [], marker=REF[3], color=REF[2], ls="", ms=8, mec=SURF, label=REF[1]))
fig.legend(handles=h, loc="upper center", ncol=3, frameon=False, fontsize=10, bbox_to_anchor=(0.5, 0.985), labelcolor=INK)
fig.savefig(OUT, dpi=200, bbox_inches="tight", facecolor=SURF)
print("wrote", OUT)
