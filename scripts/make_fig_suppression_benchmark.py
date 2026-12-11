"""Figure for the suppression benchmark: both spatial SDs, BYM2, 100 replicates per scenario
(one cell, RR 1.10 at ~20% suppression and SD 0.37, has 30).
Usage (from the project root):  python3 scripts/make_fig_suppression_benchmark.py [sim_dir] [out_png]
Reads outputs/sim/sim02_results_{g_*,cal100_*,cal_rr110_light}.csv and writes
outputs/sim/figure_suppression_benchmark.png.
Panels: (a) each method vs the nothing-hidden fit on the same simulated data (100 x log-RR difference,
about the % change in the rate ratio; bars = 95% interval across replicates); (b) share of 95% intervals
that contain the true rate ratio; (c) share of intervals that exclude 1 (false positives when the true RR is
1.00, power when it is 1.10). Bars in (b) and (c) are Monte Carlo 95% intervals.
Filled markers = spatial SD 0.37 (calibrated to the real kidney model); open = SD 0.2 (first grid)."""
import csv, math, os, sys, statistics as st
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

SIM = sys.argv[1] if len(sys.argv) > 1 else "outputs/sim"
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(SIM, "figure_suppression_benchmark.png")

# (group title, SD 0.37 file tag, SD 0.2 file tag)
SCEN = [("True RR 1.00, about 20% suppressed", "cal100_rr100_light", "g_rr100_light"),
        ("True RR 1.00, about 45% suppressed", "cal100_rr100_heavy", "g_rr100_heavy"),
        ("True RR 1.10, about 20% suppressed", "cal_rr110_light", "g_rr110_light"),
        ("True RR 1.10, about 45% suppressed", "cal100_rr110_heavy", "g_rr110_heavy")]
# slots 1-3 of the validated categorical palette (checked all-pairs for color-vision separation)
METHODS = [("censored", "Censored [1, 9] (paper's method)", "#2a78d6", "o"),
           ("drop", "Drop suppressed counties", "#eb6834", "s"),
           ("sub5", "Substitute 5", "#1baf7a", "D")]
REF = ("truth", "Nothing hidden (reference)", "#52514e", "X")
SURF, INK, MUTED, GRID, BAND = "#fcfcfb", "#0b0b0b", "#52514e", "#e3e2de", "#e6eefa"

def load(tag):
    by, rr = {}, None
    for r in csv.DictReader(open(os.path.join(SIM, f"sim02_results_{tag}.csv"))):
        by.setdefault(int(r["rep"]), {})[r["method"]] = r
        rr = float(r["rr_true"])
    reps = [v for v in by.values() if len(v) == 4 and all(x["ok"] == "TRUE" for x in v.values())]
    return reps, rr

def summarize(tag):
    reps, rr = load(tag); n = len(reps); out = {}
    for m in ["truth", "censored", "drop", "sub5"]:
        d = [100 * (math.log(float(v[m]["rr"])) - math.log(float(v["truth"]["rr"]))) for v in reps]
        cov = st.mean(1.0 if float(v[m]["lo"]) <= rr <= float(v[m]["hi"]) else 0.0 for v in reps)
        ex = st.mean(1.0 if (float(v[m]["lo"]) > 1 or float(v[m]["hi"]) < 1) else 0.0 for v in reps)
        mc = lambda p: 100 * 1.96 * math.sqrt(max(p * (1 - p), 1e-9) / n)
        out[m] = dict(d=st.mean(d), dci=1.96 * st.stdev(d) / math.sqrt(n), cov=100 * cov, covci=mc(cov),
                      ex=100 * ex, exci=mc(ex))
    return n, out

fig, axes = plt.subplots(1, 3, figsize=(15.5, 10), sharey=True, gridspec_kw={"wspace": 0.05, "width_ratios": [1.15, 1, 1]})
fig.patch.set_facecolor(SURF)
a1, a2, a3 = axes
y = 0.0; ytick, ylab, group_rows = [], [], []
OFF = 0.17
for gi, (title, t37, t02) in enumerate(SCEN):
    n37, s37 = summarize(t37); n02, s02 = summarize(t02)
    top = y
    rows = [REF] + [(m, nm, c, mk) for m, nm, c, mk in METHODS]
    for (m, nm, c, mk) in rows:
        ytick.append(y); ylab.append(nm.split(" (")[0] if m == "truth" else nm.split(" (")[0])
        for (s, dy, filled) in ((s37, -OFF, True), (s02, +OFF, False)):
            x = s[m]; yy = y + dy
            kw = dict(fmt=mk, color=c, ms=7.5, lw=1.6, capsize=2.5, zorder=3,
                      mfc=c if filled else SURF, mec=c if not filled else SURF, mew=1.6 if not filled else 1.2)
            if m != "truth":
                a1.errorbar(x["d"], yy, xerr=x["dci"], **kw)
            clip = lambda v, ci: [[min(ci, v)], [min(ci, 100 - v)]]   # a share cannot pass 0 or 100
            a2.errorbar(x["cov"], yy, xerr=clip(x["cov"], x["covci"]), **kw)
            a3.errorbar(x["ex"], yy, xerr=clip(x["ex"], x["exci"]), **kw)
        y += 1
    group_rows.append((top, y - 1, title, n37, n02))
    y += 0.9

# group titles sit in the (empty in panel a) reference row; shading separates groups
for gi, (t, b, title, n37, n02) in enumerate(group_rows):
    if gi % 2 == 0:
        for ax in axes:
            ax.axhspan(t - 0.6, b + 0.6, color="#f4f3ef", zorder=0, lw=0)
    reps_note = "100 replicates per spatial SD" if (n37 == 100 and n02 == 100) else f"{n37} replicates (SD 0.37), {n02} (SD 0.2)"
    a1.text(-3.15, t - 0.17, title, fontsize=10, fontweight="bold", color=INK, va="center", ha="left")
    a1.text(-3.15, t + 0.27, reps_note, fontsize=8.5, color=MUTED, va="center", ha="left")

a1.axvline(0, color=INK, lw=1, zorder=2)
a1.set_xlim(-3.2, 2.2)
a2.axvspan(92, 98, color=BAND, zorder=1, lw=0); a2.axvline(95, color=MUTED, lw=0.9, zorder=1)
a2.set_xlim(70, 104)
a3.set_xlim(-2, 104)
a1.set_title("(a) Estimate vs. the fit with nothing hidden", fontsize=11, color=INK, loc="left")
a2.set_title("(b) 95% intervals containing the true value", fontsize=11, color=INK, loc="left")
a3.set_title("(c) 95% intervals excluding 1", fontsize=11, color=INK, loc="left")
a1.set_xlabel("% change in the rate ratio\nbars: 95% interval across replicates", fontsize=9.5, color=MUTED)
a2.set_xlabel("% of replicates\nbars: Monte Carlo 95% interval; shaded band 92 to 98%", fontsize=9.5, color=MUTED)
a3.set_xlabel("% of replicates\nfalse positives if true RR is 1.00; power if 1.10", fontsize=9.5, color=MUTED)
a1.set_yticks(ytick); a1.set_yticklabels(ylab, fontsize=9.5, color=INK)
a1.invert_yaxis()
for ax in axes:
    ax.set_facecolor(SURF)
    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9, length=0)

# selective direct labels: the substitute-5 result in the group the text discusses (SD 0.37, true RR 1.10, ~45%)
t, b, *_ = group_rows[3]
yy = t + 3 - OFF
_, s37 = summarize(SCEN[3][1])
a1.text(s37["sub5"]["d"] - s37["sub5"]["dci"] - 0.1, yy, f"{s37['sub5']['d']:+.1f}".replace('-', '\u2212'), fontsize=9, color=INK, ha="right", va="center")
a2.text(s37["sub5"]["cov"] - s37["sub5"]["covci"] - 1, yy, f"{s37['sub5']['cov']:.0f}", fontsize=9, color=INK, ha="right", va="center")
a3.text(s37["sub5"]["ex"] - s37["sub5"]["exci"] - 1, yy, f"{s37['sub5']['ex']:.0f}", fontsize=9, color=INK, ha="right", va="center")

h = [Line2D([], [], marker=mk, color=c, ls="", ms=8, mec=SURF, label=nm) for _, nm, c, mk in METHODS]
h.append(Line2D([], [], marker=REF[3], color=REF[2], ls="", ms=8, mec=SURF, label=REF[1]))
h.append(Line2D([], [], marker="o", color=MUTED, ls="", ms=8, mec=SURF, label="Filled: spatial SD 0.37 (calibrated)"))
h.append(Line2D([], [], marker="o", mfc=SURF, mec=MUTED, mew=1.6, color=MUTED, ls="", ms=8, label="Open: spatial SD 0.2 (first grid)"))
fig.legend(handles=h, loc="upper center", ncol=3, frameon=False, fontsize=10, bbox_to_anchor=(0.5, 0.985), labelcolor=INK)
fig.savefig(OUT, dpi=200, bbox_inches="tight", facecolor=SURF)
print("wrote", OUT)
