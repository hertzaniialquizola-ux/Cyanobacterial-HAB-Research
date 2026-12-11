#!/usr/bin/env python3
"""
validate_nla2022_blocked.py -- how much of the satellite-vs-microcystin agreement survives when lakes are compared
only WITHIN geographic regions?

The pooled NLA 2022 AUC (0.87) rewards the index for telling regions apart (e.g. warm, eutrophic Southeast
reservoirs vs. cold western lakes) as well as for ranking lakes within a region. Spatial blocks remove that: lakes are
grouped into K geographic blocks (k-means on lat/lon); r^2 / Spearman are computed INSIDE each block, and the AUC is computed
on the index after subtracting each block's mean (block-centred), plus inside the one block that holds most positives.
No model is fitted to the lakes, so there is nothing to over-fit: the index is scored as it comes (raw).

Input : outputs/validation/nla2022_matched.csv  (written by scripts/validate_nla2022.py)
Output: outputs/validation/nla2022_blocked_validation.txt  and  nla2022_blocked_folds.csv
Run from the project root:   python scripts/validate_nla2022_blocked.py
"""
import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr
from sklearn.cluster import KMeans
from sklearn.metrics import roc_auc_score

ROOT = Path(".")
OUT = ROOT / "outputs/validation"
K_BLOCKS, N_REPEATS, N_BOOT, SEED = 6, 20, 2000, 2022
METRICS = {"same_log10_cells": "log10 cell density", "same_share20k": "share >= 20k cells/mL (primary)", "same_dn_max": "max DN"}
THRESH = 1.0                      # ug/L
MIN_N = 15  # smallest block scored

d = pd.read_csv(OUT / "nla2022_matched.csv")
d = d.dropna(subset=["same_log10_cells", "same_share20k", "same_dn_max", "lat", "lon", "micx"]).reset_index(drop=True)
# The satellite metrics have many exact ties (178 of 340 lakes sit at the minimum log10 value, 3.8) that floating-point noise in the
# CSV splits into slightly different numbers, and AUC/Spearman then depend on which noise a given computer produced (0.860 vs
# 0.864 vs 0.869). Rounding to 6 decimals restores the true ties, so the result is the same on every machine.
for c in METRICS: d[c] = d[c].round(6)
d["pos"] = (d.micx >= THRESH).astype(int)
d["ly"] = np.log10(d.micx + 0.05)
lines = []
def say(s=""):
    print(s); lines.append(s)

say(f"NLA 2022 lakes with same-week satellite values: n = {len(d)}; >= {THRESH:g} ug/L: {int(d.pos.sum())}; detectable: {int((d.micx>0).sum())}")
rng = np.random.default_rng(SEED)

def boot_auc(y, x, B=N_BOOT):
    out = []
    for _ in range(B):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() == y[i].max(): continue
        out.append(roc_auc_score(y[i], x[i]))
    return np.percentile(out, [2.5, 97.5])

say("\n== Pooled (all regions together; the figure already in the paper) ==")
for col, nm in METRICS.items():
    a = roc_auc_score(d.pos, d[col]); lo, hi = boot_auc(d.pos.values, d[col].values)
    say(f"  {nm:34s} AUC = {a:.3f}  (bootstrap 95% CI {lo:.3f}-{hi:.3f})")
rho = spearmanr(d.same_log10_cells, d.micx)[0]
r2 = np.corrcoef(d.same_log10_cells, d.ly)[0, 1] ** 2
say(f"  Spearman (log10 cells vs micx) = {rho:.2f};  pooled r^2 (log10 cells vs log10(micx+0.05)) = {r2:.2f}")

say(f"\n== Spatial blocks: k-means on lat/lon, K = {K_BLOCKS}, {N_REPEATS} random partitions ==")
say("  (High-microcystin lakes are concentrated: most sit in one Northern Plains block, so a per-block AUC is stable only there.")
say("   The block-CENTRED AUC subtracts each block's mean index, which removes regional differences but keeps every lake.)")
cen_auc = {c: [] for c in METRICS}; rows = []; big = {c: [] for c in METRICS}
for rep in range(N_REPEATS):
    km = KMeans(n_clusters=K_BLOCKS, n_init=1, random_state=rep).fit(d[["lat", "lon"]])
    d["blk"] = km.labels_
    for col in METRICS:
        cen = d[col] - d.groupby("blk")[col].transform("mean")
        cen_auc[col].append(roc_auc_score(d.pos, cen))
        g = d[d.blk == d.groupby("blk").pos.sum().idxmax()]            # the block holding most >= 1 ug/L lakes
        big[col].append((roc_auc_score(g.pos, g[col]), len(g), int(g.pos.sum())))
    for b, g in d.groupby("blk"):
        if len(g) < MIN_N: continue
        rows.append(dict(rep=rep, block=b, n=len(g), n_pos=int(g.pos.sum()),
                         r2=np.corrcoef(g.same_log10_cells, g.ly)[0, 1] ** 2, rho=spearmanr(g.same_log10_cells, g.micx)[0]))
f = pd.DataFrame(rows); f.to_csv(OUT / "nla2022_blocked_folds.csv", index=False)
for col, nm in METRICS.items():
    a = np.array(cen_auc[col]); bg = np.array([x[0] for x in big[col]])
    say(f"  {nm:34s} block-centred AUC: mean {a.mean():.3f} (partitions {a.min():.3f}-{a.max():.3f}); "
        f"largest-positive block alone: mean {bg.mean():.3f} (n ~{int(np.mean([x[1] for x in big[col]]))} lakes, ~{int(np.mean([x[2] for x in big[col]]))} positives)")
# bootstrap CI for the block-centred AUC of the primary-continuous index (fixed partition rep 0)
km = KMeans(n_clusters=K_BLOCKS, n_init=1, random_state=0).fit(d[["lat", "lon"]]); d["blk"] = km.labels_
y = d.pos.values; x = d.same_log10_cells.values; blk = d.blk.values; bs = []
for _ in range(N_BOOT):
    i = rng.integers(0, len(d), len(d))
    if y[i].min() == y[i].max(): continue
    xi = x[i] - pd.Series(x[i]).groupby(blk[i]).transform("mean").values
    bs.append(roc_auc_score(y[i], xi))
say(f"  bootstrap 95% CI, block-centred AUC of log10 cell density (partition 0): {np.percentile(bs,2.5):.3f}-{np.percentile(bs,97.5):.3f}")
w = f.n
say(f"\n  Within-block r^2 (log10 cells vs log10 microcystin), all blocks: size-weighted mean {np.average(f.r2, weights=w):.2f}; block range {f.r2.min():.2f}-{f.r2.max():.2f}")
say(f"  Within-block Spearman, all blocks: size-weighted mean {np.average(f.rho, weights=w):.2f}; block range {f.rho.min():.2f}-{f.rho.max():.2f}")

say("\n== Reading these numbers ==")
say("  * The block-centred AUC is the fairer figure for 'does the index rank lakes within a region?'. Quote it next to the pooled AUC.")
say("  * Lake-visit r^2 is a lake-scale agreement with a single-day grab sample. It is NOT the county-year reliability used in the")
say("    measurement-error simulation (county mean over a year, many lakes, many weeks), which is unmeasured. It does show the")
say("    index is a noisy proxy for toxin at a lake and a day, and that a reliability of 0.3-0.5 is not an extreme assumption.")
(OUT / "nla2022_blocked_validation.txt").write_text("\n".join(lines) + "\n")
print(f"\nWrote {OUT}/nla2022_blocked_validation.txt and nla2022_blocked_folds.csv")
