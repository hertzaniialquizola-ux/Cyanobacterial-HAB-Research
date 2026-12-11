"""Supplement S7 tables for the suppression benchmark.
S7a: spatial SD 0.37, all six fits, absolute performance (bias, RMSE, coverage, exclusion of 1) plus the paired comparison.
S7b: spatial SD 0.2 sensitivity grid (the first grid; four fits only: nothing hidden, drop, substitute 5, interval-censored).
Usage (project root): python3 -I scripts/make_table_suppression_supp.py [sim_dir]
Writes outputs/sim/tableS7a_sd037.{csv,md} and tableS7b_sd02.{csv,md}."""
import os, sys, numpy as np, pandas as pd
SIM = sys.argv[1] if len(sys.argv) > 1 else "outputs/sim"
S37 = [("True RR 1.00, about 20% hidden", ["cal100_rr100_light", "new_rr100_light"]),
       ("True RR 1.00, about 45% hidden", ["cal100_rr100_heavy", "new_rr100_heavy"]),
       ("True RR 1.10, about 20% hidden", ["cal_rr110_light", "new_rr110_light"]),
       ("True RR 1.10, about 45% hidden", ["cal100_rr110_heavy", "new_rr110_heavy"])]
S02 = [("True RR 1.00, about 20% hidden", ["g_rr100_light"]), ("True RR 1.00, about 45% hidden", ["g_rr100_heavy"]),
       ("True RR 1.10, about 20% hidden", ["g_rr110_light"]), ("True RR 1.10, about 45% hidden", ["g_rr110_heavy"])]
NM = {"truth": "Nothing hidden (reference)", "censored": "Interval-censored [1, 9]", "drop": "Drop suppressed counties",
      "sub5": "Substitute 5", "subexp": "Substitute expected count", "mi": "Multiple imputation"}
ORDER = ["truth", "censored", "drop", "sub5", "subexp", "mi"]
fmt = lambda v, d=2, sign=True: (f"{v:+.{d}f}" if sign else f"{v:.{d}f}").replace("-", "−")

def load(tags, sd):
    parts = [pd.read_csv(os.path.join(SIM, f"sim02_results_{t}.csv")) for t in tags]
    d = pd.concat(parts)
    assert (d.ok == True).all() and (abs(d.sd_u - sd) < 1e-9).all()
    if len(parts) == 2:   # pair old and new files on seed and pct_supp
        k = ["rr_true", "rep"]; a = parts[0].groupby(k)[["seed", "pct_supp"]].first(); b = parts[1].groupby(k)[["seed", "pct_supp"]].first()
        j = a.join(b, lsuffix="_o", rsuffix="_n", how="outer")
        assert not j.isna().any().any() and (j.seed_o == j.seed_n).all() and np.allclose(j.pct_supp_o, j.pct_supp_n)
    return d

def table(spec, sd):
    rows = []
    for title, tags in spec:
        d = load(tags, sd); rr0 = d.rr_true.iloc[0]; n = d.rep.nunique()
        w = {m: d[d.method == m].set_index("rep") for m in d.method.unique()}
        for m in [x for x in ORDER if x in w]:
            x, t = w[m], w["truth"]
            diff = 100 * (np.log(x.rr) - np.log(t.rr)); err = np.log(x.rr) - np.log(rr0)
            rows.append(dict(scenario=f"{title} ({n} replicates; {x.pct_supp.mean():.1f}% hidden)", method=NM[m],
                mean_rr=x.rr.mean(), bias_pct=100 * err.mean(), rmse_pct=100 * np.sqrt((err ** 2).mean()),
                coverage=100 * ((x.lo <= rr0) & (rr0 <= x.hi)).mean(), excl1=100 * ((x.lo > 1) | (x.hi < 1)).mean(),
                paired=("" if m == "truth" else f"{fmt(diff.mean())} (±{1.96 * diff.std(ddof=1) / np.sqrt(n):.2f})"),
                width_ratio=((np.log(x.hi) - np.log(x.lo)).mean() / (np.log(t.hi) - np.log(t.lo)).mean())))
    return pd.DataFrame(rows)

def write(df, base):
    head = ["Scenario", "Method", "Mean RR", "Bias, % (log RR vs true)", "RMSE, % (log RR)", "Coverage, %", "Excluding 1, %",
            "Estimate vs. nothing hidden, % (± 95% interval)", "Width vs. nothing hidden"]
    out, last = [], None
    for _, r in df.iterrows():
        sc = r.scenario if r.scenario != last else ""; last = r.scenario
        out.append([sc, r.method, f"{r.mean_rr:.3f}", fmt(r.bias_pct), f"{r.rmse_pct:.2f}", f"{r.coverage:.0f}", f"{r.excl1:.0f}",
                    r.paired if r.paired else "—", f"{r.width_ratio:.2f}"])
    pd.DataFrame(out, columns=head).to_csv(base + ".csv", index=False, encoding="utf-8-sig")
    with open(base + ".md", "w", encoding="utf-8") as fh:
        fh.write("| " + " | ".join(head) + " |\n|" + "---|" * len(head) + "\n")
        for r in out: fh.write("| " + " | ".join(r) + " |\n")
    print("wrote", base + ".csv and .md")

a = table(S37, 0.37); b = table(S02, 0.2)
write(a, os.path.join(SIM, "tableS7a_sd037")); write(b, os.path.join(SIM, "tableS7b_sd02"))
