"""Table 4 for the suppression benchmark: merges the old (truth, censored, drop, sub5) and new (subexp, mi)
result files for SD 0.37 and pairs them by (rr_true, rep). The new files carry no truth rows, so pairing is
checked on seed and pct_supp instead. Usage (project root): python3 scripts/make_table_suppression_benchmark.py [sim_dir] [out_csv]"""
import os, sys, numpy as np, pandas as pd
SIM = sys.argv[1] if len(sys.argv) > 1 else "outputs/sim"
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(SIM, "table4_suppression_benchmark.csv")
CELLS = [("RR1.00 ~20%", "cal100_rr100_light", "new_rr100_light"),
         ("RR1.00 ~45%", "cal100_rr100_heavy", "new_rr100_heavy"),
         ("RR1.10 ~20%", "cal_rr110_light", "new_rr110_light"),
         ("RR1.10 ~45%", "cal100_rr110_heavy", "new_rr110_heavy")]
METHODS = ["censored", "drop", "sub5", "subexp", "mi"]
def rd(tag): return pd.read_csv(os.path.join(SIM, f"sim02_results_{tag}.csv"))
def merge(old_tag, new_tag):
    o, n = rd(old_tag), rd(new_tag)
    k = ["rr_true", "rep"]
    a, b = o.groupby(k)[["seed", "pct_supp"]].first(), n.groupby(k)[["seed", "pct_supp"]].first()
    j = a.join(b, lsuffix="_o", rsuffix="_n", how="outer")
    assert not j.isna().any().any(), "unpaired replicates"
    assert (j.seed_o == j.seed_n).all() and np.allclose(j.pct_supp_o, j.pct_supp_n), "seed/pct_supp differ"
    d = pd.concat([o, n]); assert (d.ok == True).all(), "failed fits"
    assert d.sd_u.nunique() == 1 and abs(d.sd_u.iloc[0] - 0.37) < 1e-9
    return d
def summarize(label, d):
    rr_true = d.rr_true.iloc[0]; reps = d.rep.nunique()
    w = {m: d[d.method == m].set_index("rep") for m in ["truth"] + METHODS}
    rows = []
    for m in ["truth"] + METHODS:
        x, t = w[m], w["truth"]
        diff = 100 * (np.log(x.rr) - np.log(t.rr))
        width = (np.log(x.hi) - np.log(x.lo)); twidth = (np.log(t.hi) - np.log(t.lo))
        rows.append(dict(cell=label, reps=reps, method=m, pct_supp=x.pct_supp.mean(),
            paired_diff_pct=diff.mean(), paired_diff_ci=1.96 * diff.std(ddof=1) / np.sqrt(reps),
            width_ratio=width.mean() / twidth.mean(),
            coverage=100 * ((x.lo <= rr_true) & (rr_true <= x.hi)).mean(),
            excl1=100 * ((x.lo > 1) | (x.hi < 1)).mean(),
            mean_rr=x.rr.mean()))
    return rows
if __name__ == "__main__":
    allr = []
    for label, o, n in CELLS: allr += summarize(label, merge(o, n))
    df = pd.DataFrame(allr); df.to_csv(OUT, index=False)
    for label, *_ in CELLS:
        s = df[df.cell == label]
        print(f"\n{label} ({s.reps.iloc[0]} reps, mean suppressed {s.pct_supp.iloc[0]:.1f}%)")
        print(s[["method","paired_diff_pct","paired_diff_ci","width_ratio","coverage","excl1"]].round(2).to_string(index=False))
    print("\nwrote", OUT)
    # formatted Table 4 (markdown + csv that pastes into Word as a table)
    NM = {"truth": "Nothing hidden (reference)", "censored": "Interval-censored [1, 9]", "drop": "Drop suppressed counties",
          "sub5": "Substitute 5", "subexp": "Substitute expected count", "mi": "Multiple imputation"}
    f = lambda v, d=2: (f"{v:+.{d}f}" if v else f"{0:.{d}f}").replace("-", "\u2212")
    head = ["Scenario", "Method", "Estimate vs. nothing hidden, % (\u00b1 95% interval)", "Interval width vs. nothing hidden",
            "Intervals containing true value, %", "Intervals excluding 1, %"]
    rows = []
    for label, *_ in CELLS:
        s = df[df.cell == label]; n = int(s.reps.iloc[0])
        title = f"True RR {label.split()[0][2:]}, about {label.split()[1].strip('~')} hidden ({n} replicates)"
        for m in ["truth"] + METHODS:
            x = s[s.method == m].iloc[0]
            diff = "\u2014" if m == "truth" else f"{f(x.paired_diff_pct)} (\u00b1{x.paired_diff_ci:.2f})"
            rows.append([title if m == "truth" else "", NM[m], diff, "1.00" if m == "truth" else f"{x.width_ratio:.2f}",
                         f"{x.coverage:.0f}", f"{x.excl1:.0f}"])
    base = OUT.replace(".csv", "_formatted")
    pd.DataFrame(rows, columns=head).to_csv(base + ".csv", index=False, encoding="utf-8-sig")
    with open(base + ".md", "w", encoding="utf-8") as fh:
        fh.write("| " + " | ".join(head) + " |\n|" + "---|" * len(head) + "\n")
        for r in rows: fh.write("| " + " | ".join(r) + " |\n")
    print("wrote", base + ".csv", "and", base + ".md")
