# Protocol: how do common ways of handling suppressed death counts change an exposure-effect estimate?

**Status:** DRAFT prepared with Claude on 2026-11-13.
**Adopted by the student on:**Adopted by the student on:** 2026-11-28 (entered in this file on 2026-12-08)

## 1. Question
When CDC WONDER hides death counts of 1 to 9, which way of handling the hidden counts gives the most trustworthy estimate of an exposure effect (a rate ratio per IQR)? Methods compared: dropping them, substituting a single value, and treating each one as a value known only to lie in [1, 9] (interval-censored).

## 2. Why, and what is not claimed
My bloom paper uses the interval-censored approach (about 22% of pooled kidney counties and about 45% of annual county-year counts are suppressed). Published work already handles WONDER suppression with Bayesian models (Quick 2019; Kao 2023) and simulates suppression bias (Gahan 2026, preprint; Cao 2026, preprint). I do **not** claim a new method. The test is a head-to-head comparison for exposure-effect estimation, using the real county structure.

## 3. Simulated data
- **Counties:** the real pooled kidney set (978 counties), the real neighbor graph (3,081 counties), real expected deaths (from national age-specific rates), real exposure (IQR-scaled).
- **True effect:** rate ratio per IQR of 1.00 and 1.10 first. 1.05 and 1.20 are added if time allows.
- **Spatial effect:** a smooth random field over the county graph, SD 0.2 in v1. Before the full run I will re-set this from the real fitted model. Any change goes in the log below.
- **Counts:** Poisson (v1). **CDC rule:** every count from 1 to 9 is hidden.
- **Amount of suppression:** two levels. Real county sizes (about 20% of counts suppressed, like the pooled data) and expected deaths multiplied by 0.3 (about 45%, like the annual panel).

## 4. Methods compared (same spatial model, same priors for all)
1. Reference: nothing hidden. 2. Drop suppressed counties. 3. Substitute 5. 4. Substitute the expected count (added later). 5. Multiple imputation, random draws from 1 to 9 (added later). 6. Interval-censored [1, 9].

## 5. Metrics (per scenario)
Bias of the log rate ratio; root-mean-square error; coverage of the 95% interval; mean interval width; share of intervals that exclude 1 (false-positive rate when the true ratio is 1.00, power otherwise); and the error of each method relative to the fit with nothing hidden on the same simulated data (a paired comparison that removes simulation noise).

## 6. Replicates
200 per scenario for the reported run. A spatial fit takes about 30 seconds, so 4 scenarios x 4 methods x 200 is about 30 hours of computing, split across several processes. 3 to 5 replicates for code checks.

## 7. Rules fixed in advance
- Every scenario is reported, including ones where the censored method does not do best.
- No scenario or method is dropped after seeing results.
- "Adequate" coverage means 92 to 98% (with 200 replicates the Monte Carlo error is about plus or minus 1.5%).
- Any change to this protocol is logged below with its date and reason.

## 8. Real-data step (December)
(a) Re-run the bloom analysis under each method and report how much the answer moves. (b) Raise the suppression threshold artificially (for example, hide counts below 20) so some hidden counts have known true values, and see which method recovers them best.

## 9. Known limits (stated before running)
v1 uses Poisson counts with no extra variation, no covariates in the fitted models, one outcome (kidney) and one exposure. A simulation is simpler than reality, which is why step 8 is on real data.

## 10. Tools and disclosure
The protocol and code were drafted with Claude. I run the code, review it, and make the decisions. Disclose on Form 2A and in the project documents to match.

## 11. Change log
| Date | Change | Reason |
|---|---|---|
| 2026-11-15 | Added the 45% suppression level, set 200 replicates, added the paired metric | Code-check runs (3 replicates each) showed no visible difference between methods at 20% suppression, and a spatial fit costs about 30 seconds. Pilot numbers are not reported. |
| 2026-11-15 | Main grid run at spatial SD 0.2, 100 replicates per scenario instead of the 200 in section 6, BYM2 fit for all runs (iid and non-spatial fits were tested in code checks and rejected) | SD 0.2 was a guess; the fast models gave a different direction for the substitute-5 error than the spatial model, so they are not valid stand-ins. Pilot numbers are not reported. |
| 2026-11-15 to 2026-11-16 | Re-ran the two RR 1.10 scenarios at spatial SD 0.37 (from the real kidney model, 95% interval 0.34 to 0.41), 30 replicates each | Calibrated to the fitted model. Both sets of results are reported. |
| 2026-11-19 to 2026-11-20 | Ran RR 1.00 (both suppression levels) and RR 1.10 at about 45% at SD 0.37, 100 replicates each. SD 0.37 became the main setting; RR 1.10 at about 20% stays at 30 replicates; SD 0.2 is kept as a sensitivity analysis | SD 0.37 is calibrated to the real model. |
| 2026-11-21 | Added expected-count substitution (subexp) and multiple imputation (mi) to the code; 2-replicate code test (numbers not reported) | Widen the comparison. Added after earlier results were seen. |
| 2026-11-21 | Multiple imputation draws each hidden count from 1 to 9 with probability proportional to a Poisson distribution at the county's expected count (5 imputations, pooled by Rubin's rules), not uniformly as in section 4 | Weighting by the expected count is more realistic than uniform draws; uniform remains an option in the code (IMP_DIST). |
| 2026-11-22 to 2026-11-23 | Ran subexp and mi in all four SD 0.37 scenarios (100, 100, 100 and 30 replicates) on the same simulated data (same seeds) as the earlier runs | Planned addition. |
| 2026-12-09 | Ran the real-data step (section 8): five methods on the real kidney data, and again with counts below 20 also hidden (threshold 20, the protocol's example, chosen before running); same model as the simulation (no covariates); one data set. A two-method code check ran first and was overwritten by the full run. | Protocol section 8. All results reported (Table 5). |
| | | |

2026-11-28: protocol adopted (read, edited and approved by the student). Entered in this file on 2026-12-08. All simulations reported had been run before this date.