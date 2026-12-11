#!/usr/bin/env bash
# run_k70_liver_control.sh -- alcohol-related liver disease (ICD-10 K70) as a comparison outcome.
#
# WHY K70: the paper's liver outcome (K74 fibrosis/cirrhosis + K76 other liver disease) is shaped by alcohol, hepatitis C, obesity
# and rural health care. K70 (alcoholic liver disease) carries the alcohol/rural/socio-economic part of that confounding but,
# unlike K74/K76, is not expected to respond to a microcystin exposure in the same way. So:
#   * K70 ~ 1.00 and liver ~ 1.00      -> no information about confounding (both null)
#   * K70 > 1 and liver ~ 1            -> bloom counties differ in alcohol-related liver deaths: residual confounding is plausible
#   * liver > 1 and K70 ~ 1            -> a liver signal that is not explained by the alcohol pattern (would justify a closer look)
# It is a comparison outcome, not a clean negative control: alcohol-related cirrhosis can also be recorded as K74.
#
# STEP 1 (by hand, CDC WONDER, https://wonder.cdc.gov/mcd-icd10-expanded.html, "Multiple Cause of Death, 2018-2024, Single Race")
#   Export A: county-level deaths from K70
#     Section 1  Group Results By: County            (leave the second box "None")
#     Section 2  Select the states: All
#     Section 6  Underlying Cause of Death (UCD): ICD-10 Codes -> K70  (Alcoholic liver disease); do NOT use the MCD section 7 box
#     Years: select ALL years 2018-2024 together (not grouped by year, so each county has one pooled row)
#     Options:   Show Zero Values, Show Suppressed Values; Export Results (tab-delimited) -> save as data/raw/cdc_pooled/county_k70.tsv
#   Export B: national deaths by age for K70
#     Section 1  Group Results By: Ten-Year Age Groups (no county, no year grouping); Section 2 states: All; same K70 UCD and years
#     Export Results -> save as data/raw/cdc_pooled/national_age_k70.tsv
#   The file names must match exactly (the loader accepts .txt, .tsv or .csv). Check the footer of each file lists "UCD - ICD-10 Codes: K70".
#
# STEP 2 (this script): rebuild the pooled panel and refit all pooled outcomes (kidney, liver, K70, accidental deaths).
#   NO_LST=1 bash scripts/run_k70_liver_control.sh
# Output: outputs/model_pooled_nolst/results_pooled.csv  (look at the "k70" row beside "liver"); coefficients in coef_k70.csv
set -euo pipefail
D=data/raw/cdc_pooled
ok=1
for f in county_k70 national_age_k70; do
  if ! compgen -G "$D/$f.*" >/dev/null; then echo "MISSING: $D/$f (.txt/.tsv/.csv) -- see STEP 1 in this script"; ok=0; fi
done
[ "$ok" = 1 ] || exit 1
for f in county_kidney county_liver national_age_kidney national_age_liver; do
  ls $D/$f.* >/dev/null 2>&1 || { echo "MISSING: $D/$f.* (the existing kidney/liver exports)"; exit 1; }
done
python scripts/build_pooled_panel.py
Rscript scripts/fit_pooled_age_std.R
echo; echo "Done. Compare the k70 and liver rows in the results file above."
