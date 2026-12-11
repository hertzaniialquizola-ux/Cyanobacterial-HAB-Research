# ============================================================================
# scripts/sim/sim02_three_methods.R -- hide counts 1-9, then analyze three ways vs the no-suppression reference
#   truth     nothing hidden (the best case, for comparison)
#   drop      throw away suppressed counties
#   sub5      replace every hidden count with 5
#   censored  hidden count is known only to lie in [1, 9]  (the method in the paper)
#   subexp    replace every hidden count with the county's expected count, kept within 1-9   (added Nov 2026)
#   mi        multiple imputation of the hidden counts, pooled by Rubin's rules (see fit_mi)   (added Nov 2026)
# Run from the project root:   REPS=3 RR_LIST=1.00,1.10 Rscript scripts/sim/sim02_three_methods.R
# Settings: REPS (default 3), RR_LIST (default 1.00,1.10), SD_U (0.2), SPATIAL (1), E_MULT (1), OUT_TAG ("")
#   E_MULT < 1 makes counties effectively smaller (more suppression); > 1 makes them larger (less).
# Results are written after every replicate, so an interrupted run keeps what finished.
# 3 replicates is a CODE CHECK. The real benchmark uses 500 replicates AFTER the protocol is dated.
# ============================================================================
source("scripts/sim/sim_common.R")
REPS    <- as.integer(Sys.getenv("REPS", "3"))
RR_LIST <- as.numeric(strsplit(Sys.getenv("RR_LIST", "1.00,1.10"), ",")[[1]])
SD_U    <- as.numeric(Sys.getenv("SD_U", "0.2"))
SPATIAL <- Sys.getenv("SPATIAL", "1") == "1"
MODEL   <- Sys.getenv("MODEL", ifelse(SPATIAL, "bym2", "none"))   # "bym2" (slow), "iid" (fast), or "none"
E_MULT  <- as.numeric(Sys.getenv("E_MULT", "1"))
# METHODS: comma-separated list; default = the four original methods. New (Nov 2026): subexp, mi.
# To get only the new methods for data already simulated (same SD_U, E_MULT, RR and seeds), use METHODS=subexp,mi
# and pair them with the "truth" rows of the earlier run by (rr_true, rep).
METHODS <- strsplit(Sys.getenv("METHODS", "truth,drop,sub5,censored"), ",")[[1]]
M_IMP    <- as.integer(Sys.getenv("M_IMP", "5"))             # number of imputations for method "mi"
IMP_DIST <- Sys.getenv("IMP_DIST", "truncpois")              # "truncpois" or "uniform"
dir.create("outputs/sim", showWarnings = FALSE, recursive = TRUE)
TAG     <- Sys.getenv("OUT_TAG", "")   # e.g. OUT_TAG=_heavy, so separate runs write separate files
outfile <- sprintf("outputs/sim/sim02_results%s.csv", TAG)

inp <- load_sim_inputs("kidney")
res <- NULL
for (rr in RR_LIST) for (r in seq_len(REPS)) {
  seed <- as.integer(round(rr * 100)) * 10000L + r
  d <- make_truth(inp, rr, SD_U, seed = seed, e_mult = E_MULT)
  cat(sprintf("RR_true=%.2f rep %d/%d: %.1f%% suppressed\n", rr, r, REPS, 100 * mean(d$supp)))
  for (m in METHODS) {
    fit <- if (m == "mi") fit_mi(d, inp$g, MODEL, M = M_IMP, seed = seed, dist = IMP_DIST) else fit_method(d, m, inp$g, MODEL)
    res <- rbind(res, cbind(rr_true = rr, rep = r, seed = seed, e_mult = E_MULT, sd_u = SD_U,
                            pct_supp = 100 * mean(d$supp), fit))
  }
  write.csv(res, outfile, row.names = FALSE)
}

ok <- res[res$ok, ]
summ <- ok %>% group_by(rr_true, method) %>%
  summarise(reps = n(), mean_rr = mean(rr),
            bias_logRR = mean(log(rr) - log(rr_true)),
            rmse_logRR = sqrt(mean((log(rr) - log(rr_true))^2)),
            coverage = mean(lo <= rr_true & hi >= rr_true),
            mean_width = mean(hi - lo),
            excludes_1 = mean(lo > 1 | hi < 1),
            pct_supp = mean(pct_supp), .groups = "drop")
print(as.data.frame(summ), digits = 3, row.names = FALSE)
sumfile <- sprintf("outputs/sim/sim02_summary%s.csv", TAG)
write.csv(summ, sumfile, row.names = FALSE)
cat("\nSaved", outfile, "and", sumfile, "\n")
cat("With only a few replicates, coverage and bias are NOISY. This run only checks that the code works.\n")
