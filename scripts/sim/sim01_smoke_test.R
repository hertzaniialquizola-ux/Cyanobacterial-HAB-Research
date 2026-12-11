# ============================================================================
# scripts/sim/sim01_smoke_test.R -- does the engine recover a known effect when NOTHING is hidden?
# Run from the project root:   REPS=5 Rscript scripts/sim/sim01_smoke_test.R
# Optional settings (environment variables): REPS (default 5), RR_TRUE (1.10), SD_U (0.2), SPATIAL (1)
# This is a CODE CHECK, not a result. Do not report numbers from it.
# ============================================================================
source("scripts/sim/sim_common.R")
REPS    <- as.integer(Sys.getenv("REPS", "5"))
RR_TRUE <- as.numeric(Sys.getenv("RR_TRUE", "1.10"))
SD_U    <- as.numeric(Sys.getenv("SD_U", "0.2"))
SPATIAL <- Sys.getenv("SPATIAL", "1") == "1"
dir.create("outputs/sim", showWarnings = FALSE, recursive = TRUE)

inp <- load_sim_inputs("kidney")
res <- do.call(rbind, lapply(seq_len(REPS), function(r) {
  d <- make_truth(inp, RR_TRUE, SD_U, seed = 1000 + r)
  cat(sprintf("rep %d: %d counties, %.1f%% of counts fall in 1-9 (real pooled kidney: about 22%%)\n",
              r, nrow(d), 100 * mean(d$supp)))
  cbind(rep = r, pct_supp = 100 * mean(d$supp), fit_method(d, "truth", inp$g, SPATIAL))
}))
write.csv(res, "outputs/sim/sim01_smoke_test.csv", row.names = FALSE)
print(res, digits = 3, row.names = FALSE)
ok <- res[res$ok, ]
cat(sprintf("\nTrue RR per IQR = %.2f.  Mean estimate over %d reps = %.3f (SD across reps %.3f).  95%% interval contained the truth in %d of %d reps.\n",
            RR_TRUE, nrow(ok), mean(ok$rr), sd(ok$rr), sum(ok$lo <= RR_TRUE & ok$hi >= RR_TRUE), nrow(ok)))
cat("Saved outputs/sim/sim01_smoke_test.csv\n")
