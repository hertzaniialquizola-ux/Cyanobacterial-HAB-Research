# ============================================================================
# scripts/sim/real01_real_data_check.R -- protocol section 8: the benchmark on the REAL kidney data
# Written 2026-12-09. Run from the project root:   Rscript scripts/sim/real01_real_data_check.R
#
# Same model as the simulation (BYM2 + exposure per IQR + log expected offset, NO covariates), so the real-data
# numbers can be compared with Table 4. The real primary models also use covariates; those are not changed here.
#
# Part (a): the real data as CDC published them. Counts of 1-9 are hidden. Fit each method, report how far each
#           estimate is from the interval-censored fit (the method used in the paper).
# Part (b): hide ALSO every observed count below THRESH (default 20; the protocol's own example). Those counties
#           have known true counts, so the answer can be checked. Reference = the part (a) interval-censored fit,
#           which used the true counts of those counties. Hidden range becomes [1, THRESH - 1].
#
# Settings (all optional): METHODS (default drop,sub5,censored,subexp,mi)   THRESH (default 20)   M_IMP (5)   IMP_DIST (truncpois)
# This is ONE real data set, so there are no replicates and no Monte Carlo interval. Report it as one real example.
# ============================================================================
source("scripts/sim/sim_common.R")
METHODS  <- strsplit(Sys.getenv("METHODS", "drop,sub5,censored,subexp,mi"), ",")[[1]]
THRESH   <- as.integer(Sys.getenv("THRESH", "20"))
M_IMP    <- as.integer(Sys.getenv("M_IMP", "5"))
IMP_DIST <- Sys.getenv("IMP_DIST", "truncpois")
dir.create("outputs/sim", showWarnings = FALSE, recursive = TRUE)

inp <- load_sim_inputs("kidney")                      # the same 978 counties, graph, expected deaths and exposure
obs <- read.csv("outputs/county_pooled_panel.csv", colClasses = c(county_fips = "character"))
m   <- match(inp$d$county_fips, obs$county_fips)
stopifnot(!anyNA(m))
d0 <- inp$d
d0$y_true <- obs$kidney_deaths[m]                     # observed count; NA where CDC hid it
d0$supp   <- as.logical(obs$kidney_suppressed[m])
stopifnot(!anyNA(d0$supp))
d0$y_true[d0$supp] <- NA                              # hidden counts are unknown
stopifnot(!anyNA(d0$y_true[!d0$supp]))
cat(sprintf("\nReal kidney data: %d counties, %d hidden by CDC (%.1f%%)\n", nrow(d0), sum(d0$supp), 100 * mean(d0$supp)))

run_fits <- function(d, part, hi) {
  CENS <<- c(1, hi)                                   # the hidden range used by every method in this part
  out <- NULL
  for (meth in METHODS) {
    cat(sprintf("  part %s, method %s ...\n", part, meth)); flush.console()
    fit <- if (meth == "mi") fit_mi(d, inp$g, "bym2", M = M_IMP, seed = 1, dist = IMP_DIST) else fit_method(d, meth, inp$g, "bym2")
    out <- rbind(out, cbind(part = part, thresh = hi + 1, pct_hidden = 100 * mean(d$supp), fit))
  }
  out
}

resA <- run_fits(d0, "a", 9)
refA <- resA[resA$method == "censored", ]
stopifnot(nrow(refA) == 1, refA$ok)

d1 <- d0
newly <- !d0$supp & d0$y_true < THRESH
d1$supp <- d0$supp | newly
cat(sprintf("\nPart (b): also hiding %d counties with observed counts 10 to %d; %.1f%% now hidden.\n",
            sum(newly), THRESH - 1, 100 * mean(d1$supp)))
resB <- run_fits(d1, "b", THRESH - 1)

res <- rbind(resA, resB)
res$diff_vs_ref_pct <- 100 * (log(res$rr) - log(refA$rr))   # about the % change in the rate ratio
res$width_ratio     <- (log(res$hi) - log(res$lo)) / (log(refA$hi) - log(refA$lo))
res$excl1           <- res$lo > 1 | res$hi < 1
print(res[, c("part", "method", "pct_hidden", "n_used", "rr", "lo", "hi", "diff_vs_ref_pct", "width_ratio", "excl1", "ok")],
      digits = 4, row.names = FALSE)
write.csv(res, "outputs/sim/real01_results.csv", row.names = FALSE)
cat("\nSaved outputs/sim/real01_results.csv\n")
cat("Reference = part (a) interval-censored fit (RR ", sprintf("%.3f", refA$rr), ", ", sprintf("%.3f", refA$lo), " to ", sprintf("%.3f", refA$hi), ").\n", sep = "")
