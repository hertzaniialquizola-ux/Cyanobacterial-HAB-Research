# ============================================================================
# scripts/sim/sim_common.R -- shared functions for the suppression benchmark (v1)
# Run everything from the project root (the folder that contains scripts/ and outputs/).
#
# What it does:
#   load_sim_inputs()  reads the REAL county set, neighbor graph, expected deaths and exposure
#                      (same files and filters as scripts/fit_pooled_age_std.R)
#   make_truth()       invents a "true world": a known exposure effect + a smooth spatial effect,
#                      draws death counts, then applies the CDC rule (any count 1-9 is hidden)
#   fit_method()       analyzes the hidden-count data one of four ways and returns the exposure RR
# v1 simplifications (also stated in the protocol): Poisson counts, no covariates in the fit.
# ============================================================================
suppressWarnings({ library(sf); library(dplyr); library(INLA); library(Matrix) })
inla.setOption(num.threads = "1:1")
CENS <- c(1, 9)
PC <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)),
           phi  = list(prior = "pc", param = c(0.5, 0.5)))

load_sim_inputs <- function(outcome = "kidney") {
  dat <- read.csv("outputs/county_pooled_panel.csv", colClasses = c(county_fips = "character"))
  counties <- st_read("data/raw/census/county_boundaries/cb_2022_us_county_20m.shp", quiet = TRUE)
  counties <- counties[!(counties$STATEFP %in% c("02","15","72","78","66","60","69")), ]
  county_ids <- sort(intersect(
    unique(read.csv("outputs/county_year_panel_v2.csv", colClasses = c(county_fips = "character"))$county_fips),
    as.character(counties$GEOID)))
  g <- inla.read.graph("outputs/model_mi/county_graph.adj")
  stopifnot(g$n == length(county_ids))                 # same node order as the real models
  idx_map <- data.frame(county_fips = county_ids, idx = seq_along(county_ids))
  dat <- dat %>% inner_join(idx_map, by = "county_fips")
  dcol <- paste0(outcome, "_deaths"); scol <- paste0(outcome, "_suppressed"); ecol <- paste0(outcome, "_expected")
  dat[[scol]] <- as.logical(dat[[scol]])
  d <- dat %>% filter(!is.na(px_mean), n_years_exposure >= 3, !is.na(rucc),
                      if_all(c(well, surf, pov, inc, blk, hsp, aian), ~ !is.na(.)),
                      !is.na(.data[[ecol]]), .data[[ecol]] > 0,
                      !is.na(.data[[dcol]]) | .data[[scol]])
  d$E <- d[[ecol]]
  d$expo_z <- (d$px_mean - mean(d$px_mean)) / IQR(d$px_mean)
  y_obs <- ifelse(d[[scol]], 4.5, d[[dcol]])           # only used to set the baseline rate
  b0 <- log(sum(y_obs) / sum(d$E))
  # symmetric 0/1 adjacency matrix for the full county graph
  W <- sparseMatrix(i = rep(seq_len(g$n), g$nnbs), j = unlist(g$nbs), x = 1, dims = c(g$n, g$n))
  W <- 1 * ((W + t(W)) > 0)
  cat(sprintf("Simulation inputs: %d counties (real set), %d graph nodes, baseline log-rate %.3f\n",
              nrow(d), g$n, b0))
  list(d = as.data.frame(d[, c("county_fips", "idx", "E", "expo_z")]), g = g, W = W, b0 = b0)
}

# smooth random spatial field over the whole county graph (proper CAR; neighbors have similar values)
draw_spatial <- function(W, sd_target, rho = 0.99) {
  n <- nrow(W)
  Q <- Diagonal(x = as.numeric(rowSums(W))) - rho * W + Diagonal(n, x = rep(0.01, n))
  Q <- forceSymmetric(as(Q, "CsparseMatrix"))
  R <- chol(Q)                                         # upper triangular, t(R) %*% R = Q
  u <- as.numeric(solve(R, rnorm(n)))
  u <- u - mean(u)
  u * sd_target / sd(u)
}

make_truth <- function(inp, rr, sd_u, seed, e_mult = 1) {
  set.seed(seed)
  u <- draw_spatial(inp$W, sd_u)
  d <- inp$d
  d$E <- d$E * e_mult                                  # e_mult < 1 = smaller counties = more suppression
  d$mu <- d$E * exp(inp$b0 + log(rr) * d$expo_z + u[d$idx])
  d$y_true <- rpois(nrow(d), d$mu)
  d$supp <- d$y_true >= CENS[1] & d$y_true <= CENS[2]  # the CDC rule
  d
}

fit_method <- function(d, method, g, spatial = TRUE) {
  dd <- d; family <- "poisson"; cf <- list()
  if (method == "truth") {                             # reference: nothing hidden
    dd$y <- dd$y_true
  } else if (method == "drop") {                       # drop suppressed counties
    dd <- dd[!dd$supp, ]; dd$y <- dd$y_true
  } else if (method == "sub5") {                       # replace each hidden count with 5
    dd$y <- ifelse(dd$supp, 5, dd$y_true)
  } else if (method == "censored") {                   # your method: hidden count lies in [1, 9]
    dd$y <- ifelse(dd$supp, CENS[1], dd$y_true)
    family <- "cenpoisson"; cf <- list(cenpoisson.I = CENS)
  } else if (method == "subexp") {                     # replace each hidden count with the county's expected count, kept within 1-9
    dd$y <- ifelse(dd$supp, pmin(pmax(round(dd$E), CENS[1]), CENS[2]), dd$y_true)
  } else stop("unknown method: ", method)
  dd$off <- log(dd$E)
  # spatial can be TRUE/FALSE (old style) or one of "bym2", "iid" (county random effect, no spatial term), "none"
  mod <- if (is.logical(spatial)) ifelse(spatial, "bym2", "none") else spatial
  fm <- switch(mod,
    bym2 = y ~ 1 + expo_z + f(idx, model = "bym2", graph = g, scale.model = TRUE, hyper = PC),
    iid  = y ~ 1 + expo_z + f(idx, model = "iid", hyper = list(prec = PC$prec)),
    none = y ~ 1 + expo_z,
    stop("unknown model: ", mod))
  t0 <- Sys.time()
  out <- tryCatch({
    fit <- inla(fm, family = family, data = dd, offset = off, control.family = cf)
    s <- fit$summary.fixed["expo_z", ]
    data.frame(method = method, rr = exp(s$mean), lo = exp(s[["0.025quant"]]),
               hi = exp(s[["0.975quant"]]), n_used = nrow(dd), ok = TRUE)
  }, error = function(e) {
    message("fit failed (", method, "): ", conditionMessage(e))
    data.frame(method = method, rr = NA_real_, lo = NA_real_, hi = NA_real_, n_used = nrow(dd), ok = FALSE)
  })
  out$secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out
}

# ----------------------------------------------------------------------------
# Multiple imputation (method "mi"), added Nov 2026.
# Each hidden count is drawn M times from the values 1-9, each completed data set is fitted with the
# same model as the other methods, and the M estimates are pooled with Rubin's rules (normal approximation
# on the log rate ratio, t interval with Rubin's degrees of freedom).
#   dist = "truncpois": draw k in 1..9 with probability proportional to Poisson(k; expected count of that county)
#   dist = "uniform"  : draw k uniformly from 1..9 (the wording in the first protocol draft)
# The draws use their own seed, so they never change the simulated data.
# ----------------------------------------------------------------------------
fit_mi <- function(d, g, spatial = "bym2", M = 5, seed = 1, dist = "truncpois") {
  t0 <- Sys.time()
  mod <- if (is.logical(spatial)) ifelse(spatial, "bym2", "none") else spatial
  fm <- switch(mod,
    bym2 = y ~ 1 + expo_z + f(idx, model = "bym2", graph = g, scale.model = TRUE, hyper = PC),
    iid  = y ~ 1 + expo_z + f(idx, model = "iid", hyper = list(prec = PC$prec)),
    none = y ~ 1 + expo_z,
    stop("unknown model: ", mod))
  set.seed(as.integer(seed) + 777777L)
  vals <- CENS[1]:CENS[2]
  draw_hidden <- function(lam) {
    if (dist == "uniform") return(sample(vals, length(lam), replace = TRUE))
    vapply(lam, function(l) sample(vals, 1, prob = dpois(vals, max(l, 1e-6))), numeric(1))
  }
  est <- numeric(0); se <- numeric(0)
  for (k in seq_len(M)) {
    dd <- d
    dd$y <- dd$y_true
    dd$y[dd$supp] <- draw_hidden(dd$E[dd$supp])
    dd$off <- log(dd$E)
    fitk <- tryCatch(inla(fm, family = "poisson", data = dd, offset = off), error = function(e) {
      message("mi fit failed (imputation ", k, "): ", conditionMessage(e)); NULL })
    if (!is.null(fitk)) {
      s <- fitk$summary.fixed["expo_z", ]
      est <- c(est, s$mean); se <- c(se, s$sd)
    }
  }
  if (length(est) < 2) {
    out <- data.frame(method = "mi", rr = NA_real_, lo = NA_real_, hi = NA_real_, n_used = nrow(d), ok = FALSE)
  } else {
    m <- length(est)
    qbar <- mean(est); W <- mean(se^2); B <- var(est)
    Tt <- W + (1 + 1 / m) * B
    df <- if (B < 1e-12) Inf else (m - 1) * (1 + W / ((1 + 1 / m) * B))^2
    half <- qt(0.975, df) * sqrt(Tt)
    out <- data.frame(method = "mi", rr = exp(qbar), lo = exp(qbar - half), hi = exp(qbar + half),
                      n_used = nrow(d), ok = TRUE)
  }
  out$secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out
}
