# ============================================================================
# scripts/sim/calibrate_spatial_sd.R -- how big is the county-to-county random variation in the REAL fitted model?
# Refits the real pooled, age-standardized kidney and liver models (same data, covariates and priors as
# scripts/fit_pooled_age_std.R with NO_LST=1) and reports the BYM2 total standard deviation (1/sqrt(precision))
# and the spatial share (phi). Use the SD as SD_U in the simulation.
# Run from the project root:   time Rscript scripts/sim/calibrate_spatial_sd.R
# Writes outputs/sim/calibrated_spatial_sd.csv
# ============================================================================
suppressWarnings({ library(sf); library(spdep); library(dplyr); library(INLA) })
inla.setOption(num.threads = "1:1")
CENS <- c(1, 9)
dat <- read.csv("outputs/county_pooled_panel.csv", colClasses = c(county_fips = "character"))
counties <- st_read("data/raw/census/county_boundaries/cb_2022_us_county_20m.shp", quiet = TRUE)
counties <- counties[!(counties$STATEFP %in% c("02","15","72","78","66","60","69")), ]
county_ids <- sort(intersect(unique(read.csv("outputs/county_year_panel_v2.csv", colClasses = c(county_fips = "character"))$county_fips),
                             as.character(counties$GEOID)))
g <- inla.read.graph("outputs/model_mi/county_graph.adj")
stopifnot(g$n == length(county_ids))
idx_map <- data.frame(county_fips = county_ids, idx = seq_along(county_ids))
dat <- dat %>% inner_join(idx_map, by = "county_fips") %>%
  mutate(ww10 = well * 10, sw10 = surf * 10, pov10 = pov * 10, inc10k = inc / 1e4, blk10 = blk * 10,
         hsp10 = hsp * 10, aian10 = aian * 10, rucc_f = factor(round(rucc)))
lake <- dat %>% filter(!is.na(px_mean), n_years_exposure >= 3, !is.na(rucc_f),
                       if_all(c(ww10, sw10, pov10, inc10k, blk10, hsp10, aian10), ~ !is.na(.)))
lake$expo_z <- (lake$px_mean - mean(lake$px_mean)) / IQR(lake$px_mean)
covs <- c("ww10", "sw10", "pov10", "inc10k", "blk10", "hsp10", "aian10", "rucc_f")
pc <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)), phi = list(prior = "pc", param = c(0.5, 0.5)))
res <- list()
for (oc in c("kidney", "liver")) {
  dcol <- paste0(oc, "_deaths"); scol <- paste0(oc, "_suppressed"); ecol <- paste0(oc, "_expected")
  lake[[scol]] <- as.logical(lake[[scol]])
  d <- lake %>% filter(!is.na(.data[[ecol]]), .data[[ecol]] > 0, !is.na(.data[[dcol]]) | .data[[scol]])
  d$y <- ifelse(d[[scol]], CENS[1], d[[dcol]]); d$off <- log(d[[ecol]])
  fm <- as.formula(paste("y ~ 1 + expo_z +", paste(covs, collapse = " + "),
                         "+ f(idx, model='bym2', graph=g, scale.model=TRUE, hyper=pc)"))
  fit <- inla(fm, family = "cenpoisson", data = d, offset = off, control.family = list(cenpoisson.I = CENS))
  mp <- fit$marginals.hyperpar[["Precision for idx"]]
  sd_mean <- inla.emarginal(function(x) 1 / sqrt(x), mp)
  sd_q <- inla.qmarginal(c(0.025, 0.5, 0.975), inla.tmarginal(function(x) 1 / sqrt(x), mp))
  phi_mean <- inla.emarginal(function(x) x, fit$marginals.hyperpar[["Phi for idx"]])
  cat(sprintf("%s: %d counties, SD mean %.3f (median %.3f, 95%% interval %.3f to %.3f), phi mean %.2f\n",
              oc, nrow(d), sd_mean, sd_q[2], sd_q[1], sd_q[3], phi_mean))
  res[[oc]] <- data.frame(outcome = oc, n_counties = nrow(d), sd_mean = sd_mean, sd_median = sd_q[2],
                          sd_lo95 = sd_q[1], sd_hi95 = sd_q[3], phi_mean = phi_mean)
}
out <- do.call(rbind, res)
dir.create("outputs/sim", showWarnings = FALSE, recursive = TRUE)
write.csv(out, "outputs/sim/calibrated_spatial_sd.csv", row.names = FALSE)
cat("\nSimulation used SD_U = 0.2. Saved outputs/sim/calibrated_spatial_sd.csv\n")
