# ============================================================================
# fit_bym2_county_trends.R -- does the null survive county-specific time trends?
#
# The primary model has a spatial county effect (BYM2), a shared year effect and a county-year IID term,
# but every county is assumed to follow the same national year pattern. If a county's mortality is drifting
# up or down for reasons unrelated to blooms (an ageing population, a closing hospital) and its bloom
# exposure drifts the same way, the exposure coefficient can pick that up.
# This script adds a random LINEAR TREND for every county,
#     f(idx2, year_c, model = "iid")     # slope_i * year_c, one slope per county
# so exposure is identified from year-to-year departures from each county's own trend, a stricter test.
# It refits the primary model and the next-year falsification model with and without the trends.
#
# Data construction is copied from fit_bym2_no_greatlakes.R / fit_bym2_final_v3.R, exposure scaled by the full-sample IQR.
# Run from the project root:
#   NO_LST=1 Rscript scripts/fit_bym2_county_trends.R
# Writes outputs/model_final_v3_nolst/county_trends.csv   (compare "no trend" rows with the primary 0.997 and falsification 0.981)
# Runtime: a few minutes per fit.
#
# How to read it: the exposure RR should stay near 1.00. Two things are NOT evidence of a problem: a wider interval (trends
# absorb variance) and a small DIC change. A shift of the primary RR above ~1.03 or below ~0.97 would be worth reporting.
# ============================================================================
suppressWarnings({ library(sf); library(spdep); library(dplyr); library(INLA) })
inla.setOption(num.threads = "1:1")
NO_LST <- Sys.getenv("NO_LST", "0") == "1"
OUT3 <- if (NO_LST) "outputs/model_final_v3_nolst" else "outputs/model_final_v3"
dir.create(OUT3, showWarnings = FALSE, recursive = TRUE)
CENS <- c(1, 9)

panel <- read.csv("outputs/county_year_panel_v2.csv", colClasses = c(county_fips = "character"))
panel$deaths_suppressed <- as.logical(panel$deaths_suppressed)
counties <- st_read("data/raw/census/county_boundaries/cb_2022_us_county_20m.shp", quiet = TRUE)
counties <- counties[!(counties$STATEFP %in% c("02","15","72","78","66","60","69")), ]
county_ids <- sort(intersect(unique(panel$county_fips), as.character(counties$GEOID)))
g <- inla.read.graph("outputs/model_mi/county_graph.adj")
stopifnot(g$n == length(county_ids))
idx_map <- data.frame(county_fips = county_ids, idx = seq_along(county_ids))

panel <- panel %>% filter(county_fips %in% county_ids, !is.na(population), population > 0) %>%
  inner_join(idx_map, by = "county_fips") %>%
  mutate(year_idx = year - min(year) + 1, log_pop = log(as.numeric(population)),
         y = ifelse(deaths_suppressed, CENS[1], deaths),
         ww10 = well_water_fraction * 10, sw10 = surface_supply_fraction * 10,
         pov10 = poverty_rate * 10, inc10k = median_household_income / 1e4, lst10 = lst_day_c / 10,
         age5 = pct_65plus * 20, blk10 = pct_black * 10, hsp10 = pct_hispanic * 10,
         aian10 = pct_aian * 10, rucc_f = factor(rucc),
         lake_county = as.integer(!is.na(cei)),
         idx2 = idx,                                   # second copy of the county index: carries the random slope
         year_c = (year - 2021) / 3)                   # centred, so slopes are per 3 years and the intercept is mid-period
panel$obs_id <- seq_len(nrow(panel))
covs <- c("ww10", "sw10", "pov10", "inc10k", "age5", "blk10", "hsp10", "aian10", "rucc_f", if (!NO_LST) "lst10")

lake <- panel %>% filter(lake_county == 1, (NO_LST | !is.na(lst_day_c)), !is.na(px_share_20k), !is.na(surface_supply_fraction),
                         if_all(c(pov10, inc10k, age5, blk10, hsp10, ww10, aian10), ~ !is.na(.)), !is.na(rucc_f))
lake$rucc_f <- droplevels(lake$rucc_f)
cat(sprintf("Analytic sample: %d rows, %d counties (the paper reports 6,675 county-years, 1,015 counties)\n",
            nrow(lake), n_distinct(lake$county_fips)))
iqr_full <- IQR(lake$px_share_20k); iqr_lead <- IQR(lake$px_lead1[!is.na(lake$px_lead1)])
lake$expo_z <- (lake$px_share_20k - mean(lake$px_share_20k)) / iqr_full
dl <- lake %>% filter(!is.na(px_lead1)); dl$lead_z <- (dl$px_lead1 - mean(dl$px_lead1)) / iqr_lead

pc <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)), phi = list(prior = "pc", param = c(0.5, 0.5)))
pc_obs <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
pc_slope <- list(prec = list(prior = "pc.prec", param = c(0.1, 0.01)))   # P(slope SD > 0.1 per 3 years) = 0.01, i.e. a 10% per-3-year drift is already extreme

fit_one <- function(dat, rhs, trend) {
  fm <- paste("y ~ 1 +", rhs, "+ f(idx, model='bym2', graph=g, scale.model=TRUE, hyper=pc)",
              "+ f(year_idx, model='iid') + f(obs_id, model='iid', hyper=pc_obs)",
              if (trend) "+ f(idx2, year_c, model='iid', hyper=pc_slope)" else "")
  inla(as.formula(fm), family = "cenpoisson", data = dat, offset = log_pop, control.family = list(cenpoisson.I = CENS),
       control.compute = list(dic = TRUE, waic = TRUE, config = FALSE))
}
pull <- function(fit, term, label, trend, dat) {
  s <- fit$summary.fixed[term, ]
  sd_slope <- if (trend) inla.emarginal(function(x) sqrt(1 / x), fit$marginals.hyperpar[["Precision for idx2"]]) else NA   # posterior mean SD of the county slopes
  data.frame(model = label, trend = trend, term = term, n_rows = nrow(dat), n_counties = n_distinct(dat$county_fips),
             RR = exp(s$mean), lo95 = exp(s[["0.025quant"]]), hi95 = exp(s[["0.975quant"]]),
             DIC = fit$dic$dic, WAIC = fit$waic$waic, slope_sd_per3yr = sd_slope, row.names = NULL)
}
rhs <- paste(c("expo_z", covs), collapse = " + ")
rhs_lead <- paste(c("expo_z", "lead_z", covs), collapse = " + ")
res <- list()
for (tr in c(FALSE, TRUE)) {
  cat(sprintf("\n== %s county-specific trends ==\n", if (tr) "WITH" else "WITHOUT"))
  f1 <- fit_one(lake, rhs, tr)
  res[[length(res) + 1]] <- pull(f1, "expo_z", "Primary", tr, lake)
  f2 <- fit_one(dl, rhs_lead, tr)
  res[[length(res) + 1]] <- pull(f2, "expo_z", "Falsification, current-year", tr, dl)
  res[[length(res) + 1]] <- pull(f2, "lead_z", "Falsification, NEXT-year", tr, dl)
}
out <- do.call(rbind, res)
write.csv(out, file.path(OUT3, "county_trends.csv"), row.names = FALSE)
cat("\n===== COUNTY-SPECIFIC TREND RESULTS (rate ratio per full-sample IQR) =====\n")
print(out, row.names = FALSE, digits = 3)
cat(sprintf("\nWrote %s/county_trends.csv\n", OUT3))
