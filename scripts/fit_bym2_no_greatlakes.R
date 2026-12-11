# ============================================================================
# fit_bym2_no_greatlakes.R -- Step 2 of the Great Lakes exclusion sensitivity analysis
#
# Refits the primary censored-Poisson BYM2 model (and the next-year falsification
# model) three ways, with the data construction copied from fit_bym2_final_v3.R:
#   1. Full lake-matched sample (baseline; should reproduce the primary result)
#   2. Excluding Great-Lakes-only counties (outputs/great_lakes_only_fips.csv, list A)
#   3. Excluding ALL near-shore counties   (outputs/great_lakes_all_nearshore_fips.csv, list B)
#
# Exposure is scaled by the IQR of the FULL sample in every fit, so the rate ratios
# are per the same IQR as the paper's primary result.
#
# Run from the project root, after scripts/find_great_lakes_only_counties.py:
#   NO_LST=1 Rscript scripts/fit_bym2_no_greatlakes.R
# (NO_LST=1 matches the reported results.)
# Writes outputs/model_final_v3_nolst/great_lakes_exclusion.csv
# ============================================================================
suppressWarnings({ library(sf); library(spdep); library(dplyr); library(INLA) })
inla.setOption(num.threads = "1:1")
NO_LST <- Sys.getenv("NO_LST", "0") == "1"
OUT3 <- if (NO_LST) "outputs/model_final_v3_nolst" else "outputs/model_final_v3"
dir.create(OUT3, showWarnings = FALSE, recursive = TRUE)
CENS <- c(1, 9)

fips_a <- read.csv("outputs/great_lakes_only_fips.csv", colClasses = "character")$fips
fips_b <- read.csv("outputs/great_lakes_all_nearshore_fips.csv", colClasses = "character")$fips
cat(sprintf("Drop list A (Great-Lakes-only): %d counties; list B (all near-shore): %d counties\n",
            length(fips_a), length(fips_b)))

# ---- data (same construction as fit_bym2_final_v3.R) ------------------------------------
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
         lake_county = as.integer(!is.na(cei)))
panel$obs_id <- seq_len(nrow(panel))
covs <- c("ww10", "sw10", "pov10", "inc10k", "age5", "blk10", "hsp10", "aian10", "rucc_f", if (!NO_LST) "lst10")

lake <- panel %>% filter(lake_county == 1, (NO_LST | !is.na(lst_day_c)), !is.na(px_share_20k), !is.na(surface_supply_fraction),
                         if_all(c(pov10, inc10k, age5, blk10, hsp10, ww10, aian10), ~ !is.na(.)), !is.na(rucc_f))
cat(sprintf("Full lake-matched analytic sample: %d rows, %d counties (the paper reports 6,675 county-years, 1,015 counties for the reported run)\n",
            nrow(lake), n_distinct(lake$county_fips)))

pc <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)), phi = list(prior = "pc", param = c(0.5, 0.5)))
pc_obs <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
fit_one <- function(dat, rhs) {
  fm <- as.formula(paste("y ~ 1 +", rhs, "+ f(idx, model='bym2', graph=g, scale.model=TRUE, hyper=pc)",
                         "+ f(year_idx, model='iid') + f(obs_id, model='iid', hyper=pc_obs)"))
  inla(fm, family = "cenpoisson", data = dat, offset = log_pop, control.family = list(cenpoisson.I = CENS),
       control.compute = list(dic = TRUE, waic = FALSE, config = FALSE))
}
pull <- function(fit, term, label, dat) {
  s <- fit$summary.fixed[term, ]
  data.frame(model = label, term = term, n_rows = nrow(dat), n_counties = n_distinct(dat$county_fips),
             RR = exp(s$mean), lo95 = exp(s[["0.025quant"]]), hi95 = exp(s[["0.975quant"]]), row.names = NULL)
}

# scale by the FULL-sample IQR so every RR is "per the paper's IQR"
iqr_full <- IQR(lake$px_share_20k)
iqr_lead_full <- IQR(lake$px_lead1[!is.na(lake$px_lead1)])
scale_expo <- function(d) { d$expo_z <- (d$px_share_20k - mean(d$px_share_20k)) / iqr_full; d }
scale_lead <- function(d) { d <- d %>% filter(!is.na(px_lead1))
  d$expo_z <- (d$px_share_20k - mean(d$px_share_20k)) / iqr_full
  d$lead_z <- (d$px_lead1 - mean(d$px_lead1)) / iqr_lead_full; d }
rhs <- paste(c("expo_z", covs), collapse = " + ")
rhs_lead <- paste(c("expo_z", "lead_z", covs), collapse = " + ")

samples <- list(
  "Full sample"                                = lake,
  "Excluding Great-Lakes-only counties (A)"    = lake %>% filter(!(county_fips %in% fips_a)),
  "Excluding all near-shore counties (B)"      = lake %>% filter(!(county_fips %in% fips_b)))

res <- list()
for (nm in names(samples)) {
  d <- samples[[nm]]
  d$rucc_f <- droplevels(d$rucc_f)
  cat(sprintf("\n== %s: %d rows, %d counties (%d counties removed)\n", nm, nrow(d), n_distinct(d$county_fips),
              n_distinct(lake$county_fips) - n_distinct(d$county_fips)))
  d <- scale_expo(d)
  f1 <- fit_one(d, rhs)
  res[[length(res) + 1]] <- pull(f1, "expo_z", paste("Primary:", nm), d)
  dl <- scale_lead(d)
  f2 <- fit_one(dl, rhs_lead)
  res[[length(res) + 1]] <- pull(f2, "expo_z", paste("Falsification, current-year:", nm), dl)
  res[[length(res) + 1]] <- pull(f2, "lead_z", paste("Falsification, NEXT-year:", nm), dl)
}

out <- do.call(rbind, res)
write.csv(out, file.path(OUT3, "great_lakes_exclusion.csv"), row.names = FALSE)
cat("\n===== GREAT LAKES EXCLUSION RESULTS (rate ratio per full-sample IQR) =====\n")
print(out, row.names = FALSE, digits = 3)
cat(sprintf("\nWrote %s/great_lakes_exclusion.csv\n", OUT3))
