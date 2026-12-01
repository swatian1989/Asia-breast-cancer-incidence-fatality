###############################################################################
# 10_M3_avoidable_deaths.R - Module M3: survival benchmarks and avoidable deaths
# For women diagnosed in 2024 (GLOBOCAN), excess deaths within 5 years that would be avoided if each
# country's 5-year net survival (WHO 2017-2021) reached a benchmark:
#   avoidable_c = cases_c x max(0, S_benchmark - S_c) / 100
# Benchmarks (prespecified in the guideline, section 9/M3):
#   best-in-Asia = mean survival of the 3 Asian countries with the highest WHO estimate among those
#                  with an observed registry estimate (chosen from the data, not in advance)
#   Europe median, USA, Australia
# Expected excess deaths = cases_c x (100 - S_c) / 100 (context). 95% UIs from 1,000 draws of cases
# (GLOBOCAN UI) and survival (WHO UI). Limitation: age-standardised survival is applied to all cases.
###############################################################################
source("3_R_pipeline/_config.R"); source("3_R_pipeline/_functions.R")
mc <- readRDS(file.path(PROC, "mc_draws.rds")); G <- readRDS(file.path(PROC, "study_groups.rds"))
p <- fread(file.path(PROC, "country_panel_latest.csv")); setkey(p, iso3); P <- p[mc$cty]
cty <- mc$cty; ok <- !is.na(P$ns)
cases_d <- P$incidence_total * mc$SI                         # countries x draws

asia_obs <- P[study_block == "Asia" & ns_observed_registry == TRUE][order(-ns)]
best3 <- asia_obs$iso3[1:3]
log_msg("best-in-Asia benchmark countries:", paste(sprintf("%s (%.1f%%)", asia_obs$country[1:3], asia_obs$ns[1:3]), collapse = ", "))
## sensitivity: Türkiye, Cyprus and Israel (M49 Western Asia; WHO European Region) not eligible as Asian benchmarks
asia_obs2 <- asia_obs[!iso3 %in% SWITCH_TO_EUROPE]
best3b <- asia_obs2$iso3[1:3]
log_msg("best-in-Asia benchmark, sensitivity without TUR/CYP/ISR:", paste(sprintf("%s (%.1f%%)", asia_obs2$country[1:3], asia_obs2$ns[1:3]), collapse = ", "))
eur <- intersect(G[["Europe"]], cty[ok])
bench_d <- list(
  "Best-in-Asia" = colMeans(mc$SN[match(best3, cty), , drop = FALSE]),
  "Best-in-Asia excl. TUR/CYP/ISR (sens.)" = colMeans(mc$SN[match(best3b, cty), , drop = FALSE]),
  "Europe (median)" = apply(mc$SN[match(eur, cty), , drop = FALSE], 2, median),
  "USA" = mc$SN[match("USA", cty), ], "Australia" = mc$SN[match("AUS", cty), ])
bench_pt <- c("Best-in-Asia" = mean(P$ns[match(best3, cty)]), "Best-in-Asia excl. TUR/CYP/ISR (sens.)" = mean(P$ns[match(best3b, cty)]),
              "Europe (median)" = median(P$ns[match(eur, cty)]), "USA" = P$ns[match("USA", cty)], "Australia" = P$ns[match("AUS", cty)])
write_tab(data.table(benchmark = names(bench_pt), survival = bench_pt,
                     lo = sapply(bench_d, q025), hi = sapply(bench_d, q975),
                     countries = c(paste(best3, collapse = ","), paste(best3b, collapse = ","), paste(length(eur), "European countries"), "USA", "AUS")),
          "T_M3_benchmarks.csv")

## country level
expd <- cases_d * (100 - mc$SN) / 100
cl <- rbindlist(lapply(names(bench_d), function(b) {
  avd <- cases_d * pmax(0, matrix(bench_d[[b]], nrow(cases_d), ncol(cases_d), byrow = TRUE) - mc$SN) / 100
  data.table(iso3 = cty, benchmark = b, avoidable = P$incidence_total * pmax(0, bench_pt[[b]] - P$ns) / 100, d = split(avd, row(avd)))
}))
## group sums with UIs (draws summed within group, then quantiles)
units <- c("Eastern Asia", "South-eastern Asia", "Southern Asia", "Western Asia", "Central Asia", "Asia",
           "Europe", "Northern Africa", "Sub-Saharan Africa", "Africa", "Canada", "New Zealand", "World (186 countries)", FOCUS_ASIA,
           readRDS(file.path(PROC, "focus_africa.rds")))
rows <- list()
for (u in units) {
  i <- which(cty %in% G[[u]] & ok); if (!length(i)) next
  exp_sum <- colSums(expd[i, , drop = FALSE])
  for (b in names(bench_d)) {
    avd <- cases_d[i, , drop = FALSE] * pmax(0, matrix(bench_d[[b]], length(i), ncol(cases_d), byrow = TRUE) - mc$SN[i, , drop = FALSE]) / 100
    s <- colSums(avd)
    pt_av <- sum(P$incidence_total[i] * pmax(0, bench_pt[[b]] - P$ns[i]) / 100)
    pt_ex <- sum(P$incidence_total[i] * (100 - P$ns[i]) / 100)
    rows[[length(rows) + 1]] <- data.table(unit = u, benchmark = b, n_countries = length(i), cases_2024 = sum(P$incidence_total[i]),
      expected_excess_deaths_5y = pt_ex, expected_lo = q025(exp_sum), expected_hi = q975(exp_sum),
      avoidable_deaths_5y = pt_av, avoidable_lo = q025(s), avoidable_hi = q975(s),
      pct_of_expected = 100 * pt_av / pt_ex, pct_lo = q025(100 * s / exp_sum), pct_hi = q975(100 * s / exp_sum))
  }
}
res <- rbindlist(rows)
res[nchar(unit) == 3, unit := paste0(unit, " (", P$country[match(unit, P$iso3)], ")")]
write_tab(res, "T_M3_avoidable_deaths.csv")
write_tab(cl[, .(iso3, benchmark, avoidable)], "M3_avoidable_deaths_by_country.csv")
asia_share <- res[unit == "Asia", .(benchmark, asia = avoidable_deaths_5y)][res[unit == "World (186 countries)", .(benchmark, world = avoidable_deaths_5y)], on = "benchmark"]
asia_share[, asia_pct_of_world := 100 * asia / world]; print(asia_share)
print(res[!grepl("\\(", unit), .(unit, benchmark, cases = round(cases_2024), expected = round(expected_excess_deaths_5y),
         avoidable = sprintf("%s (%s-%s)", format(round(avoidable_deaths_5y), big.mark = ","), format(round(avoidable_lo), big.mark = ","), format(round(avoidable_hi), big.mark = ",")),
         pct = sprintf("%.0f%%", pct_of_expected))], nrows = 100)
