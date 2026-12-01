###############################################################################
# 12_M4_early_onset.R - Module M4: early-onset breast cancer
#  (a) GLOBOCAN 2024: truncated age-standardised incidence/mortality, ages 20-49 vs 50+
#      (Segi weights within each age band; removes the effect of younger populations)
#  (b) IARC CI5plus (observed registry data): annual percentage change (APC) in incidence at
#      ages 20-49 and 50-74, last 20 registry years per country; Poisson model with registry and
#      age-group terms, offset log person-years: cases ~ year + registry + age, quasi-Poisson SEs
###############################################################################
source("3_R_pipeline/_config.R"); source("3_R_pipeline/_functions.R")
suppressPackageStartupMessages(library(countrycode))
mc <- readRDS(file.path(PROC, "mc_draws.rds")); G <- readRDS(file.path(PROC, "study_groups.rds"))
p <- fread(file.path(PROC, "country_panel_latest.csv")); setkey(p, iso3); P <- p[mc$cty]; cty <- mc$cty
young <- 5:10; old <- 11:18                                        # columns: 20-24..45-49 ; 50-54..85+
tasr <- function(cnt, pop, cols) sum(1e5 * cnt[cols] / pop[cols] * SEGI[cols]) / sum(SEGI[cols])
units <- c("Eastern Asia", "South-eastern Asia", "Southern Asia", "Western Asia", "Central Asia", "Asia", "Europe",
           "Northern Africa", "Sub-Saharan Africa", "Africa", "USA", "Canada", "Australia", "New Zealand", "World (186 countries)", FOCUS_ASIA,
           readRDS(file.path(PROC, "focus_africa.rds")))
ab <- rbindlist(lapply(units, function(u) {
  i <- match(G[[u]], cty)
  inc <- colSums(mc$INC[i, , drop = FALSE]); mor <- colSums(mc$MOR[i, , drop = FALSE]); pop <- colSums(mc$POP[i, , drop = FALSE])
  data.table(unit = u, asir_20_49 = tasr(inc, pop, young), asir_50plus = tasr(inc, pop, old),
             asmr_20_49 = tasr(mor, pop, young), asmr_50plus = tasr(mor, pop, old),
             cases_20_49 = sum(inc[young]), share_cases_u50_crude = 100 * sum(inc[1:10]) / sum(inc))
}))
ab[, `:=`(young_to_old_incidence_ratio = asir_20_49 / asir_50plus, mir_20_49 = asmr_20_49 / asir_20_49, mir_50plus = asmr_50plus / asir_50plus)]
ab[nchar(unit) == 3, unit := paste0(unit, " (", P$country[match(unit, P$iso3)], ")")]
write_tab(ab, "T_M4_early_onset_globocan2024.csv")
print(ab[, .(unit, asir_20_49 = round(asir_20_49, 1), asir_50plus = round(asir_50plus, 1), ratio = round(young_to_old_incidence_ratio, 3),
             mir_20_49 = round(mir_20_49, 2), mir_50plus = round(mir_50plus, 2), crude_share_u50 = round(share_cases_u50_crude, 1))])

## CI5plus observed trends
d  <- fread(file.path(RAW, "ci5plus", "unzipped", "data.csv"))[cancer_code == 15 & sex == 2 & age %in% 5:15]   # 20-24 .. 70-74
id <- fread(file.path(RAW, "ci5plus", "unzipped", "id_dict.csv"))
d <- merge(d, id[, .(id_code, id_label, country_code)], by = "id_code")
d[, iso3 := countrycode(country_code, "iso3n", "iso3c", warn = FALSE)]
d[, band := fifelse(age <= 10, "20-49", "50-74")]
fr <- fread(file.path(PROC, "country_frame_and_source_coverage.csv"))[, .(iso3, study_group, study_block)]
d <- merge(d, fr, by = "iso3")
apc <- rbindlist(lapply(split(d, by = c("iso3", "band")), function(x) {
  last <- max(x$year); x <- x[year > last - 20 & py > 0]
  if (uniqueN(x$year) < 10) return(NULL)
  fml <- if (uniqueN(x$id_code) > 1) cases ~ year + factor(id_code) + factor(age) + offset(log(py)) else cases ~ year + factor(age) + offset(log(py))
  f <- glm(fml, family = quasipoisson(), data = x)
  b <- coef(summary(f))["year", ]
  data.table(iso3 = x$iso3[1], study_group = x$study_group[1], study_block = x$study_block[1], band = x$band[1],
             first_year = min(x$year), last_year = last, registries = uniqueN(x$id_code), cases = sum(x$cases),
             apc = 100 * (exp(b[1]) - 1), apc_lo = 100 * (exp(b[1] - 1.96 * b[2]) - 1), apc_hi = 100 * (exp(b[1] + 1.96 * b[2]) - 1))
}))
apc[, country := cname(iso3)]
w <- dcast(apc, iso3 + country + study_group + study_block ~ band, value.var = c("apc", "apc_lo", "apc_hi", "first_year", "last_year", "registries"))
w[, young_minus_old_apc := `apc_20-49` - `apc_50-74`]
setorder(w, study_block, -`apc_20-49`)
write_tab(apc, "M4_ci5plus_apc_long.csv"); write_tab(w, "T_M4_ci5plus_apc_by_country.csv")
print(w[, .(country, study_group, years = paste0(`first_year_20-49`, "-", `last_year_20-49`), reg = `registries_20-49`,
            apc_20_49 = sprintf("%.2f (%.2f to %.2f)", `apc_20-49`, `apc_lo_20-49`, `apc_hi_20-49`),
            apc_50_74 = sprintf("%.2f (%.2f to %.2f)", `apc_50-74`, `apc_lo_50-74`, `apc_hi_50-74`))], nrows = 60)
