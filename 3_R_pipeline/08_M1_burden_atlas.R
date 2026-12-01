###############################################################################
# 08_M1_burden_atlas.R - Module M1: burden by study group + database agreement
#  * regional ASRs are rebuilt from country age-specific counts (Segi world standard), so every
#    group is defined identically; validated against each country's published GLOBOCAN ASR
#  * 95% uncertainty intervals by Monte Carlo (1,000 draws) from GLOBOCAN and WHO intervals
#  * GLOBOCAN 2024 vs GBD 2023 agreement (all-ages counts)
###############################################################################
source("3_R_pipeline/_config.R"); source("3_R_pipeline/_functions.R")
NDRAW <- 1000
p  <- fread(file.path(PROC, "country_panel_latest.csv"))
gs <- fread(file.path(PROC, "globocan2024_breast_female_agespecific.csv"))[is_country == TRUE]
cty <- p[!is.na(incidence_total), iso3]
mat <- function(meas, var) { x <- dcast(gs[measure == meas & iso3 %in% cty], iso3 ~ age_index, value.var = var)
  m <- as.matrix(x[, -1]); rownames(m) <- x$iso3; m[cty, as.character(0:17)] }
INC <- mat("incidence", "total"); MOR <- mat("mortality", "total"); POP <- mat("incidence", "total_pop")
setkey(p, iso3); P <- p[cty]

## validation of the age-standardisation against published country ASRs
chk <- data.table(iso3 = cty, asir_pub = P$incidence_asr, asir_re = apply(INC / POP, 1, function(r) sum(1e5 * r * SEGI) / sum(SEGI)),
                  asmr_pub = P$mortality_asr, asmr_re = apply(MOR / POP, 1, function(r) sum(1e5 * r * SEGI) / sum(SEGI)))
log_msg("ASR re-computation vs GLOBOCAN: max |diff| incidence", round(chk[, max(abs(asir_re - asir_pub))], 3),
        "| mortality", round(chk[, max(abs(asmr_re - asmr_pub))], 3), "(published ASRs are rounded to 2 decimals)")
write_tab(chk, "check_asr_recomputation.csv", LOG)

## draws
SI <- draw_count_scale(P$incidence_total, P$incidence_ui_low, P$incidence_ui_high, NDRAW, SEED)
SM <- draw_count_scale(P$mortality_total, P$mortality_ui_low, P$mortality_ui_high, NDRAW, SEED + 1)
has_ns <- !is.na(P$ns)
SN <- matrix(NA_real_, length(cty), NDRAW); SN[has_ns, ] <- draw_survival(P$ns[has_ns], P$ns_lo[has_ns], P$ns_hi[has_ns], NDRAW, SEED + 2)
rownames(SI) <- rownames(SM) <- rownames(SN) <- cty
saveRDS(list(SI = SI, SM = SM, SN = SN, INC = INC, MOR = MOR, POP = POP, cty = cty), file.path(PROC, "mc_draws.rds"))

## study groups (main + sensitivity definitions)
grp <- function(expr) P[eval(substitute(expr)), iso3]
G <- list(
  "Eastern Asia" = grp(study_group == "Eastern Asia"), "South-eastern Asia" = grp(study_group == "South-eastern Asia"),
  "Southern Asia" = grp(study_group == "Southern Asia"), "Western Asia" = grp(study_group == "Western Asia"),
  "Central Asia" = grp(study_group == "Central Asia"), "Asia" = grp(study_block == "Asia"),
  "Europe" = grp(study_group == "Europe"), "Northern Africa" = grp(study_group == "Northern Africa"),
  "Sub-Saharan Africa" = grp(study_group == "Sub-Saharan Africa"), "Africa" = grp(study_block == "Africa"),
  "USA" = "USA", "Australia" = "AUS", "World (186 countries)" = cty,
  "Northern America (sens.)" = c("USA", "CAN"), "Australia/New Zealand (sens.)" = c("AUS", "NZL"),
  "Western Asia excl. TUR/CYP/ISR (sens.)" = grp(study_group == "Western Asia" & !switch_to_europe_sensitivity),
  "Europe incl. TUR/CYP/ISR (sens.)" = grp(study_group == "Europe" | switch_to_europe_sensitivity))
for (f in FOCUS_ASIA) G[[f]] <- f
## extended comparators (added after the guideline, at the user's request): Canada and New Zealand as
## single countries, and the 10 African countries with the most new cases in GLOBOCAN 2024 (rule-based)
FOCUS_AFRICA <- P[study_block == "Africa"][order(-incidence_total)][1:10, iso3]
saveRDS(FOCUS_AFRICA, file.path(PROC, "focus_africa.rds"))
log_msg("African focus countries (most new cases, GLOBOCAN 2024):", paste(FOCUS_AFRICA, collapse = " "))
G[["Canada"]] <- "CAN"; G[["New Zealand"]] <- "NZL"
for (f in FOCUS_AFRICA) G[[f]] <- f
saveRDS(G, file.path(PROC, "study_groups.rds"))

summarise_group <- function(name, ids, hq_only = FALSE) {
  if (hq_only) ids <- intersect(ids, P[hq_mortality == TRUE, iso3])
  if (!length(ids)) return(NULL)
  i <- match(ids, cty)
  inc <- colSums(INC[i, , drop = FALSE]); mor <- colSums(MOR[i, , drop = FALSE]); pop <- colSums(POP[i, , drop = FALSE])
  incd <- t(SI[i, , drop = FALSE]) %*% INC[i, , drop = FALSE]; mord <- t(SM[i, , drop = FALSE]) %*% MOR[i, , drop = FALSE]
  asir <- asr_from(incd, pop); asmr <- asr_from(mord, pop); mir <- asmr / asir
  wts <- P$incidence_total[i]; k <- has_ns[i]
  nsd <- if (any(k)) colSums(SN[i[k], , drop = FALSE] * wts[k]) / sum(wts[k]) else rep(NA_real_, NDRAW)
  data.table(group = name, hq_mortality_only = hq_only, n_countries = length(ids),
             n_observed_survival = sum(P$ns_observed_registry[i], na.rm = TRUE), n_hq_mortality = sum(P$hq_mortality[i]),
             cases = sum(inc), deaths = sum(mor), female_pop = sum(pop),
             asir = asr_from(inc, pop), asir_lo = q025(asir), asir_hi = q975(asir),
             asmr = asr_from(mor, pop), asmr_lo = q025(asmr), asmr_hi = q975(asmr),
             mir = asr_from(mor, pop) / asr_from(inc, pop), mir_lo = q025(mir), mir_hi = q975(mir),
             cumrisk74_inc = cumrisk74(inc, pop), cumrisk74_mort = cumrisk74(mor, pop),
             share_cases_u40 = 100 * sum(inc[1:8]) / sum(inc), share_cases_u50 = 100 * sum(inc[1:10]) / sum(inc),
             share_deaths_u50 = 100 * sum(mor[1:10]) / sum(mor),
             prev5y_per100k = 1e5 * sum(P$prevalence_5y_total[i]) / sum(pop),
             ns_case_weighted = if (any(k)) sum(P$ns[i][k] * wts[k]) / sum(wts[k]) else NA_real_,
             ns_lo = q025(nsd), ns_hi = q975(nsd), ns_countries = sum(k))
}
tab <- rbindlist(c(lapply(names(G), function(g) summarise_group(g, G[[g]])),
                   lapply(names(G), function(g) summarise_group(g, G[[g]], hq_only = TRUE))))
tab[nchar(group) == 3, group := paste0(group, " (", P$country[match(group, P$iso3)], ")")]
write_tab(tab, "T_M1_burden_by_group.csv")
print(tab[hq_mortality_only == FALSE & !grepl("sens|\\(", group) | group %in% c("World (186 countries)"),
          .(group, n_countries, cases, deaths, asir = round(asir, 1), asmr = round(asmr, 1), mir = round(mir, 3),
            ns = round(ns_case_weighted, 1), u50 = round(share_cases_u50, 1))])

## GLOBOCAN 2024 vs GBD 2023 (all-ages counts; note the one-year difference)
ag <- p[!is.na(incidence_total) & !is.na(gbd2023_cases), .(iso3, country, study_group, study_block,
        globocan_cases = incidence_total, gbd_cases = gbd2023_cases, globocan_deaths = mortality_total, gbd_deaths = gbd2023_deaths, method_incidence, method_mortality)]
ag[, `:=`(ratio_cases = gbd_cases / globocan_cases, ratio_deaths = gbd_deaths / globocan_deaths)]
ccc <- function(x, y) { x <- log(x); y <- log(y); 2 * cov(x, y) / (var(x) + var(y) + (mean(x) - mean(y))^2) }
agsum <- rbind(ag[, .(group = "All countries", n = .N, ccc_log_cases = ccc(globocan_cases, gbd_cases), ccc_log_deaths = ccc(globocan_deaths, gbd_deaths),
                     median_ratio_cases = median(ratio_cases), median_ratio_deaths = median(ratio_deaths),
                     n_cases_outside_0.67_1.5 = sum(ratio_cases < 0.67 | ratio_cases > 1.5), n_deaths_outside_0.67_1.5 = sum(ratio_deaths < 0.67 | ratio_deaths > 1.5))],
               ag[, .(n = .N, ccc_log_cases = ccc(globocan_cases, gbd_cases), ccc_log_deaths = ccc(globocan_deaths, gbd_deaths),
                     median_ratio_cases = median(ratio_cases), median_ratio_deaths = median(ratio_deaths),
                     n_cases_outside_0.67_1.5 = sum(ratio_cases < 0.67 | ratio_cases > 1.5), n_deaths_outside_0.67_1.5 = sum(ratio_deaths < 0.67 | ratio_deaths > 1.5)), by = .(group = study_group)])
write_tab(ag, "M1_globocan_vs_gbd_by_country.csv")
write_tab(agsum, "T_M1_globocan_vs_gbd_agreement.csv")
print(agsum[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)])
