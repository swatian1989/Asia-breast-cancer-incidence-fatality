###############################################################################
# 19_build_manuscript.R - builds the Word manuscript and the supplementary appendix
#  * text sources: 5_Manuscript/source/manuscript_src.md and 6_Supplementary/source/appendix_src.md
#  * every number in the text is an inline R expression {{r: ...}} evaluated against the result tables,
#    so the documents cannot drift from the analysis
#  * citations [@key] are numbered in order of first appearance and must exist in
#    5_Manuscript/source/reference_keys.csv (built from PubMed/Crossref records by step 17)
#  * tables {{TABLE:id}} are built here from the result tables; figures {{FIG:id}} embed the 300-dpi PNG
#    with the legend written by step 16
# Outputs: 5_Manuscript/Manuscript_Asia_breast_cancer.docx (+ .md), 6_Supplementary/Supplementary_Appendix.docx
###############################################################################
source("3_R_pipeline/_config.R"); source("3_R_pipeline/_functions.R")
suppressPackageStartupMessages({ library(officer); library(flextable) })
MAN <- "5_Manuscript"; SUP <- "6_Supplementary"; SRC <- file.path(MAN, "source")
dir.create(file.path(SUP, "source"), recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------------------------------
## 1. Result tables and accessors
## ---------------------------------------------------------------------------------------------------
pnl <- fread(file.path(PROC, "country_panel_latest.csv")); cbk <- fread(file.path(PROC, "country_panel_codebook.csv"))
m1 <- fread(file.path(TAB, "T_M1_burden_by_group.csv")); m2 <- fread(file.path(TAB, "T_M2_decomposition.csv"))
dg <- fread(file.path(TAB, "M2_dasgupta_by_age_main.csv")); mvs <- fread(file.path(TAB, "T_M2_mir_vs_survival_agreement.csv"))
m3 <- fread(file.path(TAB, "T_M3_avoidable_deaths.csv")); bm <- fread(file.path(TAB, "T_M3_benchmarks.csv"))
m4 <- fread(file.path(TAB, "T_M4_early_onset_globocan2024.csv")); ap <- fread(file.path(TAB, "T_M4_ci5plus_apc_by_country.csv"))
pf <- fread(file.path(TAB, "T_M6_model_performance.csv")); fi <- fread(file.path(TAB, "T_M6_feature_importance.csv"))
rs <- fread(file.path(TAB, "T_M6_survival_vs_spending_residuals.csv")); mis <- fread(file.path(TAB, "M6_feature_missingness.csv"))
cl <- fread(file.path(TAB, "T_M7_cluster_profiles.csv")); cm <- fread(file.path(TAB, "M7_cluster_membership.csv"))
sil <- fread(file.path(TAB, "M7_silhouette_by_k.csv")); pv <- fread(file.path(TAB, "M7_pca_variance.csv"))
agr <- fread(file.path(TAB, "T_M1_globocan_vs_gbd_agreement.csv")); cov <- fread(file.path(TAB, "T_coverage_by_study_group.csv"))
tot <- fread(file.path(LOG, "check_globocan2024_totals.csv")); asr_chk <- fread(file.path(LOG, "check_asr_recomputation.csv"))
man <- fread(file.path(RAW, "download_manifest.csv")); refs <- fread(file.path(SRC, "reference_keys.csv"), colClasses = "character", encoding = "UTF-8")
FA <- readRDS(file.path(PROC, "focus_africa.rds"))
ci5n <- nrow(fread(file.path(PROC, "ci5plus_breast_registry_coverage.csv")))
log13 <- readLines(file.path(LOG, "13_M7_clusters.log"))

lab_of <- function(x, labs) { if (x %in% labs) return(x); h <- labs[startsWith(labs, paste0(x, " ("))]; if (length(h) != 1) stop("no unique row for ", x); h }
G  <- function(g, col, hq = FALSE) { d <- m1[hq_mortality_only == hq]; d[group == lab_of(g, d$group)][[col]] }
BV <- c(asia = "Best-in-Asia", asia2 = "Best-in-Asia excl. TUR/CYP/ISR (sens.)", eur = "Europe (median)", usa = "USA", aus = "Australia")
D  <- function(u, cc, col, v = NULL) {
  v <- v %||% (if (cc %in% c("Canada", "New Zealand")) "extended_comparators" else if (u %in% c("Africa", "Northern Africa", "Sub-Saharan Africa", FA)) "africa" else "main")
  d <- m2[variant == v]; r <- d[unit == lab_of(u, unique(d$unit)) & comparator == cc]; if (nrow(r) != 1) stop("D: ", u, " vs ", cc, " (", v, ")"); r[[col]] }
A  <- function(u, b, col = "avoidable_deaths_5y") { r <- m3[unit == lab_of(u, unique(m3$unit)) & benchmark == BV[[b]]]; if (nrow(r) != 1) stop("A: ", u, b); r[[col]] }
E  <- function(u, col) m4[unit == lab_of(u, m4$unit)][[col]]
AP <- function(iso, band = "20-49", col = "apc") ap[iso3 == iso][[paste0(col, "_", band)]]
PF <- function(o, s, m, col = "r2_mean") pf[outcome == o & startsWith(set, s) & model == m][[col]]
FI <- function(o, s, r, col = "label") fi[outcome == o & startsWith(set, s) & shap_rank == r][[col]]
BM <- function(b, col = "survival") bm[benchmark == BV[[b]]][[col]]
CL <- function(a, col) cl[archetype == a][[col]]
RS <- function(nm) rs[country == nm, residual]
`%||%` <- function(a, b) if (is.null(a)) b else a

## formatting
f0 <- function(x) formatC(round(x), format = "d", big.mark = ",")
mns <- function(z) sub("^-", "\u2212", z)                                  # typographic minus sign
f1 <- function(x) mns(formatC(x, format = "f", digits = 1)); f2 <- function(x) mns(formatC(x, format = "f", digits = 2)); f3 <- function(x) mns(formatC(x, format = "f", digits = 3))
pc <- function(x, d = 0) paste0(formatC(x, format = "f", digits = d), "%")
rng <- function(lo, hi, f) paste0(f(lo), "\u2013", f(hi))
ui  <- function(est, lo, hi, f = f2) paste0(f(est), " (", rng(lo, hi, f), ")")
uiG <- function(g, m, f = f1, hq = FALSE) ui(G(g, m, hq), G(g, paste0(m, "_lo"), hq), G(g, paste0(m, "_hi"), hq), f)
uiD <- function(u, cc, m, v = NULL, f = f2) ui(D(u, cc, paste0(m, "_ratio"), v), D(u, cc, paste0(m, "_ratio_lo"), v), D(u, cc, paste0(m, "_ratio_hi"), v), f)
uiNS <- function(u, cc, v = NULL) ui(D(u, cc, "fatality_ratio_ns", v), D(u, cc, "fatality_ratio_ns_lo", v), D(u, cc, "fatality_ratio_ns_hi", v))
uiA <- function(u, b) ui(A(u, b), A(u, b, "avoidable_lo"), A(u, b, "avoidable_hi"), f0)
uiAP <- function(iso, band = "20-49") paste0(f2(AP(iso, band)), "% (95% CI ", rng(AP(iso, band, "apc_lo"), AP(iso, band, "apc_hi"), f2), ")")
r2s <- function(o, s, m) paste0(f2(PF(o, s, m)), " (SD ", f2(PF(o, s, m, "r2_sd")), ")")
lc1 <- function(x) paste0(tolower(substr(x, 1, 1)), substr(x, 2, nchar(x)))
dgshare <- function(cc, ages = 8:13) { x <- dg[unit == "Asia" & comparator == cc]; 100 * sum(x$fat_effect[x$age_index %in% ages]) / sum(x$fat_effect) }
cname1 <- function(iso) pnl[iso3 == iso, country]
list_and <- function(x) if (length(x) <= 1) x else paste0(paste(x[-length(x)], collapse = ", "), " and ", x[length(x)])

## frequently used counts
N <- list(glob = pnl[!is.na(incidence_asr), .N], ns = pnl[!is.na(ns), .N], obs = pnl[ns_observed_registry == TRUE, .N],
          hq = pnl[hq_mortality == TRUE, .N], files = nrow(man), mb = round(sum(man$bytes) / 1e6),
          asia_obs = pnl[study_block == "Asia" & ns_observed_registry == TRUE, .N], asia_hq = pnl[study_block == "Asia" & hq_mortality == TRUE, .N],
          world_cases = tot[measure == "incidence", sum_countries], world_deaths = tot[measure == "mortality", sum_countries],
          world_row_cases = tot[measure == "incidence", world_row], asr_maxdiff = max(abs(c(asr_chk$asir_re - asr_chk$asir_pub, asr_chk$asmr_re - asr_chk$asmr_pub))),
          dg_res = max(abs(m2$dg_residual)), agree = m2[variant == "main", sum(mir_and_ns_agree, na.rm = TRUE)], agree_n = m2[variant == "main", .N],
          pcs = as.integer(sub(".*PCs kept: ([0-9]+).*", "\\1", grep("PCs kept", log13, value = TRUE))),
          ward = as.numeric(sub(".*agreement \\(best label match\\): ([0-9.]+).*", "\\1", grep("Ward agreement", log13, value = TRUE))),
          k = sil[which.max(mean_silhouette), k], silk = sil[which.max(mean_silhouette), mean_silhouette], n_cl = sum(cl$n), ci5 = ci5n,
          n_imp_cells = as.integer(sub(".*filled by PMM: ([0-9]+).*", "\\1", grep("filled by PMM", log13, value = TRUE))))
asia_obs_names <- pnl[study_block == "Asia" & ns_observed_registry == TRUE][order(-ns), country]
hq_asia_groups <- pnl[study_block == "Asia" & hq_mortality == TRUE, .N, by = study_group]

## ---------------------------------------------------------------------------------------------------
## 2. Tables (data frames; captions and footnotes live with them)
## ---------------------------------------------------------------------------------------------------
cnt <- function(v) { x <- cbk[variable %in% v, n_nonmissing]; if (min(x) == max(x)) as.character(x[1]) else paste0(min(x), "\u2013", max(x)) }
TABS <- list()
TABS$T1 <- list(caption = "Table 1. Databases and indicators (latest releases; all downloaded through public interfaces)",
  df = data.table(
    Source = c("GLOBOCAN 2024 (IARC Global Cancer Observatory)", "WHO Global Breast Cancer Initiative survival estimates", "WHO Global Health Observatory",
               "World Bank World Development Indicators", "UN World Population Prospects 2024", "UNDP Human Development Report 2026",
               "NCD Risk Factor Collaboration (NCD-RisC)", "IARC Cancer Incidence in Five Continents (CI5plus)", "GBD 2023 (IHME Results Tool)", "UNICEF data warehouse"),
    `Release / period` = c("2024 estimates, version 1.1", "Women diagnosed 2017-2021 (published 2026)", "Latest year 2015-2024 (tobacco: 2022)",
                           "Latest year 2015-2025", "2023 (estimates)", "2025", "Obesity 2024; diabetes 2022", "Registry years 1998-2017 (2024 v1.1)", "2023", "Surveys 2010-2025"),
    `Indicators used` = c("New cases, deaths and female population in 18 age groups, with 95% UIs; data-quality method codes",
                          "Age-standardised 5-year net survival with 95% UI; flag for an observed population-based registry estimate",
                          "UHC service coverage index and NCD sub-index; radiotherapy units; doctors and nurses; national breast screening programme; public cancer centres, pathology and radiotherapy; alcohol; insufficient activity (women); tobacco use (women)",
                          "GDP per capita (PPP); health expenditure per capita (PPP); out-of-pocket share; urban population; female labour-force participation",
                          "Total fertility rate; mean age at childbearing", "Human Development Index; Gender Inequality Index; mean years of schooling (women)",
                          "Age-standardised prevalence of obesity and diabetes, women", "Registry incidence by 5-year age group (women)", "All-ages new cases and deaths (agreement check)",
                          "Breastfeeding indicators (coverage audit only; too sparse in high-income countries to model)"),
    Countries = c(as.character(N$glob), paste0(N$ns, " (", N$obs, " observed)"), cnt(c("uhc_index", "radiotherapy_per_m", "doctors_per_10k", "alcohol_litres", "inactivity_women", "tobacco_women")),
                  cnt(c("gdp_pc_ppp", "health_exp_pc_ppp", "oop_share", "urban_pct", "female_lfp")), cnt(c("tfr_2023", "mac_2023")),
                  cnt(c("hdi", "gii", "school_years_women")), cnt(c("obesity_women", "diabetes_women")), as.character(N$ci5),
                  as.character(agr[group == "All countries", n]), cnt(c("bf_continued_20_23m"))),
    Modules = c("M1-M4, M7", "M1-M3, M6, M7", "M6, M7", "M6, M7", "M6, M7", "M6, M7", "M6, M7", "M4", "M1", "-")),
  note = "UI, uncertainty interval; UHC, universal health coverage; NCD, non-communicable disease; PPP, purchasing power parity. Countries: number of countries with data in the country panel (range across indicators). Modules: M1 burden, M2 decomposition, M3 avoidable deaths, M4 early onset, M6 determinants, M7 archetypes. Full source list with access dates and checksums: supplementary table S1.",
  widths = c(1.5, 1.3, 2.6, 0.8, 0.8))

grp_rows <- c("Eastern Asia", "South-eastern Asia", "Southern Asia", "Western Asia", "Central Asia", "Asia", "Europe", "Northern Africa", "Sub-Saharan Africa",
              "Africa", "USA", "Canada", "Australia", "New Zealand", "World (186 countries)")
TABS$T2 <- list(caption = "Table 2. Female breast cancer burden and survival by study group, 2024",
  df = rbindlist(lapply(grp_rows, function(g) data.table(`Study group` = sub(" \\(186 countries\\)", "", g), Countries = G(g, "n_countries"),
    `New cases` = f0(G(g, "cases")), Deaths = f0(G(g, "deaths")), `ASIR (95% UI)` = uiG(g, "asir"), `ASMR (95% UI)` = uiG(g, "asmr"),
    `MIR (95% UI)` = uiG(g, "mir", f2), `5-year net survival, % (95% UI)` = if (is.na(G(g, "ns_case_weighted"))) "-" else ui(G(g, "ns_case_weighted"), G(g, "ns_lo"), G(g, "ns_hi"), f1),
    `Cases <50 years, %` = f1(G(g, "share_cases_u50"))))),
  note = "Rates per 100,000 women, age-standardised to the Segi world standard and rebuilt from country age-specific counts so that every group is defined identically. MIR, mortality-to-incidence ratio (ASMR/ASIR). Survival: WHO age-standardised 5-year net survival for women diagnosed in 2017-2021, weighted by country case numbers. 95% UIs from 1,000 Monte Carlo draws of GLOBOCAN and WHO uncertainty intervals. Groups follow UN M49 regions; Africa = Northern + Sub-Saharan Africa.",
  widths = c(1.15, 0.55, 0.7, 0.65, 0.95, 0.95, 0.95, 1.05, 0.6))

dec_row <- function(u, cc, label) data.table(Comparison = label, `Incidence ratio (95% UI)` = uiD(u, cc, "asir"), `Fatality ratio, MIR (95% UI)` = uiD(u, cc, "mir"),
  `Mortality ratio (95% UI)` = uiD(u, cc, "asmr"), `Fatality ratio, survival-based (95% UI)` = uiNS(u, cc),
  `ASMR difference` = f1(D(u, cc, "asmr_diff")), `Incidence effect` = f1(D(u, cc, "dg_incidence_effect")), `Fatality effect` = f1(D(u, cc, "dg_fatality_effect")))
hdr <- function(txt) data.table(Comparison = txt, `Incidence ratio (95% UI)` = "", `Fatality ratio, MIR (95% UI)` = "", `Mortality ratio (95% UI)` = "",
  `Fatality ratio, survival-based (95% UI)` = "", `ASMR difference` = "", `Incidence effect` = "", `Fatality effect` = "")
subs <- c("Eastern Asia", "South-eastern Asia", "Southern Asia", "Western Asia", "Central Asia")
TABS$T3 <- list(caption = "Table 3. Mortality gap between Asia and comparators, split into incidence and fatality",
  df = rbind(hdr("Asia versus"), rbindlist(lapply(c("Europe", "Northern Africa", "Sub-Saharan Africa", "USA", "Canada", "Australia", "New Zealand"), function(cc) dec_row("Asia", cc, paste0("   ", cc)))),
             hdr("Asian region versus the USA"), rbindlist(lapply(subs, function(u) dec_row(u, "USA", paste0("   ", u)))),
             hdr("Asian region versus Europe"), rbindlist(lapply(subs, function(u) dec_row(u, "Europe", paste0("   ", u)))),
             hdr("Africa versus"), rbindlist(lapply(c("Europe", "USA", "Asia"), function(cc) dec_row("Africa", cc, paste0("   ", cc))))),
  note = "Ratios are first group / comparator. Mortality ratio = incidence ratio x fatality ratio (MIR), exactly. Survival-based fatality ratio = (100 - 5-year net survival) / (100 - comparator survival). ASMR difference and Das Gupta effects in deaths per 100,000 (Segi world standard); incidence effect + fatality effect = ASMR difference (largest residual 0.05). Positive values add to the first group's mortality. 95% UIs from 1,000 Monte Carlo draws.",
  widths = c(1.35, 0.95, 0.95, 0.95, 0.95, 0.6, 0.6, 0.6), header_rows = c(1, 9, 15, 21))

av_rows <- c(subs, "Asia", "Europe", "Northern Africa", "Sub-Saharan Africa", "Africa", "World (186 countries)")
TABS$T4 <- list(caption = "Table 4. Breast cancer deaths within 5 years of diagnosis avoidable through better survival, women diagnosed in 2024",
  df = rbindlist(lapply(av_rows, function(u) data.table(`Study group` = sub(" \\(186 countries\\)", "", u), `New cases` = f0(A(u, "asia", "cases_2024")),
    `Expected excess deaths (95% UI)` = ui(A(u, "asia", "expected_excess_deaths_5y"), A(u, "asia", "expected_lo"), A(u, "asia", "expected_hi"), f0),
    `Best-in-Asia benchmark (95% UI)` = uiA(u, "asia"), `% of expected` = f0(A(u, "asia", "pct_of_expected")),
    `Japan, Korea, Singapore` = f0(A(u, "asia2")), `Europe median` = f0(A(u, "eur")), USA = f0(A(u, "usa")), Australia = f0(A(u, "aus"))))),
  note = sprintf("Avoidable deaths = new cases x max(0, benchmark survival - country survival), summed over countries with a WHO survival estimate. Benchmarks (5-year net survival): best-in-Asia, mean of the three Asian countries with the highest observed-registry survival (%s; %.1f%%); Japan, Korea and Singapore (%.1f%%; sensitivity analysis excluding Turkiye, Cyprus and Israel); median of %s (%.1f%%); USA (%.1f%%); Australia (%.1f%%). Expected excess deaths = cases x (100 - survival)/100. 95%% UIs for all benchmarks: supplementary table S10.",
                 paste(cname(strsplit(bm[1, countries], ",")[[1]]), collapse = ", "), BM("asia"), BM("asia2"), bm[3, countries], BM("eur"), BM("usa"), BM("aus")),
  widths = c(1.1, 0.7, 1.1, 1.1, 0.55, 0.75, 0.65, 0.6, 0.65))

top5 <- function(o, s) { x <- fi[outcome == o & startsWith(set, s)][order(shap_rank)][1:5]
  paste(sprintf("%s (%s)", lc1(sub(" \\(log\\)", "", x$label)), ifelse(x$shap_direction > 0, "+", "\u2212")), collapse = "; ") }
ml_row <- function(o, s, lab) data.table(`Outcome and analysis set` = lab, n = PF(o, s, "null", "n"),
  `Null` = f2(PF(o, s, "null")), `Elastic net` = r2s(o, s, "enet"), `Random forest` = r2s(o, s, "rf"), XGBoost = r2s(o, s, "xgb"),
  `Five most important characteristics (SHAP; direction)` = top5(o, s))
TABS$T5 <- list(caption = "Table 5. Country characteristics associated with breast cancer fatality: cross-validated performance and leading characteristics",
  df = rbind(ml_row("mir", "primary", "MIR; countries with death-registration mortality (primary)"), ml_row("mir", "sensitivity", "MIR; all countries (sensitivity)"),
             ml_row("ns", "primary", "5-year survival; countries with observed registry survival (primary)"), ml_row("ns", "sensitivity", "5-year survival; all countries, mostly modelled (sensitivity)")),
  note = "Cross-validated R2 (mean and SD over 10 x repeated 5-fold cross-validation and 5 multiple imputations of covariates). Direction: sign of the Spearman correlation between a characteristic and its SHAP value (+, higher values associated with a higher outcome). For MIR, + means higher fatality; for survival, + means higher survival. Ecological associations, not causal effects. Full results: supplementary tables S14-S15.",
  widths = c(1.6, 0.35, 0.45, 0.75, 0.75, 0.75, 2.6))

## appendix tables
TABS$A1 <- list(caption = "Table A1. Survival benchmarks",
  df = bm[, .(Benchmark = c("Best-in-Asia (main)", "Best-in-Asia excluding Turkiye, Cyprus and Israel (sensitivity)", "European median", "USA", "Australia"),
              `Countries` = c(paste(cname(strsplit(countries[1], ",")[[1]]), collapse = ", "), paste(cname(strsplit(countries[2], ",")[[1]]), collapse = ", "), countries[3], "USA", "Australia"),
              `5-year net survival, % (95% UI)` = ui(survival, lo, hi, f1))],
  note = "Best-in-Asia: the three Asian countries with the highest WHO 5-year net survival among those with an observed population-based registry estimate, selected from the data. 95% UIs from 1,000 logit-normal draws of the WHO intervals.", widths = c(2.4, 2.4, 1.6))

foc <- c(FOCUS_ASIA, FA, "USA", "CAN", "AUS", "NZL")
m3c <- fread(file.path(TAB, "M3_avoidable_deaths_by_country.csv"))[benchmark == "Best-in-Asia"]
vsU <- function(iso, f) if (iso %in% c("USA", "CAN", "AUS", "NZL")) "-" else f(if (iso %in% FA) "africa" else "main")
TABS$A2 <- list(caption = "Table A2. Focus countries: burden, survival, decomposition against the USA and avoidable deaths",
  df = rbindlist(lapply(foc, function(iso) { p <- pnl[iso3 == iso]
    data.table(Country = p$country, Region = p$study_group, ASIR = f1(p$incidence_asr), ASMR = f1(p$mortality_asr), MIR = f2(p$mir),
               `Survival, %` = paste0(f1(p$ns), if (isTRUE(p$ns_observed_registry)) "" else "*"),
               `Mortality data` = if (isTRUE(p$hq_mortality)) "registration" else "modelled",
               `Incidence ratio vs USA` = vsU(iso, function(v) f2(D(iso, "USA", "asir_ratio", v = v))),
               `MIR ratio vs USA (95% UI)` = vsU(iso, function(v) uiD(iso, "USA", "mir", v = v)),
               `Mortality ratio vs USA` = vsU(iso, function(v) f2(D(iso, "USA", "asmr_ratio", v = v))),
               `Avoidable deaths (best-in-Asia)` = f0(m3c[iso3 == iso, avoidable])) })),
  note = "Rates per 100,000 women (Segi world standard). *WHO survival modelled (no observed registry estimate). Mortality data: GLOBOCAN mortality from national death registration (methods 1/2a/2b) or modelled from incidence and mortality-to-incidence ratios. Ratios against the USA are not shown for the high-income comparators (-). Avoidable deaths within 5 years among women diagnosed in 2024 (point estimates; 95% UIs for focus countries in supplementary table S10).",
  widths = c(0.95, 1.0, 0.45, 0.45, 0.4, 0.55, 0.7, 0.6, 0.95, 0.6, 0.7))

sens_row <- function(u, cc, v, lab) { if (!u %in% m2[variant == v, unit]) return(NULL); r <- m2[variant == v & unit == u & comparator == cc]
  if (!nrow(r)) return(NULL); data.table(Comparison = paste0(sub(" \\(sens\\.\\)", "", u), " vs ", sub(" \\(sens\\.\\)", "", cc)), Analysis = lab, `Countries (first group)` = r$n_unit,
  `MIR ratio (95% UI)` = ui(r$mir_ratio, r$mir_ratio_lo, r$mir_ratio_hi), `Mortality ratio (95% UI)` = ui(r$asmr_ratio, r$asmr_ratio_lo, r$asmr_ratio_hi)) }
TABS$A3 <- list(caption = "Table A3. Sensitivity analyses of the decomposition",
  df = rbindlist(c(
    lapply(c("Asia", subs), function(u) sens_row(u, "USA", "main", "Main (all countries)")),
    lapply(c("Asia", subs), function(u) sens_row(u, "USA", "hq_mortality_only", "Death-registration mortality only")),
    lapply(c("Asia", subs), function(u) sens_row(u, "Northern America (sens.)", "nam_anz_comparators", "Northern America (USA + Canada) as comparator")),
    lapply(c("Asia", subs), function(u) sens_row(u, "Australia/New Zealand (sens.)", "nam_anz_comparators", "Australia + New Zealand as comparator")),
    list(sens_row("Asia", "Europe", "main", "Main (all countries)"), sens_row("Asia", "Europe", "hq_mortality_only", "Death-registration mortality only"),
         sens_row("Asia", "Europe incl. TUR/CYP/ISR (sens.)", "tur_cyp_isr_in_europe", "Turkiye, Cyprus and Israel moved to Europe")))),
  note = "Death-registration only: both groups restricted to countries whose GLOBOCAN mortality comes from national death registration (methods 1/2a/2b); no country in Southern Asia meets this criterion. 95% UIs from 1,000 Monte Carlo draws.",
  widths = c(1.9, 2.1, 0.7, 1.0, 1.0))

eo_rows <- c(subs, "Asia", "Europe", "Northern Africa", "Sub-Saharan Africa", "USA", "Canada", "Australia", "New Zealand", "World (186 countries)", "JPN", "KOR", "CHN", "IND")
TABS$A4 <- list(caption = "Table A4. Early-onset breast cancer: truncated age-standardised rates (GLOBOCAN 2024)",
  df = rbindlist(lapply(eo_rows, function(u) data.table(Group = sub("^[A-Z]{3} \\((.*)\\)$", "\\1", sub(" \\(186 countries\\)", "", lab_of(u, m4$unit))),
    `Cases <50 years (crude), %` = f1(E(u, "share_cases_u50_crude")), `ASIR 20-49` = f1(E(u, "asir_20_49")), `ASIR 50+` = f1(E(u, "asir_50plus")),
    `Ratio 20-49 / 50+` = f2(E(u, "young_to_old_incidence_ratio")), `MIR 20-49` = f2(E(u, "mir_20_49")), `MIR 50+` = f2(E(u, "mir_50plus"))))),
  note = "Truncated rates per 100,000 use Segi weights within each age band and so remove differences in population age structure. All groups and countries: supplementary table S12.",
  widths = c(1.4, 0.9, 0.7, 0.7, 0.8, 0.7, 0.7))

apr <- ap[study_block %in% c("Asia", "USA", "Australia") | iso3 %in% c("CAN", "NZL", "UGA")]
TABS$A5 <- list(caption = "Table A5. Observed registry trends: annual percentage change in incidence (IARC CI5plus)",
  df = apr[order(study_block != "Asia", -`apc_20-49`), .(Country = country, Registries = `registries_20-49`, Years = paste0(`first_year_20-49`, "-", `last_year_20-49`),
       `APC 20-49 years (95% CI)` = ui(`apc_20-49`, `apc_lo_20-49`, `apc_hi_20-49`), `APC 50-74 years (95% CI)` = ui(`apc_50-74`, `apc_lo_50-74`, `apc_hi_50-74`))],
  note = "Quasi-Poisson regression of annual case counts with registry and 5-year age-group terms and log person-years offset, last 20 registry years per country (at least 10 years). European countries: supplementary table S13.",
  widths = c(1.3, 0.8, 0.9, 1.6, 1.6))

TABS$A6 <- list(caption = "Table A6. Country characteristics used in the determinant models",
  df = mis[, .(Characteristic = label, `Missing before imputation, % (204 countries)` = f1(pct_missing))],
  note = "Covariates: latest value 2015-2025 (tobacco to 2022). Missing values were imputed by predictive mean matching (5 imputations); outcomes were not used in imputation.", widths = c(3.5, 2.0))

sw <- c("R", "data.table", "jsonlite", "countrycode", "sf", "rnaturalearth", "ggplot2", "patchwork", "ggrepel", "ggbeeswarm", "glmnet", "ranger", "xgboost", "mice", "cluster", "fpc", "officer", "flextable", "openxlsx")
TABS$A7 <- list(caption = "Table A7. Software",
  df = data.table(Software = sw, Version = c(paste(R.version$major, R.version$minor, sep = "."), vapply(sw[-1], function(p) as.character(packageVersion(p)), "")),
    Use = c("All data handling, analysis, figures and documents", "Data handling", "Downloads through JSON APIs", "ISO3 country codes", "Map geometry", "Country boundaries", "Figures",
            "Figure layout", "Figure labels", "Beeswarm plots", "Elastic net", "Random forest", "Gradient boosting; SHAP values", "Multiple imputation", "Silhouette width", "Bootstrap cluster stability",
            "Word documents", "Word tables", "Excel workbook")),
  note = "No Python code was used. The full session information is written by the master script to 4_Results/logs/sessionInfo.txt.", widths = c(1.4, 0.9, 3.2))

TABS$A8 <- list(caption = "Table A8. GATHER checklist",
  df = data.table(Item = 1:18, `Checklist item (abbreviated)` = c(
      "Define indicators, populations and time periods", "List funding sources", "Describe how data were identified and accessed", "Specify inclusion and exclusion criteria and ad-hoc exclusions",
      "Provide information on all included data sources", "Identify input data with potentially important biases", "Describe and give sources for other data inputs",
      "Provide all data inputs in an extractable format", "Give a conceptual overview of the analysis", "Describe all steps of the analysis, with formulae",
      "Describe how candidate models were evaluated and selected", "Report model performance and sensitivity analyses", "Describe how uncertainty was calculated and which sources were included",
      "State how analytic code can be accessed", "Provide estimates in an extractable format", "Report uncertainty of estimates", "Interpret results in light of existing evidence", "Discuss limitations"),
    `Where reported` = c("Methods (outcomes); table 1", "Funding statement", "Methods (data sources); appendix section 1; table S1", "Methods (comparison groups); appendix section 1",
      "Table 1; table S1; table S2", "Methods; appendix section 3; Discussion (limitations)", "Methods (data sources); table S1", "Public sources (table S1); supplementary tables S4-S18",
      "Figure 1; figure S9", "Methods; appendix sections 2-7", "Methods (determinants); appendix section 6; table 5", "Results; tables 3 and 5; table A3; tables S6, S14",
      "Methods (uncertainty); appendix section 2", "Data sharing statement; appendix section 9", "Supplementary tables S4-S18", "Tables 2-5; figures 3, 4 and 8", "Discussion", "Discussion")),
  note = "GATHER: Guidelines for Accurate and Transparent Health Estimates Reporting (Stevens et al, 2016).", widths = c(0.4, 3.2, 2.8))

TABS$A9 <- list(caption = "Table A9. Deviations from the prespecified protocol",
  df = data.table(`Protocol item` = c("M5 risk-factor transition (GBD 2023 attributable burden; panel model 1990-2023)", "M8 trends 1990-2023 and WHO 2.5% target",
      "M4 early-onset trends from GBD (EAPC, joinpoint)", "Multiple imputation with 20 datasets; complete-case sensitivity analysis", "Benjamini-Hochberg correction for country-level tests",
      "Bland-Altman plots for GLOBOCAN-GBD agreement", "Partial dependence plots", "GBD as alternative source in the decomposition", "Comparators: Europe, Africa, USA, Australia",
      "Package versions with renv"),
    `What was done` = c("Not done: the full GBD 2023 extraction (all years, age-standardised, risk factors) was not available at the time of analysis",
      "Not done, for the same reason", "Observed CI5plus registry trends only", "5 imputations; no complete-case analysis", "Not applied: country trends are reported descriptively with 95% CIs and no hypothesis tests are used for inference",
      "Lin's concordance correlation and fold-differences", "SHAP beeswarm plots (one point per country)", "Not done: only all-ages GBD counts for 1990 and 2023 were available",
      "Canada and New Zealand (single countries) and the 10 African countries with the most new cases were added after the protocol was approved", "Versions recorded with sessionInfo (table A7)")),
  note = "The protocol (study guideline) was approved on 1 December 2026, before any data were downloaded.", widths = c(2.6, 3.8))

## ---------------------------------------------------------------------------------------------------
## 3. Source processing: inline R, citations, references
## ---------------------------------------------------------------------------------------------------
eval_inline <- function(txt) {
  m <- gregexpr("\\{\\{r:(.*?)\\}\\}", txt, perl = TRUE)
  regmatches(txt, m) <- lapply(regmatches(txt, m), function(v) vapply(v, function(e) {
    out <- tryCatch(eval(parse(text = sub("^\\{\\{r:(.*)\\}\\}$", "\\1", e))), error = function(err) stop("inline R failed: ", e, " -> ", conditionMessage(err)))
    if (length(out) != 1 || is.na(out)) stop("inline R gave no single value: ", e); as.character(out) }, ""))
  txt
}
cite <- function(body, refs) {
  groups <- regmatches(body, gregexpr("\\[@[^]]+\\]", body))[[1]]
  keys <- unique(unlist(lapply(groups, function(g) gsub("^@", "", trimws(strsplit(gsub("^\\[|\\]$", "", g), ";")[[1]])))))
  miss <- setdiff(keys, refs$key); if (length(miss)) stop("citation keys without a verified reference: ", paste(miss, collapse = ", "))
  num <- setNames(seq_along(keys), keys)
  compress <- function(v) { v <- sort(unique(v)); out <- c(); i <- 1
    while (i <= length(v)) { j <- i; while (j < length(v) && v[j + 1] == v[j] + 1) j <- j + 1
      out <- c(out, if (j - i >= 2) paste0(v[i], "\u2013", v[j]) else if (j > i) paste(v[i:j], collapse = ",") else v[i]); i <- j + 1 }
    paste(out, collapse = ",") }
  for (g in unique(groups)) { k <- gsub("^@", "", trimws(strsplit(gsub("^\\[|\\]$", "", g), ";")[[1]])); body <- gsub(g, paste0("[", compress(num[k]), "]"), body, fixed = TRUE) }
  rl <- refs[match(keys, key)]
  lines <- sprintf("%d. %s%s%s", seq_along(keys), rl$reference, ifelse(nzchar(rl$pmid), paste0(" PMID: ", rl$pmid, "."), ""),
                   ifelse(nzchar(rl$doi) & !grepl("doi.org", rl$reference), paste0(" doi:", rl$doi), ""))
  list(body = body, refs = lines, n = length(keys), n_pmid = sum(nzchar(rl$pmid)))
}

## ---------------------------------------------------------------------------------------------------
## 4. Markdown -> Word
## ---------------------------------------------------------------------------------------------------
FONTD <- "Calibri"
png_dim <- function(f) { con <- file(f, "rb"); on.exit(close(con)); h <- readBin(con, "raw", 24)
  c(w = sum(as.integer(h[17:20]) * 256^(3:0)), h = sum(as.integer(h[21:24]) * 256^(3:0))) }
inline <- function(txt, size = 11, spacing = 2, align = "left", pad = 6) {
  toks <- regmatches(txt, gregexpr("\\*\\*[^*]+\\*\\*|\\*[^* ][^*]*\\*|\\^[^^]+\\^|~[^~]+~|[^*^~]+|[*^~]", txt))[[1]]
  runs <- lapply(toks, function(t) {
    if (grepl("^\\*\\*.+\\*\\*$", t)) ftext(gsub("^\\*\\*|\\*\\*$", "", t), fp_text(bold = TRUE, font.size = size, font.family = FONTD))
    else if (grepl("^\\*.+\\*$", t)) ftext(gsub("^\\*|\\*$", "", t), fp_text(italic = TRUE, font.size = size, font.family = FONTD))
    else if (grepl("^\\^.+\\^$", t)) ftext(gsub("^\\^|\\^$", "", t), fp_text(vertical.align = "superscript", font.size = size, font.family = FONTD))
    else if (grepl("^~.+~$", t)) ftext(gsub("^~|~$", "", t), fp_text(vertical.align = "subscript", font.size = size, font.family = FONTD))
    else ftext(t, fp_text(font.size = size, font.family = FONTD))
  })
  do.call(fpar, c(runs, list(fp_p = fp_par(text.align = align, line_spacing = spacing, padding.bottom = pad))))
}
legend_of <- function(id, LEG) { i <- which(startsWith(LEG, paste0("**", id, "."))); if (length(i) != 1) stop("legend not found: ", id); LEG[i] }
add_table <- function(doc, id) {
  t <- TABS[[id]]; df <- as.data.frame(t$df)
  doc <- body_add_fpar(doc, inline(paste0("**", t$caption, "**"), size = 10, spacing = 1.15, pad = 4))
  ft <- flextable(df); ft <- theme_booktabs(ft); ft <- fontsize(ft, size = 7.5, part = "all"); ft <- font(ft, fontname = FONTD, part = "all")
  ft <- bold(ft, part = "header"); ft <- padding(ft, padding = 1.5, part = "all"); ft <- valign(ft, valign = "top", part = "all")
  if (!is.null(t$header_rows)) { ft <- bold(ft, i = t$header_rows, part = "body"); ft <- bg(ft, i = t$header_rows, bg = "#f2f2f2", part = "body") }
  if (!is.null(t$widths)) ft <- width(ft, width = t$widths * 6.7 / sum(t$widths)) else ft <- set_table_properties(ft, layout = "autofit", width = 1)
  doc <- body_add_flextable(doc, ft, align = "left")
  if (!is.null(t$note)) doc <- body_add_fpar(doc, inline(t$note, size = 8, spacing = 1.1, pad = 10))
  doc
}
add_figure <- function(doc, id, file, LEG) {
  d <- png_dim(file); w <- 6.6; h <- w * d[["h"]] / d[["w"]]; if (h > 8.6) { w <- w * 8.6 / h; h <- 8.6 }
  doc <- body_add_img(doc, src = file, width = w, height = h, style = "centered")
  body_add_fpar(doc, inline(legend_of(id, LEG), size = 9, spacing = 1.15, pad = 8))
}
md_to_docx <- function(lines, out, LEG, figdir, spacing = 2) {
  doc <- read_docx()
  doc <- tryCatch(body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.9, bottom = 0.9, left = 0.9, right = 0.9),
                    footer_default = block_list(fpar(run_word_field("PAGE"), fp_p = fp_par(text.align = "center"))))), error = function(e) doc)
  buf <- character(); i <- 1
  flush <- function() { if (length(buf)) { doc <<- body_add_fpar(doc, inline(paste(buf, collapse = " "), spacing = spacing)); buf <<- character() } }
  while (i <= length(lines)) {
    l <- lines[i]
    if (grepl("^\\s*<!--", l)) { while (!grepl("-->", lines[i])) i <- i + 1; i <- i + 1; next }
    if (!nzchar(trimws(l))) { flush(); i <- i + 1; next }
    if (grepl("^# ", l)) { flush(); doc <- body_add_fpar(doc, fpar(ftext(sub("^# ", "", l), fp_text(bold = TRUE, font.size = 15, font.family = FONTD)), fp_p = fp_par(text.align = "left", padding.bottom = 12, line_spacing = 1.3))) }
    else if (grepl("^## ", l)) { flush(); doc <- body_add_fpar(doc, fpar(ftext(sub("^## ", "", l), fp_text(bold = TRUE, font.size = 13, font.family = FONTD)), fp_p = fp_par(padding.top = 10, padding.bottom = 6))) }
    else if (grepl("^### ", l)) { flush(); doc <- body_add_fpar(doc, fpar(ftext(sub("^### ", "", l), fp_text(bold = TRUE, italic = TRUE, font.size = 11, font.family = FONTD)), fp_p = fp_par(padding.top = 6, padding.bottom = 4))) }
    else if (grepl("^\\{\\{TABLE:", l)) { flush(); doc <- add_table(doc, sub("^\\{\\{TABLE:([^}]+)\\}\\}.*$", "\\1", l)) }
    else if (grepl("^\\{\\{FIG:", l)) { flush(); a <- strsplit(sub("^\\{\\{FIG:([^}]+)\\}\\}.*$", "\\1", l), "\\|")[[1]]
      doc <- add_figure(doc, a[1], file.path(figdir, a[2]), LEG) }
    else if (grepl("^\\s*- ", l)) { flush(); doc <- body_add_fpar(doc, inline(paste0("\u2022  ", sub("^\\s*- ", "", l)), spacing = spacing, pad = 2)) }
    else if (grepl("^REF: ", l)) { flush(); doc <- body_add_fpar(doc, inline(sub("^REF: ", "", l), size = 9.5, spacing = 1.15, pad = 3)) }
    else if (grepl("^\\\\newpage", l)) { flush(); doc <- body_add_break(doc) }
    else buf <- c(buf, trimws(l))
    i <- i + 1
  }
  flush(); print(doc, target = out); log_msg("wrote", out)
}
## ---------------------------------------------------------------------------------------------------
## 5. Markdown -> HTML -> PDF (headless Google Chrome); same processed text, tables, figures, references
## ---------------------------------------------------------------------------------------------------
CHROME <- "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
esc <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }
inl_html <- function(x) { x <- esc(x)
  x <- gsub("\\*\\*([^*]+)\\*\\*", "<b>\\1</b>", x); x <- gsub("\\*([^* ][^*]*)\\*", "<i>\\1</i>", x)
  x <- gsub("\\^([^^]+)\\^", "<sup>\\1</sup>", x); gsub("~([^~]+)~", "<sub>\\1</sub>", x) }
tab_html <- function(id) { t <- TABS[[id]]; df <- as.data.frame(t$df); hr <- t$header_rows %||% integer()
  rows <- vapply(seq_len(nrow(df)), function(i) paste0("<tr", if (i %in% hr) " class='hr'" else "", ">", paste0("<td>", esc(as.character(unlist(df[i, ]))), "</td>", collapse = ""), "</tr>"), "")
  paste0("<div class='tbl'><p class='cap'><b>", esc(t$caption), "</b></p><table><thead><tr>", paste0("<th>", esc(names(df)), "</th>", collapse = ""),
         "</tr></thead><tbody>", paste(rows, collapse = ""), "</tbody></table>", if (!is.null(t$note)) paste0("<p class='note'>", inl_html(t$note), "</p>"), "</div>") }
md_to_pdf <- function(lines, out_pdf, LEG, figdir, title) {
  css <- "@page{size:A4;margin:18mm 17mm 18mm 17mm} body{font-family:Helvetica,Arial,sans-serif;font-size:10.5pt;line-height:1.5;color:#111}
  h1{font-size:16pt;line-height:1.25;margin:0 0 10pt} h2{font-size:13pt;margin:16pt 0 6pt} h3{font-size:11pt;font-style:italic;margin:10pt 0 4pt}
  p{margin:0 0 7pt;text-align:left} .pb{page-break-after:always} .ref{font-size:9pt;line-height:1.3;margin:0 0 3pt;padding-left:1.6em;text-indent:-1.6em}
  .tbl{margin:4pt 0 12pt;page-break-inside:auto} table{border-collapse:collapse;width:100%;font-size:7.6pt;line-height:1.25} th{text-align:left;border-top:1.2px solid #000;border-bottom:0.8px solid #000;padding:2pt 3pt;vertical-align:bottom}
  td{padding:1.6pt 3pt;vertical-align:top;border-bottom:0.3px solid #ddd} tr.hr td{font-weight:bold;background:#f2f2f2} tbody tr:last-child td{border-bottom:1.2px solid #000}
  .cap{font-size:9.5pt;margin:0 0 4pt} .note{font-size:8pt;line-height:1.3;color:#333;margin-top:3pt} .fig{page-break-inside:avoid;margin:0 0 10pt} .fig img{width:100%;max-height:205mm;object-fit:contain} .leg{font-size:8.8pt;line-height:1.35} li{margin:0 0 3pt}"
  out <- character(); buf <- character(); i <- 1
  flush <- function() { if (length(buf)) { out <<- c(out, paste0("<p>", inl_html(paste(buf, collapse = " ")), "</p>")); buf <<- character() } }
  while (i <= length(lines)) { l <- lines[i]
    if (grepl("^\\s*<!--", l)) { while (!grepl("-->", lines[i])) i <- i + 1; i <- i + 1; next }
    if (!nzchar(trimws(l))) { flush(); i <- i + 1; next }
    if (grepl("^# ", l)) { flush(); out <- c(out, paste0("<h1>", inl_html(sub("^# ", "", l)), "</h1>")) }
    else if (grepl("^## ", l)) { flush(); out <- c(out, paste0("<h2>", inl_html(sub("^## ", "", l)), "</h2>")) }
    else if (grepl("^### ", l)) { flush(); out <- c(out, paste0("<h3>", inl_html(sub("^### ", "", l)), "</h3>")) }
    else if (grepl("^\\{\\{TABLE:", l)) { flush(); out <- c(out, tab_html(sub("^\\{\\{TABLE:([^}]+)\\}\\}.*$", "\\1", l))) }
    else if (grepl("^\\{\\{FIG:", l)) { flush(); a <- strsplit(sub("^\\{\\{FIG:([^}]+)\\}\\}.*$", "\\1", l), "\\|")[[1]]
      out <- c(out, paste0("<div class='fig'><img src='", normalizePath(file.path(figdir, a[2])), "'><p class='leg'>", inl_html(legend_of(a[1], LEG)), "</p></div>")) }
    else if (grepl("^\\s*- ", l)) { flush(); out <- c(out, paste0("<p style='margin:0 0 3pt 1em'>&bull;&nbsp; ", inl_html(sub("^\\s*- ", "", l)), "</p>")) }
    else if (grepl("^REF: ", l)) { flush(); out <- c(out, paste0("<p class='ref'>", inl_html(sub("^REF: ", "", l)), "</p>")) }
    else if (grepl("^\\\\newpage", l)) { flush(); out <- c(out, "<div class='pb'></div>") }
    else buf <- c(buf, trimws(l))
    i <- i + 1 }
  flush()
  htm <- sub("\\.pdf$", ".tmp.html", out_pdf)
  writeLines(c("<!doctype html><html><head><meta charset='utf-8'><title>", esc(title), "</title><style>", css, "</style></head><body>", out, "</body></html>"), htm, useBytes = TRUE)
  if (!file.exists(CHROME)) { warning("Google Chrome not found: PDF not written"); return(invisible(FALSE)) }
  url <- paste0("file://", gsub(" ", "%20", normalizePath(htm)))
  st <- system2(CHROME, c("--headless=new", "--disable-gpu", "--no-pdf-header-footer", "--allow-file-access-from-files",
                          shQuote(paste0("--print-to-pdf=", normalizePath(dirname(out_pdf)), "/", basename(out_pdf))), shQuote(url)), stdout = FALSE, stderr = FALSE)
  unlink(htm); if (file.exists(out_pdf)) log_msg("wrote", out_pdf) else warning("PDF not written: ", out_pdf)
  invisible(st == 0)
}

build <- function(src, out_docx, out_md, figdir) {
  txt <- enc2utf8(paste(readLines(src, encoding = "UTF-8"), collapse = "\n"))
  txt <- eval_inline(txt)
  cc <- cite(txt, refs)
  body <- sub("<!-- REFERENCES -->", paste(c("## References", "", paste0("REF: ", cc$refs)), collapse = "\n"), cc$body, fixed = TRUE)
  ## word counts (summary; main text = Introduction to end of Discussion)
  wc <- function(a, b) { s <- sub(paste0(".*", a), "", body); s <- sub(paste0(b, ".*"), "", s); s <- gsub("\\[[0-9,\u2013]+\\]|\\{\\{[^}]+\\}\\}|[#*]", "", s); length(strsplit(trimws(s), "\\s+")[[1]]) }
  if (grepl("## Summary", body)) {
    body <- sub("WORDCOUNT_SUMMARY", wc("## Summary", "## Research in context"), body, fixed = TRUE)
    body <- sub("WORDCOUNT_MAIN", wc("## Introduction", "## Contributors"), body, fixed = TRUE)
  }
  writeLines(body, out_md, useBytes = TRUE)
  LEG <- readLines(file.path(FIG, "figure_legends.md"), encoding = "UTF-8")
  md_to_docx(strsplit(body, "\n")[[1]], out_docx, LEG, figdir, spacing = if (grepl("Appendix", out_docx)) 1.3 else 2)
  md_to_pdf(strsplit(body, "\n")[[1]], sub("\\.docx$", ".pdf", out_docx), LEG, figdir, title = sub("^# ", "", strsplit(body, "\n")[[1]][1]))
  log_msg(basename(out_docx), ":", cc$n, "references cited,", cc$n_pmid, "with PMID; all keys verified in reference_keys.csv")
  invisible(cc)
}

build(file.path(SRC, "manuscript_src.md"), file.path(MAN, "Manuscript_Asia_breast_cancer.docx"), file.path(MAN, "Manuscript_Asia_breast_cancer.md"), file.path(FIG, "main"))
build(file.path(SUP, "source", "appendix_src.md"), file.path(SUP, "Supplementary_Appendix.docx"), file.path(SUP, "Supplementary_Appendix.md"), file.path(FIG, "supplementary"))
