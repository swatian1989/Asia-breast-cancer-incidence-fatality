###############################################################################
# 07_build_country_panel.R
# One row per country: GLOBOCAN 2024 burden, WHO 2017-2021 survival, and the latest value of
# every covariate (health system, risk factors, reproductive transition, development).
# "Latest" = most recent year available in 2015-2025 (the year used is stored for each variable).
# Also reads the user's GBD 2023 file (all ages, 1990 and 2023) for the GLOBOCAN-GBD agreement check.
###############################################################################
source("3_R_pipeline/_config.R"); source("3_R_pipeline/_functions.R")
suppressPackageStartupMessages(library(countrycode))
frame <- fread(file.path(PROC, "country_frame_and_source_coverage.csv"))[, .(iso3, country, m49_region, m49_subregion, study_group,
                                                                             study_block, focus_asia, switch_to_europe_sensitivity)]
## GLOBOCAN 2024 --------------------------------------------------------------------------------------
ga <- fread(file.path(PROC, "globocan2024_breast_female_allages.csv"))[is_country == TRUE]
gs <- fread(file.path(PROC, "globocan2024_breast_female_agespecific.csv"))[is_country == TRUE]
w <- function(m, cols) { x <- ga[measure == m, c("iso3", cols), with = FALSE]; setnames(x, cols, paste0(m, "_", cols)); x }
gl <- Reduce(function(a, b) merge(a, b, by = "iso3", all = TRUE),
             list(w("incidence", c("total", "asr", "crude_rate", "cum_risk_74", "ui_low", "ui_high", "total_pop")),
                  w("mortality", c("total", "asr", "crude_rate", "cum_risk_74", "ui_low", "ui_high")),
                  w("prevalence_5y", c("total", "crude_rate"))))
setnames(gl, "incidence_total_pop", "female_pop_2024")
q <- unique(ga[, .(iso3, method_incidence, method_mortality, globocan_hdi = as.numeric(hdi_value))])
gl <- merge(gl, q, by = "iso3")
gl[, `:=`(mir = mortality_asr / incidence_asr,
          hq_incidence = method_incidence %in% HQ_CODES, hq_mortality = method_mortality %in% HQ_CODES)]
gl[, hq_both := hq_incidence & hq_mortality]
eo <- gs[, .(cases_u40 = sum(total[measure == "incidence" & age_index <= 7]), cases_u50 = sum(total[measure == "incidence" & age_index <= 9]),
             cases_all = sum(total[measure == "incidence"]), deaths_u50 = sum(total[measure == "mortality" & age_index <= 9]),
             deaths_all = sum(total[measure == "mortality"])), by = iso3]
eo[, `:=`(share_cases_u40 = 100 * cases_u40 / cases_all, share_cases_u50 = 100 * cases_u50 / cases_all,
          share_deaths_u50 = 100 * deaths_u50 / deaths_all)]
gl <- merge(gl, eo[, .(iso3, share_cases_u40, share_cases_u50, share_deaths_u50)], by = "iso3")

## WHO survival -----------------------------------------------------------------------------------------
sv <- fread(file.path(PROC, "who_gbci_survival_2017_2021.csv"))[who_region_row == FALSE,
        .(iso3, ns = ns_2017_2021, ns_lo, ns_hi, ns_observed_registry = has_observed_registry_survival, ns_estimate_type = estimate_type)]

## covariates: latest value 2015-2025 -------------------------------------------------------------------
latest <- function(d, name, y0 = 2015, y1 = 2025) {
  d <- d[!is.na(value) & year >= y0 & year <= y1][order(iso3, -year)][, .SD[1], by = iso3]
  setnames(d[, .(iso3, value, year)], c("iso3", name, paste0(name, "_year")))
}
gho <- fread(file.path(PROC, "who_gho_indicators_long.csv"))[SpatialDimType == "COUNTRY"]
gnum <- function(cd, sex = NULL, dim2 = NULL, y1 = 2025) {
  d <- gho[IndicatorCode == cd]
  if (!is.null(sex)) d <- d[Dim1 == sex]
  if (!is.null(dim2)) d <- d[Dim2 == dim2]
  d[, .(iso3 = SpatialDim, year = TimeDim, value = NumericValue)]
}
gyes <- function(cd) gho[IndicatorCode == cd & Value %in% c("Yes", "No"), .(iso3 = SpatialDim, year = TimeDim, value = as.numeric(Value == "Yes"))]
paa_age <- gho[IndicatorCode == "NCD_PAA" & Dim1 == "SEX_FMLE", unique(Dim2)]
paa_age <- paa_age[grepl("18", paa_age) & grepl("PLUS", paa_age)][1]
log_msg("insufficient physical activity: using age group", paa_age)

wb <- fread(file.path(PROC, "worldbank_wdi_long.csv"))
wbv <- function(cd) wb[indicator == cd, .(iso3, year, value)]
hdr <- fread(file.path(RAW, "undp_hdr2026", "HDR26_Composite_indices_complete_time_series.csv"), encoding = "UTF-8")
hlong <- function(prefix) { cols <- grep(paste0("^", prefix, "_[0-9]{4}$"), names(hdr), value = TRUE)
  m <- melt(hdr[, c("iso3", cols), with = FALSE], id.vars = "iso3", variable.factor = FALSE)
  m[, .(iso3, year = as.integer(sub(".*_", "", variable)), value = as.numeric(value))] }
bmi <- fread(file.path(RAW, "ncdrisc", "NCD_RisC_Nature_2026_BMI_age_standardised_country.csv"), encoding = "UTF-8")
ob  <- bmi[Sex == "Women", .(iso3 = ISO, year = Year, value = 100 * get(grep("^Prevalence of BMI>=30", names(bmi), value = TRUE)[1]))]
dm  <- fread(file.path(RAW, "ncdrisc", "NCD_RisC_Lancet_2024_Diabetes_age_standardised_countries.csv"), encoding = "UTF-8")
dmw <- dm[Sex == "Women", .(iso3 = ISO, year = Year, value = 100 * `Prevalence of diabetes (18+ years)`)]
wpp <- fread(file.path(RAW, "un_wpp2024", "WPP2024_Demographic_Indicators_Medium.csv.gz"), select = c("ISO3_code", "Time", "TFR", "MAC"))[nzchar(ISO3_code)]
ubf <- fread(file.path(RAW, "unicef", "UNICEF_NT_BF_CBF_20_23.csv"))[SEX == "_T" & AGE == "_T" & WEALTH_QUINTILE == "_T" & RESIDENCE == "_T" &
                                                                    MATERNAL_EDU_LVL == "_T" & REPORTING_LVL == "C" & DATA_SOURCE_PRIORITY == 1]
ubf <- ubf[, .(iso3 = REF_AREA, year = as.integer(substr(TIME_PERIOD, 1, 4)), value = as.numeric(OBS_VALUE))]

cov <- Reduce(function(a, b) merge(a, b, by = "iso3", all.x = TRUE), list(
  frame[, .(iso3)],
  latest(gnum("UHC_INDEX_REPORTED"), "uhc_index"),
  latest(gnum("UHC_SCI_NCD"), "uhc_ncd"),
  latest(gnum("UHC_SCI_CAPACITY"), "uhc_capacity"),
  latest(gnum("DEVICES22"), "radiotherapy_per_m"),
  latest(gnum("DEVICES23"), "mammography_per_m_women50_69"),
  latest(gnum("HWF_0001"), "doctors_per_10k"),
  latest(gnum("HWF_0006"), "nurses_per_10k"),
  latest(gyes("NCD_CCS_breastcancerscreening"), "screening_programme"),
  latest(gyes("NCD_CCS_CANCER_DEPT"), "cancer_centres_available"),
  latest(gyes("NCD_CCS_path_lab"), "pathology_available"),
  latest(gyes("NCD_CCS_radio"), "radiotherapy_public_available"),
  latest(gnum("SA_0000001688", "SEX_BTSX"), "alcohol_litres"),
  latest(gnum("NCD_PAA", "SEX_FMLE", paa_age), "inactivity_women"),
  latest(gnum("M_Est_tob_curr_std", "SEX_FMLE"), "tobacco_women", y1 = 2022),    # 2023+ include WHO projections
  latest(wbv("NY.GDP.PCAP.PP.KD"), "gdp_pc_ppp"),
  latest(wbv("SH.XPD.CHEX.PP.CD"), "health_exp_pc_ppp"),
  latest(wbv("SH.XPD.OOPC.CH.ZS"), "oop_share"),
  latest(wbv("SP.URB.TOTL.IN.ZS"), "urban_pct"),
  latest(wbv("SL.TLF.CACT.FE.ZS"), "female_lfp"),
  latest(hlong("hdi"), "hdi"),
  latest(hlong("gii"), "gii"),
  latest(hlong("mys_f"), "school_years_women"),
  latest(ob, "obesity_women"),
  latest(dmw, "diabetes_women"),
  latest(ubf, "bf_continued_20_23m", y0 = 2010)))
wv <- function(y, var, nm) { x <- wpp[Time == y, .(iso3 = ISO3_code, v = get(var))]; setnames(x, "v", nm); x }
cov <- Reduce(function(a, b) merge(a, b, by = "iso3", all.x = TRUE),
              list(cov, wv(2023, "TFR", "tfr_2023"), wv(1998, "TFR", "tfr_1998"), wv(2003, "TFR", "tfr_2003"),
                   wv(2023, "MAC", "mac_2023"), wv(1998, "MAC", "mac_1998")))

## GBD 2023 (user download: all ages, 1990 and 2023) ----------------------------------------------------
gbd_files <- list.files(file.path(RAW, "gbd2023"), pattern = "\\.csv$", recursive = TRUE, full.names = TRUE)
gbd <- rbindlist(lapply(gbd_files, fread), fill = TRUE)
gbd <- unique(gbd)
gbd_c <- gbd[cause_name == "Breast cancer" & sex_name == "Female" & age_name == "All ages" & metric_name == "Number" & year == 2023 &
             measure_name %in% c("Incidence", "Deaths")]
gbd_c[, iso3 := suppressWarnings(countrycode(location_name, "country.name", "iso3c", custom_match = c("Türkiye" = "TUR")))]
log_msg("GBD locations without ISO3 (not countries or unmatched):", paste(unique(gbd_c[is.na(iso3), location_name]), collapse = "; "))
gbd_w <- dcast(gbd_c[!is.na(iso3)], iso3 ~ measure_name, value.var = "val")
setnames(gbd_w, c("Deaths", "Incidence"), c("gbd2023_deaths", "gbd2023_cases"))

panel <- Reduce(function(a, b) merge(a, b, by = "iso3", all.x = TRUE), list(frame, gl, sv, cov, gbd_w))
write_tab(panel, "country_panel_latest.csv", PROC)

## codebook: completeness and years used
vars <- setdiff(names(panel), c(names(frame), grep("_year$", names(panel), value = TRUE)))
cb <- data.table(variable = vars, n_nonmissing = sapply(vars, function(v) sum(!is.na(panel[[v]]))),
                 n_nonmissing_asia = sapply(vars, function(v) sum(!is.na(panel[study_block == "Asia"][[v]]))),
                 years_used = sapply(vars, function(v) { yv <- paste0(v, "_year"); if (yv %in% names(panel)) { y <- panel[[yv]]; if (all(is.na(y))) "" else paste0(min(y, na.rm = TRUE), "-", max(y, na.rm = TRUE)) } else "" }))
write_tab(cb, "country_panel_codebook.csv", PROC)
print(cb, nrows = 100)
