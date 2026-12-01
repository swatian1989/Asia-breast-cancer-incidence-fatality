###############################################################################
# 06_harmonise_and_audit.R
#  1. Country frame with ISO3 codes and study regions (UN M49 via the countrycode package)
#  2. Tidy WHO GBCI 2017-2021 survival table (Extended Data Table 8) + check against WHO GHO
#  3. Data audit: version, coverage and latest year of every source; which countries have which data
###############################################################################
source("3_R_pipeline/_config.R")
suppressPackageStartupMessages({ library(countrycode); library(readxl) })

## 1. country frame -------------------------------------------------------------------------
gl <- fread(file.path(PROC, "globocan2024_breast_female_allages.csv"))[is_country == TRUE]
t8f <- "1_Data_raw/who_gbci_survival/unzipped/public_GBCI_survival_2026-06-09/GBCI_scripts/outputs/extended_data_table_8.xlsx"
t8 <- as.data.table(read_excel(t8f, col_names = FALSE, .name_repair = "minimal"))[-(1:2)]
setnames(t8, c("name", "period", "source", "ns", "ns_ui", "reg_period", "reg_source", "reg_ns", "reg_ui"))
region_rows <- c("Global", "African Region", "Region of the Americas", "Eastern Mediterranean Region", "European Region",
                 "South-East Asia Region", "Western Pacific Region")
t8[, who_region_row := name %in% region_rows]
t8[, iso3 := suppressWarnings(countrycode(name, "country.name", "iso3c", custom_match = c("Türkiye" = "TUR", "Kosovo" = "XKX")))]
unm <- t8[who_region_row == FALSE & is.na(iso3), name]
if (length(unm)) { log_msg("WHO survival names without ISO3:", paste(unm, collapse = "; ")); fwrite(data.table(name = unm), file.path(LOG, "unmatched_who_names.csv")) }

pct <- function(x) as.numeric(sub("%", "", trimws(x)))
lo  <- function(x) pct(sub("-.*", "", x)); hi <- function(x) pct(sub(".*-", "", x))
surv <- t8[, .(name, iso3, who_region_row, period, source,
               ns_2017_2021 = pct(ns), ns_lo = lo(ns_ui), ns_hi = hi(ns_ui),
               observed_registry_period = reg_period, observed_registry_source = reg_source,
               observed_registry_ns = pct(reg_ns), observed_registry_lo = lo(reg_ui), observed_registry_hi = hi(reg_ui))]
surv[, has_observed_registry_survival := !is.na(observed_registry_ns)]
surv[, estimate_type := fifelse(grepl("Modeled", source), "WHO modelled", "Country consultation (registry)")]
write_tab(surv, "who_gbci_survival_2017_2021.csv", PROC)

## cross-check with the WHO GHO publication of the same series
g <- as.data.table(fromJSON(file.path(RAW, "who_gbci_survival", "GHO_CANCERSURVIVAL_BREASTCANCER.json"))$value)[SpatialDimType == "COUNTRY"]
cmp <- merge(surv[who_region_row == FALSE, .(iso3, ns_2017_2021)], g[, .(iso3 = SpatialDim, gho = NumericValue)], by = "iso3")
log_msg("WHO survival, Zenodo table vs GHO: countries compared", nrow(cmp), "| max absolute difference (percentage points):",
        round(max(abs(cmp$ns_2017_2021 - cmp$gho)), 2))

frame <- data.table(iso3 = sort(unique(na.omit(c(gl$iso3, surv[who_region_row == FALSE, iso3])))))
frame[, country := cname(iso3)]
frame[, m49_region := countrycode(iso3, "iso3c", "un.region.name", warn = FALSE)]
frame[, m49_subregion := countrycode(iso3, "iso3c", "un.regionsub.name", warn = FALSE)]
## not UN members: assigned by geography (documented)
frame[iso3 == "TWN", `:=`(m49_region = "Asia", m49_subregion = "Eastern Asia")]
frame[iso3 == "XKX", `:=`(m49_region = "Europe", m49_subregion = "Southern Europe")]
frame[, study_group := fcase(iso3 == "USA", "USA",
                             iso3 == "AUS", "Australia",
                             m49_region == "Asia", m49_subregion,
                             m49_region == "Europe", "Europe",
                             m49_subregion == "Northern Africa", "Northern Africa",
                             m49_subregion == "Sub-Saharan Africa", "Sub-Saharan Africa",
                             default = "Other (context only)")]
frame[, study_block := fcase(m49_region == "Asia", "Asia", study_group == "Europe", "Europe", m49_region == "Africa", "Africa",
                             study_group == "USA", "USA", study_group == "Australia", "Australia", default = "Other")]
frame[, `:=`(focus_asia = iso3 %in% FOCUS_ASIA, switch_to_europe_sensitivity = iso3 %in% SWITCH_TO_EUROPE)]
stopifnot(!anyNA(frame$m49_region))

## 2. coverage of each source by country ----------------------------------------------------------
gho <- fread(file.path(PROC, "who_gho_indicators_long.csv"))[SpatialDimType == "COUNTRY"]
wb  <- fread(file.path(PROC, "worldbank_wdi_long.csv"))
wpp <- fread(file.path(RAW, "un_wpp2024", "WPP2024_Demographic_Indicators_Medium.csv.gz"), select = c("ISO3_code", "Time", "TFR", "MAC"))
hdr <- fread(file.path(RAW, "undp_hdr2026", "HDR26_Composite_indices_complete_time_series.csv"))
bmi <- fread(file.path(RAW, "ncdrisc", "NCD_RisC_Nature_2026_BMI_age_standardised_country.csv"), encoding = "UTF-8")
dm  <- fread(file.path(RAW, "ncdrisc", "NCD_RisC_Lancet_2024_Diabetes_age_standardised_countries.csv"), encoding = "UTF-8")
ubf <- rbindlist(lapply(list.files(file.path(RAW, "unicef"), full.names = TRUE), fread, select = c("REF_AREA", "INDICATOR", "TIME_PERIOD", "OBS_VALUE")))
ubf[, `:=`(iso3 = sub(":.*", "", REF_AREA), yr = as.integer(substr(TIME_PERIOD, 1, 4)))]
ci5d <- fread(file.path(RAW, "ci5plus", "unzipped", "id_dict.csv"))
ci5  <- fread(file.path(RAW, "ci5plus", "unzipped", "data.csv"))[cancer_code == 15 & sex == 2]
ci5  <- merge(ci5, ci5d[, .(id_code, id_label, country_code)], by = "id_code")
ci5[, iso3 := countrycode(country_code, "iso3n", "iso3c", warn = FALSE)]
ci5s <- ci5[, .(ci5_registries = uniqueN(id_code), ci5_first_year = min(year), ci5_last_year = max(year)), by = iso3]
write_tab(ci5s, "ci5plus_breast_registry_coverage.csv", PROC)

gho_latest <- function(cd) gho[IndicatorCode == cd & !is.na(NumericValue), unique(SpatialDim)]
cov <- copy(frame)
cov[, `:=`(
  globocan2024        = iso3 %in% gl$iso3,
  globocan_method_inc = gl$method_incidence[match(iso3, gl$iso3)],
  globocan_method_mort= gl$method_mortality[match(iso3, gl$iso3)],
  who_survival        = iso3 %in% surv$iso3,
  observed_registry_survival = iso3 %in% surv[has_observed_registry_survival == TRUE, iso3],
  uhc_index           = iso3 %in% gho_latest("UHC_INDEX_REPORTED"),
  radiotherapy        = iso3 %in% gho_latest("DEVICES22"),
  mammography         = iso3 %in% gho_latest("DEVICES23"),
  alcohol             = iso3 %in% gho_latest("SA_0000001688"),
  phys_inactivity     = iso3 %in% gho_latest("NCD_PAA"),
  tobacco             = iso3 %in% gho_latest("M_Est_tob_curr_std"),
  gdp_ppp             = iso3 %in% wb[indicator == "NY.GDP.PCAP.PP.KD", iso3],
  health_exp          = iso3 %in% wb[indicator == "SH.XPD.CHEX.PP.CD", iso3],
  wpp_fertility       = iso3 %in% wpp[!is.na(TFR), ISO3_code],
  hdi                 = iso3 %in% hdr[!is.na(hdi_2023), iso3],
  ncdrisc_bmi         = iso3 %in% bmi$ISO,
  ncdrisc_diabetes    = iso3 %in% dm$ISO,
  unicef_bf_since2010 = iso3 %in% ubf[yr >= 2010 & !is.na(OBS_VALUE), iso3],
  ci5plus_registry    = iso3 %in% ci5s$iso3)]
write_tab(cov, "country_frame_and_source_coverage.csv", PROC)

flags <- c("globocan2024", "who_survival", "observed_registry_survival", "uhc_index", "radiotherapy", "mammography", "alcohol",
           "phys_inactivity", "tobacco", "gdp_ppp", "health_exp", "wpp_fertility", "hdi", "ncdrisc_bmi", "ncdrisc_diabetes",
           "unicef_bf_since2010", "ci5plus_registry")
bygrp <- cov[, c(list(n_countries = .N), lapply(.SD, function(v) sum(v, na.rm = TRUE))), by = .(study_block, study_group), .SDcols = flags]
setorder(bygrp, study_block, study_group)
write_tab(bygrp, "T_coverage_by_study_group.csv")
print(bygrp[, .(study_group, n_countries, globocan2024, who_survival, observed_registry_survival, ci5plus_registry, unicef_bf_since2010)])

## 3. source audit table -----------------------------------------------------------------------
gb_files <- list.files(file.path(RAW, "gbd2023"), recursive = TRUE)
audit <- rbindlist(list(
  data.table(source = "GLOBOCAN 2024 (IARC Cancer Today)", release = "2024 v1.1 (released 2026-07-08; UIs 2026-10-08)",
             content = "Female breast incidence, mortality, 1/3/5-year prevalence; all ages and 18 age groups; with UIs",
             countries = uniqueN(gl$iso3), years = "2024", status = "downloaded"),
  data.table(source = "WHO GBCI breast survival (Zenodo + WHO GHO)", release = "Published 2026-07-08 (CC-BY 4.0)",
             content = "Age-standardised 5-year net survival 2017-2021 with 95% UI; most recent observed registry estimate",
             countries = surv[who_region_row == FALSE, uniqueN(iso3)], years = "2017-2021",
             status = sprintf("downloaded; %d countries with an observed registry estimate", surv[who_region_row == FALSE & has_observed_registry_survival == TRUE, .N])),
  fread(file.path(LOG, "who_gho_coverage.csv"))[, .(source = paste0("WHO GHO: ", indicator_label), release = "API, accessed today",
             content = IndicatorCode, countries = n_countries, years = paste0(first_year, "-", latest_year), status = "downloaded")],
  fread(file.path(LOG, "worldbank_coverage.csv"))[, .(source = paste0("World Bank WDI: ", indicator_label), release = "API, accessed today",
             content = indicator, countries = n_countries, years = paste0(first_year, "-", latest_year), status = "downloaded")],
  data.table(source = "UN World Population Prospects", release = "2024 revision",
             content = "TFR, mean age at childbearing; female population by 5-year age group (estimates to 2023, projections to 2100)",
             countries = uniqueN(wpp[nzchar(ISO3_code), ISO3_code]), years = paste0(min(wpp$Time), "-", max(wpp$Time)), status = "downloaded"),
  data.table(source = "UNDP Human Development Report", release = "HDR 2026",
             content = "HDI, Gender Inequality Index, schooling (complete time series)", countries = uniqueN(hdr$iso3),
             years = "1990-2025", status = "downloaded"),
  data.table(source = "NCD-RisC adult BMI", release = "Nature 2026 release", content = "Age-standardised obesity and BMI categories, women",
             countries = uniqueN(bmi$ISO), years = paste0(min(bmi$Year), "-", max(bmi$Year)), status = "downloaded"),
  data.table(source = "NCD-RisC diabetes", release = "Lancet 2024 release", content = "Age-standardised diabetes prevalence, women",
             countries = uniqueN(dm$ISO), years = paste0(min(dm$Year), "-", max(dm$Year)), status = "downloaded"),
  data.table(source = "UNICEF data warehouse", release = "SDMX API, accessed today",
             content = "Exclusive, continued (12-23, 20-23 months) and ever breastfeeding (household surveys)",
             countries = uniqueN(ubf$iso3), years = paste0(min(ubf$yr, na.rm = TRUE), "-", max(ubf$yr, na.rm = TRUE)), status = "downloaded"),
  data.table(source = "IARC CI5plus (observed registry incidence)", release = "2024 v1.1 (2024-10-03)",
             content = "Breast cancer cases and person-years by registry, age group and year", countries = nrow(ci5s),
             years = paste0(min(ci5s$ci5_first_year), "-", max(ci5s$ci5_last_year)), status = "downloaded"),
  data.table(source = "GBD 2023 (IHME Results Tool)", release = "GBD 2023", content = "Burden 1990-2023 and risk-attributable burden",
             countries = NA_integer_, years = "1990-2023",
             status = if (length(gb_files)) paste("user files present:", length(gb_files)) else "PENDING - needs your free IHME account (see GBD2023_download_instructions)")
), fill = TRUE)
audit[, accessed_on := format(Sys.Date())]
write_tab(audit, "T_data_sources_audit.csv")
