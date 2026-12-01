###############################################################################
# 03_download_who_gho.R
# WHO Global Health Observatory (OData API): health-system, risk-factor and
# development indicators, every year the API serves (latest available, up to 2026).
###############################################################################
source("3_R_pipeline/_config.R")
out <- file.path(RAW, "who_gho"); dir.create(out, showWarnings = FALSE)

codes <- c(
  UHC_INDEX_REPORTED = "UHC service coverage index (SDG 3.8.1)",
  UHC_SCI_NCD        = "UHC sub-index: noncommunicable diseases",
  UHC_SCI_CAPACITY   = "UHC sub-index: service capacity and access",
  DEVICES22          = "Radiotherapy units per million population",
  DEVICES23          = "Mammography units per million women aged 50-69",
  HWF_0001           = "Medical doctors per 10,000",
  HWF_0006           = "Nursing and midwifery personnel per 10,000",
  GHED_CHE_pc_PPP_SHA2011 = "Current health expenditure per capita, PPP int$",
  GHED_CHEGDP_SHA2011     = "Current health expenditure as % of GDP",
  GHED_OOPSCHE_SHA2011    = "Out-of-pocket expenditure as % of current health expenditure",
  NCD_CCS_breastcancerscreening = "National breast cancer screening programme exists",
  NCD_CCS_BreastCancer          = "Breast cancer screening generally available at primary care",
  NCD_CCS_CANCER_DEPT           = "Cancer centres/departments generally available (public tertiary)",
  NCD_CCS_path_lab              = "Pathology services generally available (public)",
  NCD_CCS_radio                 = "Radiotherapy generally available (public)",
  SA_0000001688      = "Alcohol, total per capita (15+) consumption, litres, SDG 3.5.2",
  NCD_PAA            = "Insufficient physical activity, adults 18+, age-standardised (%)",
  M_Est_tob_curr_std = "Current tobacco use, age-standardised (%)",
  NUTRITION_579      = "Exclusive breastfeeding under 6 months (%)",
  WHOSIS_000001      = "Life expectancy at birth (years)",
  SA_0000001438      = "Age-standardised death rate, breast cancer (WHO GHE), per 100,000",
  CANCERSURVIVAL_BREASTCANCER = "5-year net survival, breast cancer (WHO GBCI)")

ind <- as.data.table(get_json("https://ghoapi.azureedge.net/api/Indicator")$value)
fwrite(ind, file.path(out, "GHO_indicator_list.csv"))
miss <- setdiff(names(codes), ind$IndicatorCode)
if (length(miss)) log_msg("NOT in the GHO indicator list (skipped):", paste(miss, collapse = ", "))

res <- rbindlist(lapply(setdiff(names(codes), miss), function(cd) {
  f <- file.path(out, paste0("GHO_", cd, ".json"))
  dl(paste0("https://ghoapi.azureedge.net/api/", cd), f, "WHO GHO"); Sys.sleep(0.3)
  v <- as.data.table(fromJSON(f)$value)
  if (!nrow(v)) return(NULL)
  keep <- intersect(c("IndicatorCode", "SpatialDimType", "SpatialDim", "TimeDim", "Dim1Type", "Dim1", "Dim2Type", "Dim2",
                      "Value", "NumericValue", "Low", "High"), names(v))
  v[, ..keep]
}), fill = TRUE)
res[, indicator_label := codes[IndicatorCode]]
write_tab(res, "who_gho_indicators_long.csv", PROC)

summ <- res[SpatialDimType == "COUNTRY", .(n_countries = uniqueN(SpatialDim), first_year = min(TimeDim), latest_year = max(TimeDim),
                                           n_countries_latest_year = uniqueN(SpatialDim[TimeDim == max(TimeDim)]),
                                           sex_dimension = paste(unique(na.omit(Dim1[Dim1Type == "SEX"])), collapse = ",")),
            by = .(IndicatorCode, indicator_label)]
print(summ[, .(IndicatorCode, n_countries, first_year, latest_year, n_countries_latest_year)])
write_tab(summ, "who_gho_coverage.csv", LOG)
