###############################################################################
# 05_download_un_undp_ncdrisc_unicef_ci5.R
#   UN World Population Prospects 2024: demographic indicators (fertility, mean age at
#       childbearing) and population by 5-year age group and sex (estimates + projections)
#   UNDP Human Development Report 2026: HDI, Gender Inequality Index, schooling (time series)
#   NCD-RisC: adult BMI/obesity (Nature 2026 release) and diabetes (Lancet 2024 release)
#   UNICEF data warehouse: breastfeeding indicators (household surveys)
#   IARC CI5plus: observed cancer-registry incidence time series (validation of modelled trends)
###############################################################################
source("3_R_pipeline/_config.R")

## UN WPP 2024
wpp <- "https://population.un.org/wpp/assets/Excel%20Files/1_Indicator%20(Standard)/CSV_FILES/"
for (f in c("WPP2024_Demographic_Indicators_Medium.csv.gz", "WPP2024_PopulationByAge5GroupSex_Medium.csv.gz"))
  dl(paste0(wpp, f), file.path(RAW, "un_wpp2024", f), "UN WPP 2024")

## UNDP HDR 2026 composite indices, complete time series
dl("https://hdr.undp.org/sites/default/files/2026_HDR/HDR26_Composite_indices_complete_time_series.csv",
   file.path(RAW, "undp_hdr2026", "HDR26_Composite_indices_complete_time_series.csv"), "UNDP HDR 2026")

## NCD-RisC
nr <- "https://www.ncdrisc.org/downloads/"
dl(paste0(nr, "bmi-2026/adult/NCD_RisC_Nature_2026_BMI_age_standardised_country.csv"),
   file.path(RAW, "ncdrisc", "NCD_RisC_Nature_2026_BMI_age_standardised_country.csv"), "NCD-RisC BMI 2026")
dl(paste0(nr, "dm-2024/NCD_RisC_Lancet_2024_Diabetes_age_standardised_countries.csv"),
   file.path(RAW, "ncdrisc", "NCD_RisC_Lancet_2024_Diabetes_age_standardised_countries.csv"), "NCD-RisC diabetes 2024")

## UNICEF breastfeeding (one request per indicator so that one failure does not stop the others)
bf <- c("NT_BF_EXBF", "NT_BF_CBF_12_23", "NT_BF_CBF_20_23", "NT_BF_EBF")
for (cd in bf)
  dl(sprintf("https://sdmx.data.unicef.org/ws/public/sdmxapi/rest/data/UNICEF,NUTRITION,1.0/.%s..?format=csv&startPeriod=1990", cd),
     file.path(RAW, "unicef", paste0("UNICEF_", cd, ".csv")), "UNICEF data warehouse")

## IARC CI5plus (summary file: registry x site x sex x 5-year age group x year)
dl("https://gco.iarc.who.int/media/ci5/data/ci5plus/CI5plus_Summary.zip", file.path(RAW, "ci5plus", "CI5plus_Summary.zip"), "IARC CI5plus")
ux <- file.path(RAW, "ci5plus", "unzipped")
if (!dir.exists(ux)) unzip(file.path(RAW, "ci5plus", "CI5plus_Summary.zip"), exdir = ux)
print(data.table(file = list.files(ux, recursive = TRUE))[, bytes := file.size(file.path(ux, file))][])

## quick content checks (what years / how many countries each file covers)
d <- fread(file.path(RAW, "un_wpp2024", "WPP2024_Demographic_Indicators_Medium.csv.gz"), select = c("ISO3_code", "Time", "TFR", "MAC"))
log_msg("WPP demographic indicators: years", min(d$Time), "-", max(d$Time), "| ISO3 codes:", uniqueN(d[nzchar(ISO3_code), ISO3_code]))
h <- fread(file.path(RAW, "undp_hdr2026", "HDR26_Composite_indices_complete_time_series.csv"), nrows = 3)
hy <- as.integer(sub("hdi_", "", grep("^hdi_[0-9]{4}$", names(h), value = TRUE)))
log_msg("HDR 2026: HDI years", min(hy), "-", max(hy))
b <- fread(file.path(RAW, "ncdrisc", "NCD_RisC_Nature_2026_BMI_age_standardised_country.csv"), nrows = 5); print(names(b))
for (cd in bf) { f <- file.path(RAW, "unicef", paste0("UNICEF_", cd, ".csv"))
  if (file.exists(f)) { u <- fread(f, select = c("REF_AREA", "TIME_PERIOD")); log_msg(cd, ": rows", nrow(u), "| years", min(u$TIME_PERIOD), "-", max(u$TIME_PERIOD)) } }
