###############################################################################
# 04_download_worldbank.R
# World Bank World Development Indicators (API v2), 1990 to the latest year (up to 2026).
###############################################################################
source("3_R_pipeline/_config.R")
out <- file.path(RAW, "worldbank_wdi"); dir.create(out, showWarnings = FALSE)

codes <- c(
  NY.GDP.PCAP.PP.KD = "GDP per capita, PPP (constant 2021 international $)",
  SH.XPD.CHEX.PP.CD = "Current health expenditure per capita, PPP (current international $)",
  SH.XPD.CHEX.GD.ZS = "Current health expenditure (% of GDP)",
  SH.XPD.OOPC.CH.ZS = "Out-of-pocket expenditure (% of current health expenditure)",
  SP.URB.TOTL.IN.ZS = "Urban population (% of total)",
  SE.TER.ENRR.FE    = "School enrolment, tertiary, female (% gross)",
  SL.TLF.CACT.FE.ZS = "Labour force participation rate, female (% of female population 15+, modelled ILO)",
  SP.DYN.LE00.FE.IN = "Life expectancy at birth, female (years)",
  SP.POP.TOTL.FE.IN = "Population, female")

dl("https://api.worldbank.org/v2/country?format=json&per_page=400", file.path(out, "WB_countries.json"), "World Bank WDI")
meta <- fromJSON(file.path(out, "WB_countries.json"))[[2]]
meta <- data.table(iso3 = meta$id, wb_name = meta$name, wb_region = meta$region$value, wb_income = meta$incomeLevel$value)
write_tab(meta[wb_region != "Aggregates"], "worldbank_country_meta.csv", PROC)

res <- rbindlist(lapply(names(codes), function(cd) {
  f <- file.path(out, paste0("WB_", cd, ".json"))
  dl(sprintf("https://api.worldbank.org/v2/country/all/indicator/%s?format=json&per_page=20000&date=%d:%d", cd, min(YEARS_TS), max(YEARS_TS)),
     f, "World Bank WDI"); Sys.sleep(0.3)
  j <- fromJSON(f)
  if (length(j) < 2 || is.null(j[[2]])) { log_msg("no data:", cd); return(NULL) }
  if (j[[1]]$pages > 1) log_msg("WARNING: more than one page for", cd)
  data.table(indicator = cd, iso3 = j[[2]]$countryiso3code, year = as.integer(j[[2]]$date), value = j[[2]]$value)
}))
res <- res[iso3 %in% meta[wb_region != "Aggregates", iso3] & !is.na(value)]
res[, indicator_label := codes[indicator]]
write_tab(res, "worldbank_wdi_long.csv", PROC)
summ <- res[, .(n_countries = uniqueN(iso3), first_year = min(year), latest_year = max(year),
                n_countries_latest_year = uniqueN(iso3[year == max(year)])), by = .(indicator, indicator_label)]
print(summ[, .(indicator, n_countries, first_year, latest_year, n_countries_latest_year)])
write_tab(summ, "worldbank_coverage.csv", LOG)
