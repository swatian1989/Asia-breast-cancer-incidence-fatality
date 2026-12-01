###############################################################################
# 01_download_globocan2024.R
# GLOBOCAN 2024 (IARC Cancer Today), female breast cancer, every country.
# Uses the public API that serves the official website (gco.iarc.who.int/today).
#   types: 0 = incidence, 1 = mortality, 2 = 5-year prevalence; sex 2 = female
#   ages_group a_b: indices into the 18 five-year age groups (0 = 0-4 ... 17 = 85+)
# Saves the untouched JSON responses (1_Data_raw/globocan2024) and tidy CSVs (2_Data_processed).
###############################################################################
source("3_R_pipeline/_config.R")
out <- file.path(RAW, "globocan2024"); dir.create(out, showWarnings = FALSE)

## metadata: cancers, populations (with data-quality method codes, HDI, WHO region), methods, releases
for (m in c("meta/cancers/all/", "meta/populations/all/", "meta/method/all/", "meta/update/")) {
  dl(paste0(GLOBOCAN_API, "/", m), file.path(out, paste0(gsub("/", "_", sub("/$", "", m)), ".json")), "GLOBOCAN 2024 metadata")
}
upd <- fromJSON(file.path(out, "meta_update.json"))
log_msg("latest GLOBOCAN release entries:"); print(tail(upd, 3))

## rates: all ages and each age group, incidence + mortality (+ prevalence when served)
grab <- function(types, ag) {
  url <- sprintf("%s/data/rate/%s/2/all/%d/?ages_group=%s", GLOBOCAN_API, types, BREAST_ID, ag)
  f <- file.path(out, sprintf("rate_types%s_female_breast_ages%s.json", types, ag))
  ok <- dl(url, f, "GLOBOCAN 2024 rates"); Sys.sleep(0.5)
  if (!ok) return(NULL)
  j <- fromJSON(f); d <- as.data.table(j$dataset)
  if (!nrow(d)) return(NULL)
  if ("ui.low" %in% names(d)) setnames(d, c("ui.low", "ui.high"), c("ui_low", "ui_high"))     # nested UI, flattened by fromJSON
  d[, ages_group := ag][]
}
allages <- rbindlist(list(grab("0_1", "0_17"), grab("2", "0_17")), fill = TRUE)
agesp   <- rbindlist(lapply(0:14, function(k) grab("0_1", paste0(k, "_", k))), fill = TRUE)
agesp[, `:=`(age_index = as.integer(sub("_.*", "", ages_group)), derived_by_difference = FALSE)]
## The API does not accept a start index above 14 (75+ requests return an empty dataset), but it does serve
## cumulative ranges 14_15, 14_16, 14_17. Counts and populations of 75-79, 80-84 and 85+ are therefore
## obtained exactly by differencing cumulative ranges; crude rate = count / population x 100,000.
cum <- rbindlist(lapply(c("14_15", "14_16", "14_17"), function(ag) grab("0_1", ag)), fill = TRUE)
cum <- rbind(agesp[ages_group == "14_14", .(country_code, sex, type, cancer_code, total, total_pop, ages_group)],
             cum[, .(country_code, sex, type, cancer_code, total, total_pop, ages_group)])
cum[, hi := as.integer(sub(".*_", "", ages_group))]
setorder(cum, country_code, type, hi)
der <- cum[, .(age_index = hi[-1], total = diff(total), total_pop = diff(total_pop)), by = .(country_code, sex, type, cancer_code)]
der[, `:=`(crude_rate = round(1e5 * total / total_pop, 2), ages_group = paste0(age_index, "_", age_index), derived_by_difference = TRUE)]
der[, asr := crude_rate]                    # within a single age group the age-standardised rate equals the crude rate
agesp <- rbind(agesp, der, fill = TRUE)
agesp[, age_group := AGE_LABELS[age_index + 1]]

## The API returns countries AND aggregates (World = 900, continents, regions, HDI/income/WHO groups;
## codes >= 900, no ISO3). Aggregates are kept, flagged, and used only to validate our own aggregation.
## Prevalence rows also carry summary rows without a country code; those are dropped.
pop <- as.data.table(fromJSON(file.path(out, "meta_populations_all.json")))
lab <- pop[, .(country_code = as.integer(country), country_label = label, iso3 = country_iso3, globocan_area = area_label,
               globocan_continent = grouping, method_incidence, method_mortality, hdi_value, hdi_label, income_label, who_region)]
type_lab <- c(`0` = "incidence", `1` = "mortality", `2` = "prevalence")
for (x in list(allages, agesp)) {
  x[, measure := type_lab[as.character(type)]]
  if ("prev_time" %in% names(x)) x[measure == "prevalence", measure := paste0("prevalence_", prev_time, "y")]
}
allages <- allages[!is.na(country_code)]; agesp <- agesp[!is.na(country_code)]
allages <- merge(lab, allages, by = "country_code", all.y = TRUE)
agesp   <- merge(lab, agesp, by = "country_code", all.y = TRUE)
for (x in list(allages, agesp)) x[, is_country := country_code < 900 & !is.na(iso3) & nzchar(iso3)]
stopifnot(!anyDuplicated(allages[, .(country_code, measure)]), !anyDuplicated(agesp[, .(country_code, measure, age_index)]))
write_tab(allages, "globocan2024_breast_female_allages.csv", PROC)
write_tab(agesp,   "globocan2024_breast_female_agespecific.csv", PROC)

## checks: sum of countries vs the GLOBOCAN World row; sum of age groups vs all ages
cty <- allages[is_country == TRUE]
w   <- allages[country_code == 900]
chk <- data.table(measure = c("incidence", "mortality"),
                  countries_n   = cty[measure == "incidence", uniqueN(iso3)],
                  sum_countries = c(cty[measure == "incidence", sum(total)], cty[measure == "mortality", sum(total)]),
                  world_row     = c(w[measure == "incidence", total], w[measure == "mortality", total]),
                  sum_age_groups_countries = c(agesp[is_country == TRUE & measure == "incidence", sum(total)],
                                               agesp[is_country == TRUE & measure == "mortality", sum(total)]))
print(chk); write_tab(chk, "check_globocan2024_totals.csv", LOG)
## per-country check: the 18 age groups must add up to the all-ages count
pc <- merge(agesp[, .(age_sum = sum(total)), by = .(country_code, measure)], allages[measure %in% c("incidence", "mortality"), .(country_code, measure, total)],
            by = c("country_code", "measure"))
log_msg("country-measure pairs where age groups differ from all-ages total by > 1 case:", pc[abs(age_sum - total) > 1, .N], "of", nrow(pc))
stopifnot(agesp[, uniqueN(age_index)] == 18, agesp[is_country == TRUE, min(total)] >= 0)
