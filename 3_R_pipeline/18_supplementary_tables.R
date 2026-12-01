###############################################################################
# 18_supplementary_tables.R - supplementary data tables (Excel workbook)
# Every sheet is a result table written by steps 06-13 (rounded for reading); the CSV originals in
# 4_Results/tables keep full precision. Output: 6_Supplementary/Supplementary_Tables_S1-S18.xlsx
###############################################################################
source("3_R_pipeline/_config.R"); source("3_R_pipeline/_functions.R")
suppressPackageStartupMessages(library(openxlsx))
OUTD <- "6_Supplementary"; dir.create(OUTD, showWarnings = FALSE)
rd <- function(d, k = 3) { d <- copy(as.data.table(d)); for (v in names(d)) if (is.numeric(d[[v]]) && !is.integer(d[[v]])) set(d, j = v, value = round(d[[v]], k)); d }
pnl <- fread(file.path(PROC, "country_panel_latest.csv"))
cb  <- fread(file.path(PROC, "country_panel_codebook.csv"))

m3c <- fread(file.path(TAB, "M3_avoidable_deaths_by_country.csv"))
m3c <- dcast(m3c, iso3 ~ benchmark, value.var = "avoidable")
m3c <- merge(pnl[, .(iso3, country, study_group, cases_2024 = incidence_total, ns)], m3c, by = "iso3")
cm <- fread(file.path(TAB, "M7_cluster_membership.csv"))
sw <- capture.output(sessionInfo())
pk <- c("data.table", "jsonlite", "countrycode", "readxl", "sf", "rnaturalearth", "ggplot2", "patchwork", "ggrepel", "ggbeeswarm", "scales",
        "glmnet", "ranger", "xgboost", "mice", "cluster", "fpc", "officer", "flextable", "openxlsx")
soft <- data.table(software = c("R", pk), version = c(paste(R.version$major, R.version$minor, sep = "."), vapply(pk, function(p) as.character(packageVersion(p)), "")),
                   use = c("All data handling, analysis, figures and documents", "Data handling", "API downloads (JSON)", "Country codes", "Excel inputs",
                           "Map geometry", "Country boundaries", "Figures", "Figure layout", "Figure labels", "Beeswarm plots", "Axis scales",
                           "Elastic net", "Random forest", "XGBoost and SHAP values", "Multiple imputation", "Silhouette width", "Bootstrap cluster stability",
                           "Word documents", "Word tables", "Excel workbook"))

sheets <- list(
  S1_data_sources = list("Data sources, releases and access dates", fread(file.path(TAB, "T_data_sources_audit.csv"))),
  S2_indicators = list("Country-panel variables: number of countries with data and years used", cb),
  S3_coverage = list("Data coverage by study group (number of countries with each source)", fread(file.path(TAB, "T_coverage_by_study_group.csv"))),
  S4_country_panel = list("Country-level burden, survival and data-quality flags (GLOBOCAN 2024; WHO 2017-2021)",
                          pnl[, .(iso3, country, study_block, study_group, cases_2024 = incidence_total, deaths_2024 = mortality_total, incidence_asr, mortality_asr, mir,
                                  ns, ns_lo, ns_hi, ns_observed_registry, method_incidence, method_mortality, hq_incidence, hq_mortality)]),
  S5_burden_groups = list("Burden by study group and focus country, with 95% UIs (all countries and death-registration countries only)", fread(file.path(TAB, "T_M1_burden_by_group.csv"))),
  S6_decomposition = list("Mortality-gap decomposition, all variants (ratios with 95% UIs; Das Gupta effects per 100,000)", fread(file.path(TAB, "T_M2_decomposition.csv"))),
  S7_dasgupta_age = list("Das Gupta decomposition by age group (main variant), per 100,000 (Segi-weighted)", fread(file.path(TAB, "M2_dasgupta_by_age_main.csv"))),
  S8_mir_vs_survival = list("Agreement between MIR and 100 minus 5-year net survival (Spearman)", fread(file.path(TAB, "T_M2_mir_vs_survival_agreement.csv"))),
  S9_benchmarks = list("Survival benchmarks (WHO 5-year net survival, %, with 95% UI)", fread(file.path(TAB, "T_M3_benchmarks.csv"))),
  S10_avoidable_groups = list("Avoidable deaths within 5 years by group and benchmark, with 95% UIs", fread(file.path(TAB, "T_M3_avoidable_deaths.csv"))),
  S11_avoidable_country = list("Avoidable deaths within 5 years by country and benchmark (point estimates)", m3c),
  S12_early_onset = list("Early onset: truncated ASRs (20-49 and 50+), ratio and MIR by age band (GLOBOCAN 2024)", fread(file.path(TAB, "T_M4_early_onset_globocan2024.csv"))),
  S13_ci5plus_apc = list("Annual percentage change in incidence, ages 20-49 and 50-74 (CI5plus, last 20 registry years)", fread(file.path(TAB, "T_M4_ci5plus_apc_by_country.csv"))),
  S14_ml_performance = list("Cross-validated performance of determinant models (10 x 5-fold CV; mean over 5 imputations)", fread(file.path(TAB, "T_M6_model_performance.csv"))),
  S15_ml_importance = list("Importance of country characteristics (elastic net, random forest, SHAP)", fread(file.path(TAB, "T_M6_feature_importance.csv"))),
  S16_survival_spending = list("Observed 5-year survival against health spending: expected (LOESS) and residual", fread(file.path(TAB, "T_M6_survival_vs_spending_residuals.csv"))),
  S17_archetypes = list("Country archetypes: membership, principal components and profile medians",
                        merge(cm, fread(file.path(TAB, "T_M7_cluster_profiles.csv"))[, .(archetype, archetype_n = n, archetype_median_ns = ns, archetype_median_mir = mir)], by = "archetype")),
  S18_globocan_vs_gbd = list("GLOBOCAN 2024 against GBD 2023: country counts and agreement", fread(file.path(TAB, "M1_globocan_vs_gbd_by_country.csv"))),
  S19_software = list("Software (R packages) and versions", soft))

wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#e8f0fb", border = "bottom", wrapText = TRUE)
ts <- createStyle(textDecoration = "bold", fontSize = 12)
addWorksheet(wb, "Contents")
toc <- data.table(sheet = names(sheets), table = paste0("Table ", sub("_.*", "", names(sheets)), ". ", vapply(sheets, `[[`, "", 1)),
                  rows = vapply(sheets, function(s) nrow(s[[2]]), 0L))
writeData(wb, "Contents", "Supplementary Tables: Breast cancer in Asia compared with Europe, Africa, the USA, Canada, Australia and New Zealand", startRow = 1)
addStyle(wb, "Contents", ts, rows = 1, cols = 1)
writeData(wb, "Contents", "All values are produced by the R pipeline (3_R_pipeline/MASTER_asia_breast.R) from public databases at their latest releases. UI, uncertainty interval (1,000 Monte Carlo draws).", startRow = 2)
writeData(wb, "Contents", toc, startRow = 4, headerStyle = hs)
setColWidths(wb, "Contents", 1:3, c(24, 110, 8))
for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, paste0("Table ", sub("_.*", "", nm), ". ", sheets[[nm]][[1]]), startRow = 1); addStyle(wb, nm, ts, rows = 1, cols = 1)
  d <- rd(sheets[[nm]][[2]])
  writeData(wb, nm, d, startRow = 3, headerStyle = hs)
  freezePane(wb, nm, firstActiveRow = 4, firstActiveCol = 2)
  setColWidths(wb, nm, seq_len(ncol(d)), pmin(40, pmax(10, nchar(names(d)) + 2)))
}
f <- file.path(OUTD, "Supplementary_Tables_S1-S19.xlsx")
saveWorkbook(wb, f, overwrite = TRUE)
log_msg("wrote", f, "with", length(sheets), "tables")
