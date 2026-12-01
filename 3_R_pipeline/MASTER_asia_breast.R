###############################################################################
# MASTER_asia_breast.R - runs the whole pipeline, one fresh R process per step
# Project: Breast cancer in Asia compared with Europe, Africa, the USA and Australia
#
# Usage (from the project folder "asian comparison breast cancer"):
#   Rscript 3_R_pipeline/MASTER_asia_breast.R            # all steps
#   Rscript 3_R_pipeline/MASTER_asia_breast.R 01 06      # selected steps
# Each step writes a log to 4_Results/logs/<step>.log. Downloads are skipped when the
# file is already present (raw files are never overwritten).
###############################################################################
steps <- c(
  "01" = "01_download_globocan2024.R",
  "02" = "02_download_who_survival.R",
  "03" = "03_download_who_gho.R",
  "04" = "04_download_worldbank.R",
  "05" = "05_download_un_undp_ncdrisc_unicef_ci5.R",
  "06" = "06_harmonise_and_audit.R",
  "07" = "07_build_country_panel.R",
  "08" = "08_M1_burden_atlas.R",
  "09" = "09_M2_decomposition.R",
  "10" = "10_M3_avoidable_deaths.R",
  "11" = "11_M6_determinants_ML.R",
  "12" = "12_M4_early_onset.R",
  "13" = "13_M7_clusters.R",
  "14" = "14_figures_main.R",
  "15" = "15_figures_supplementary.R",
  "16" = "16_figure_legends.R",
  "17" = "17_verify_references.R",         # needs internet: PubMed E-utilities, Crossref, DataCite
  "18" = "18_supplementary_tables.R",
  "19" = "19_build_manuscript.R"           # Word via officer; PDF via headless Google Chrome
  # M5 (risk-factor transition) and M8 (trends and targets) need the full GBD 2023 downloads
)
args <- commandArgs(trailingOnly = TRUE)
run <- if (length(args)) steps[args] else steps
if (anyNA(run)) stop("unknown step: ", paste(args[is.na(run)], collapse = ", "))
dir.create("4_Results/logs", recursive = TRUE, showWarnings = FALSE)
for (s in names(run)) {
  logf <- file.path("4_Results/logs", sub("\\.R$", ".log", run[[s]]))
  cat(format(Sys.time(), "%H:%M:%S"), "running", run[[s]], "\n")
  st <- system2("Rscript", file.path("3_R_pipeline", run[[s]]), stdout = logf, stderr = logf,
                env = c("LC_ALL=en_US.UTF-8", "LANG=en_US.UTF-8"))      # UTF-8: some source column names contain non-ASCII
  if (st != 0) stop("step ", s, " failed - see ", logf)
}
writeLines(capture.output(sessionInfo()), "4_Results/logs/sessionInfo.txt")
cat("done\n")
