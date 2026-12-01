###############################################################################
# 02_download_who_survival.R
# WHO Global Breast Cancer Initiative: 5-year net survival, women diagnosed 2017-2021,
# all 194 WHO Member States (Girardi et al., Nat Med 2026, PMID 42420542).
#   (a) public code-and-data repository on Zenodo (doi 10.5281/zenodo.20539741, CC-BY 4.0)
#   (b) the same series as published by WHO on the Global Health Observatory
#       (indicator CANCERSURVIVAL_BREASTCANCER), used as a cross-check
###############################################################################
source("3_R_pipeline/_config.R")
out <- file.path(RAW, "who_gbci_survival"); dir.create(out, showWarnings = FALSE)

rec <- get_json("https://zenodo.org/api/records/20539741")
log_msg("Zenodo record:", rec$metadata$title, "| published", rec$metadata$publication_date, "| licence", rec$metadata$license$id)
files <- data.table(fname = rec$files$key, url = rec$files$links$self)
for (i in seq_len(nrow(files))) dl(files$url[i], file.path(out, files$fname[i]), "WHO GBCI survival 2017-2021 (Zenodo)")
z <- file.path(out, files$fname[grepl("\\.zip$", files$fname)][1])
ux <- file.path(out, "unzipped")
if (!dir.exists(ux)) unzip(z, exdir = ux)
lst <- data.table(file = list.files(ux, recursive = TRUE))
lst[, bytes := file.size(file.path(ux, file))]
write_tab(lst, "who_gbci_zenodo_file_list.csv", LOG)

## WHO GHO publication of the same estimates
dl("https://ghoapi.azureedge.net/api/CANCERSURVIVAL_BREASTCANCER", file.path(out, "GHO_CANCERSURVIVAL_BREASTCANCER.json"), "WHO GHO")
g <- as.data.table(fromJSON(file.path(out, "GHO_CANCERSURVIVAL_BREASTCANCER.json"))$value)
log_msg("GHO survival rows:", nrow(g), "| spatial types:", paste(unique(g$SpatialDimType), collapse = ","),
        "| periods:", paste(unique(g$TimeDim), collapse = ","))
