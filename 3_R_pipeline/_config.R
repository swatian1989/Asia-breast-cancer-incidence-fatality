###############################################################################
# _config.R - shared paths, constants and helpers
# Project: Breast cancer in Asia compared with Europe, Africa, the USA and Australia
# Every script is run with the working directory set to the project root
# ("asian comparison breast cancer"). Rules (approved guideline, section 3):
#   * database data only, latest releases; nothing typed in by hand from papers
#   * raw downloads are never modified; derived files go to 2_Data_processed
###############################################################################
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })

RAW  <- "1_Data_raw"
PROC <- "2_Data_processed"
RES  <- "4_Results"
TAB  <- file.path(RES, "tables")
FIG  <- file.path(RES, "figures")
LOG  <- file.path(RES, "logs")
for (d in c(RAW, PROC, TAB, FIG, LOG)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

SEED <- 2026
YEARS_TS <- 1990:2026                      # request every year up to 2026; sources return what exists

## GLOBOCAN 2024 (IARC Global Cancer Observatory, Cancer Today API used by the official website)
GLOBOCAN_API <- "https://canapi.iarc.who.int/api/globocan/v3/2024"
BREAST_ID    <- 20                         # GLOBOCAN cancer id for breast (ICD-10 C50)
AGE_LABELS   <- c("0-4","5-9","10-14","15-19","20-24","25-29","30-34","35-39","40-44","45-49",
                  "50-54","55-59","60-64","65-69","70-74","75-79","80-84","85+")

## Comparison design (guideline section 6)
FOCUS_ASIA <- c("CHN","IND","JPN","KOR","IDN","PAK","BGD","PHL","VNM","THA","MYS","SGP","IRN","SAU","TUR","KAZ")
COMPARATOR_COUNTRIES <- c("USA","AUS")
SWITCH_TO_EUROPE <- c("TUR","CYP","ISR")   # sensitivity analysis: WHO places these in the European Region

log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")

## Download helper: system curl with retries and resume; every file is recorded in a manifest
MANIFEST <- file.path(RAW, "download_manifest.csv")
dl <- function(url, dest, source, overwrite = FALSE) {
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(dest) && file.size(dest) > 0 && !overwrite) {
    log_msg("exists, kept:", dest)
  } else {
    ## some servers close long transfers early (curl exit 18); resume (-C -) until the file is complete
    if (file.exists(dest)) file.remove(dest)
    for (attempt in 1:20) {
      st <- system2("curl", c("-sSL", "--fail", "--http1.1", "-C", "-", "--retry", "3", "--retry-delay", "5",
                              "--max-time", "1800", "-o", shQuote(dest), shQuote(url)))
      if (st == 0 || !(st %in% c(18, 56, 92))) break
      Sys.sleep(2)
    }
    if (st != 0 || !file.exists(dest) || file.size(dest) == 0) {
      if (file.exists(dest)) file.remove(dest)
      log_msg("FAILED:", url); return(invisible(FALSE))
    }
    log_msg("downloaded:", dest, sprintf("(%.1f MB)", file.size(dest) / 1e6))
  }
  row <- data.table(source = source, url = url, file = dest, bytes = file.size(dest),
                    md5 = unname(tools::md5sum(dest)), downloaded_on = format(Sys.time(), "%Y-%m-%d %H:%M"))
  old <- if (file.exists(MANIFEST)) fread(MANIFEST, colClasses = "character") else NULL
  if (!is.null(old)) old <- old[file != dest & file.exists(file)]
  fwrite(rbind(old, row[, lapply(.SD, as.character)]), MANIFEST)
  invisible(TRUE)
}

get_json <- function(url, tries = 3) {
  for (k in seq_len(tries)) {
    r <- tryCatch(fromJSON(url, simplifyDataFrame = TRUE), error = function(e) NULL)
    if (!is.null(r)) return(r)
    Sys.sleep(3 * k)
  }
  stop("could not read ", url)
}

write_tab <- function(x, name, dir = TAB) { f <- file.path(dir, name); fwrite(x, f); log_msg("wrote", f, sprintf("(%d rows)", nrow(x))); invisible(f) }

## Country display names: countrycode short names, with UN-style fixes and ASCII apostrophes (safe for PDF fonts)
cname <- function(iso3) {
  fix <- c(XKX = "Kosovo", MMR = "Myanmar", TUR = "T\u00fcrkiye", COD = "DR Congo", COG = "Congo", CIV = "C\u00f4te d'Ivoire",
           PSE = "Palestine", CZE = "Czechia", KOR = "South Korea", PRK = "North Korea", LAO = "Laos", HKG = "Hong Kong", MAC = "Macao",
           STP = "Sao Tome and Principe", BIH = "Bosnia and Herzegovina", TTO = "Trinidad and Tobago", VCT = "Saint Vincent and the Grenadines")
  out <- suppressWarnings(countrycode::countrycode(iso3, "iso3c", "country.name", custom_match = fix))
  gsub("\u2019", "'", out)
}
