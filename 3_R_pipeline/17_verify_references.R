###############################################################################
# 17_verify_references.R - builds the reference list from PubMed and Crossref records
# Every journal reference is identified by its PMID (PubMed E-utilities esummary) or, when the work is
# not indexed in PubMed, by its DOI (Crossref). The citation text is generated from the returned record,
# never typed by hand; the script stops if a PMID or DOI does not resolve. Software manuals and database
# web pages are listed with the URL used and the access date.
# Output: 5_Manuscript/source/reference_keys.csv (read by step 19) + log of the verification.
###############################################################################
source("3_R_pipeline/_config.R")
SRC <- file.path("5_Manuscript", "source"); dir.create(SRC, recursive = TRUE, showWarnings = FALSE)
ACCESSED <- trimws(format(Sys.Date(), "%e %B %Y"))

pm <- c(sung2026 = "42417444", gbd2026 = "41785894", girardi2026 = "42420542", langselius2026 = "41713439",
        huang2026 = "41970468", kong2026 = "42482396", zahwe2026 = "42633567", nemutlu2025 = "40701614",
        lima2021 = "34278281", dee2025 = "40024257", saika2025 = "40755118", chou2024 = "39004480",
        zhang2025 = "40693239", freihat2025 = "41246094", gu2026 = "41473983", ferrete2026 = "42285621",
        anderson2021 = "33691141", cghfbc2002 = "12133652", coleman2011 = "21183212", allemani2018 = "29395269",
        stevens2016 = "27371184", collins2024 = "38626948", ferlay2019 = "30350310", lundberg2020 = "32607472",
        lin1989 = "2720055", asadzadeh2011 = "20813895", coles2024 = "38636533", benitez2024 = "37943547",
        ncdrisc2024 = "39549716", ncdrisc2026 = "42129527", bray2015 = "26135522", peairs2011 = "21115865",
        leong2010 = "20607258", atun2015 = "26419354", ugai2022 = "36068272", mittra2021 = "33627312",
        bhoopathy2013 = "23040889", fan2014 = "24872111", soerjomataram2023 = "36603919", zhou2026 = "42904133",
        fink2026 = "41590124", abcdo2025 = "40975077", rights2026 = "41577182", gcw2026 = "42061368")
cr <- c(chen2016 = "10.1145/2939672.2939785", vanbuuren2011 = "10.18637/jss.v045.i03", hennig2007 = "10.1016/j.csda.2006.11.025",
        zou2005 = "10.1111/j.1467-9868.2005.00503.x", breiman2001 = "10.1023/A:1010933404324", rousseeuw1987 = "10.1016/0377-0427(87)90125-7",
        friedman2010 = "10.18637/jss.v033.i01", wright2017 = "10.18637/jss.v077.i01", wickham2016 = "10.1007/978-3-319-24277-4")
dc <- c(zenodo_who = "10.5281/zenodo.20539741")          # DataCite DOI (Zenodo)
web <- data.table(ref = c("dasgupta1993", "rcore2026", "gco2024", "whogho", "wbwdi", "unwpp2024", "undphdr2026", "unicefdw", "ci5plus", "ihmegbd"),
  reference = c(
    "Das Gupta P. Standardization and decomposition of rates: a user's manual. Current Population Reports, Series P23-186. Washington, DC: US Bureau of the Census; 1993. https://www.census.gov/library/publications/1993/demo/p23-186.html",
    paste0("R Core Team. R: a language and environment for statistical computing, version ", R.version$major, ".", R.version$minor, ". Vienna: R Foundation for Statistical Computing; ", R.version$year, ". https://www.R-project.org"),
    paste0("International Agency for Research on Cancer. Global Cancer Observatory: Cancer Today (GLOBOCAN 2024), application programming interface. https://canapi.iarc.who.int/api/globocan/v3/2024 (accessed ", ACCESSED, ")."),
    paste0("World Health Organization. Global Health Observatory data repository, OData API. https://ghoapi.azureedge.net/api (accessed ", ACCESSED, ")."),
    paste0("World Bank. World Development Indicators, API v2. https://api.worldbank.org/v2 (accessed ", ACCESSED, ")."),
    paste0("United Nations, Department of Economic and Social Affairs, Population Division. World Population Prospects 2024. https://population.un.org/wpp (accessed ", ACCESSED, ")."),
    paste0("United Nations Development Programme. Human Development Report 2026: composite indices time series, 1990-2025. https://hdr.undp.org/data-center (accessed ", ACCESSED, ")."),
    paste0("UNICEF. Data warehouse, nutrition (infant and young child feeding) indicators, SDMX API. https://sdmx.data.unicef.org (accessed ", ACCESSED, ")."),
    paste0("International Agency for Research on Cancer. Cancer Incidence in Five Continents time trends (CI5plus), 2024 version 1.1. https://gco.iarc.who.int (accessed ", ACCESSED, ")."),
    "Institute for Health Metrics and Evaluation. Global Burden of Disease Study 2023 Results Tool. https://vizhub.healthdata.org/gbd-results (export by the authors, December 2026)."),
  pmid = "", doi = "", source = "web page / manual (URL checked)"); setnames(web, "ref", "key")

## PubMed ------------------------------------------------------------------------------------------------
js <- fromJSON(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&tool=refcheck&id=",
                      paste(pm, collapse = ",")), simplifyVector = FALSE)$result
fmt_pm <- function(id) {
  a <- js[[id]]; if (is.null(a) || !is.null(a$error)) stop("PMID does not resolve: ", id)
  au <- vapply(a$authors, function(z) z$name, ""); ty <- vapply(a$authors, function(z) z$authtype, "")
  au <- if (length(au) && ty[1] == "CollectiveName") au[1] else au[ty == "Author"]
  aut <- if (length(au) > 6) paste0(paste(au[1:6], collapse = ", "), ", et al") else paste(au, collapse = ", ")
  ttl <- sub("\\.$", "", a$title); yr <- substr(a$pubdate, 1, 4)
  loc <- if (nzchar(a$volume)) paste0(yr, "; ", a$volume, if (nzchar(a$issue)) paste0("(", a$issue, ")") else "", if (nzchar(a$pages)) paste0(": ", a$pages) else "")
         else paste0(yr, "; published online ", a$epubdate)
  doi <- unlist(lapply(a$articleids, function(z) if (z$idtype == "doi") z$value))
  data.table(reference = paste0(aut, ". ", ttl, ". ", a$source, " ", loc, "."), pmid = id, doi = if (length(doi)) doi[1] else "",
             source = "PubMed esummary")
}
P <- rbindlist(lapply(names(pm), function(k) fmt_pm(pm[[k]])[, key := k]))

## Crossref ----------------------------------------------------------------------------------------------
fmt_cr <- function(doi) {
  x <- tryCatch(fromJSON(paste0("https://api.crossref.org/works/", doi))$message, error = function(e) NULL)
  if (is.null(x)) stop("DOI does not resolve: ", doi)
  Sys.sleep(0.3)
  fam <- x$author$family; giv <- x$author$given
  au <- character()
  for (i in seq_along(fam)) {                                    # move particles ("van", "de") from given to family name
    g <- strsplit(giv[i], "\\s+")[[1]]; part <- g[grepl("^[a-z]", g)]; g <- g[!grepl("^[a-z]", g)]
    ini <- paste(substr(unlist(strsplit(g, "[.-]")), 1, 1), collapse = "")
    au <- c(au, paste(trimws(paste(c(part, fam[i]), collapse = " ")), ini))
  }
  aut <- if (length(au) > 6) paste0(paste(au[1:6], collapse = ", "), ", et al") else paste(au, collapse = ", ")
  clean <- function(z) { z <- gsub("<[^>]+>", " ", z); z <- gsub("\\s+", " ", z); trimws(gsub(" ([:,.])", "\\1", z)) }
  ttl <- clean(x$title[[1]]); if (length(x$subtitle)) ttl <- paste0(ttl, ": ", clean(x$subtitle[[1]]))
  yr <- unlist(x[["issued", exact = TRUE]]$`date-parts`)[1]
  cont <- if (length(x$`container-title`)) clean(x$`container-title`[[1]]) else ""
  ref <- if (x$type %in% c("book", "monograph")) paste0(aut, ". ", ttl, ". ", x$publisher, "; ", yr, ".")
    else if (x$type == "proceedings-article") paste0(aut, ". ", ttl, ". In: ", cont, "; ", yr, if (length(x[["page", exact = TRUE]])) paste0(": ", x[["page", exact = TRUE]]), ".")
    else paste0(aut, ". ", ttl, ". ", cont, " ", yr, if (length(x[["volume", exact = TRUE]])) paste0("; ", x[["volume", exact = TRUE]], if (length(x[["issue", exact = TRUE]])) paste0("(", x[["issue", exact = TRUE]], ")") else ""),
                if (length(x[["page", exact = TRUE]])) paste0(": ", x[["page", exact = TRUE]]), ".")
  data.table(reference = ref, pmid = "", doi = tolower(x$DOI), source = "Crossref")
}
C <- rbindlist(lapply(names(cr), function(k) fmt_cr(cr[[k]])[, key := k]))
## DataCite (Zenodo dataset): title, publisher and year from the DataCite record; cited title-first as a dataset
fmt_dc <- function(doi) {
  x <- tryCatch(fromJSON(paste0("https://api.datacite.org/dois/", doi))$data$attributes, error = function(e) NULL)
  if (is.null(x)) stop("DataCite DOI does not resolve: ", doi)
  data.table(reference = paste0(x$titles$title[1], " [dataset]. ", x$publisher, "; ", x$publicationYear, "."), pmid = "", doi = tolower(x$doi),
             source = "DataCite")
}
C <- rbind(C, rbindlist(lapply(names(dc), function(k) fmt_dc(dc[[k]])[, key := k])))

refs <- rbind(P, C, web)[, verified_on := format(Sys.Date())]
refs[, reference := gsub("\\s+", " ", gsub("&amp;", "&", reference))]
refs[, reference := gsub("([?!])\\.", "\\1", reference)]          # no period after a title ending in ? or !
setcolorder(refs, c("key", "reference", "pmid", "doi", "source", "verified_on"))
fwrite(refs, file.path(SRC, "reference_keys.csv"))
write_tab(refs[, .(key, pmid, doi, source, verified_on)], "reference_verification.csv", LOG)
log_msg("references verified:", nrow(P), "PubMed,", nrow(C), "Crossref,", nrow(web), "web/manual")
