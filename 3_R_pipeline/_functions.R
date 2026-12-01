###############################################################################
# _functions.R - shared analysis functions (sourced after _config.R)
###############################################################################

## Segi-Doll world standard population (per 100,000), 18 five-year age groups: the standard used by
## GLOBOCAN for "ASR (World)". Verified in step 08 by recomputing every country's published ASR.
SEGI <- c(12000, 10000, 9000, 9000, 8000, 8000, 6000, 6000, 6000, 6000, 5000, 4000, 4000, 3000, 2000, 1000, 500, 500)

## Prespecified data-quality flags (GLOBOCAN 2024 method codes; meta/method/all):
##  incidence 1/2a/2b = national or subnational registry rates; mortality 1/2a/2b = national death-registration rates.
##  Mortality 3a/3b/3c = derived from incidence x model-based M:I ratios (the MIR is then partly a model output).
HQ_CODES <- c("1", "2a", "2b")

## Age-standardised rate (per 100,000) from age-specific counts and populations (vectors or draw x age matrices)
asr_from <- function(counts, pop, w = SEGI) {
  if (is.null(dim(counts))) return(sum(1e5 * counts / pop * w) / sum(w))
  as.vector((1e5 * sweep(counts, 2, pop, "/")) %*% w) / sum(w)
}
## Cumulative risk 0-74 (%), from age-specific rates per 100,000 (first 15 age groups)
cumrisk74 <- function(counts, pop) {
  r <- if (is.null(dim(counts))) counts[1:15] / pop[1:15] else sweep(counts[, 1:15, drop = FALSE], 2, pop[1:15], "/")
  if (is.null(dim(r))) 100 * (1 - exp(-5 * sum(r))) else 100 * (1 - exp(-5 * rowSums(r)))
}

## Monte Carlo draws -------------------------------------------------------------------------------
## Counts: log-normal around the published estimate, spread from its 95% UI; one scale factor per
## country and measure applied to all age groups (ages perfectly correlated within a country;
## countries and incidence/mortality independent - conservative for MIR).
draw_count_scale <- function(est, low, high, n, seed) {
  set.seed(seed)
  sdlog <- (log(pmax(high, est)) - log(pmax(pmin(low, est), 1e-9))) / (2 * qnorm(0.975))
  sdlog[!is.finite(sdlog) | is.na(sdlog)] <- 0
  exp(matrix(rnorm(length(est) * n), nrow = length(est)) * sdlog)          # countries x draws
}
## Survival (%): normal on the logit scale, spread from the 95% UI
draw_survival <- function(ns, lo, hi, n, seed) {
  set.seed(seed)
  lg <- function(p) qlogis(pmin(pmax(p / 100, 1e-4), 1 - 1e-4))
  sd <- (lg(hi) - lg(lo)) / (2 * qnorm(0.975)); sd[is.na(sd)] <- 0
  100 * plogis(lg(ns) + matrix(rnorm(length(ns) * n), nrow = length(ns)) * sd)   # countries x draws
}
ui <- function(x, digits = 2) sprintf(paste0("%.", digits, "f (%.", digits, "f to %.", digits, "f)"),
                                      median(x, na.rm = TRUE), quantile(x, 0.025, na.rm = TRUE), quantile(x, 0.975, na.rm = TRUE))
q025 <- function(x) unname(quantile(x, 0.025, na.rm = TRUE)); q975 <- function(x) unname(quantile(x, 0.975, na.rm = TRUE))
