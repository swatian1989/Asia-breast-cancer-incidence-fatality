###############################################################################
# 09_M2_decomposition.R - Module M2 (main analysis): mortality-gap decomposition
#  (a) log decomposition: ln(ASMR_u/ASMR_c) = ln(ASIR_u/ASIR_c) + ln(MIR_u/MIR_c)
#  (b) Das Gupta two-factor decomposition of the ASMR difference into age-specific
#      incidence and age-specific fatality (deaths/cases) effects, by age group
#  (c) second fatality measure: WHO 5-year net survival, (100-NS_u)/(100-NS_c)
#  Variants: main; GLOBOCAN high-quality mortality countries only; TUR/CYP/ISR moved to
#  Europe; Northern America and Australia/New Zealand as comparators.
#  95% UIs from the 1,000 Monte Carlo draws built in step 08.
###############################################################################
source("3_R_pipeline/_config.R"); source("3_R_pipeline/_functions.R")
mc <- readRDS(file.path(PROC, "mc_draws.rds")); G <- readRDS(file.path(PROC, "study_groups.rds"))
p <- fread(file.path(PROC, "country_panel_latest.csv")); setkey(p, iso3); P <- p[mc$cty]
cty <- mc$cty; W <- SEGI / sum(SEGI)

agg <- function(ids, hq_only = FALSE) {
  if (hq_only) ids <- intersect(ids, P[hq_mortality == TRUE, iso3])
  if (!length(ids)) return(NULL)
  i <- match(ids, cty)
  inc <- colSums(mc$INC[i, , drop = FALSE]); mor <- colSums(mc$MOR[i, , drop = FALSE]); pop <- colSums(mc$POP[i, , drop = FALSE])
  incd <- t(mc$SI[i, , drop = FALSE]) %*% mc$INC[i, , drop = FALSE]; mord <- t(mc$SM[i, , drop = FALSE]) %*% mc$MOR[i, , drop = FALSE]
  wts <- P$incidence_total[i]; k <- !is.na(P$ns[i])
  list(ids = ids, inc = inc, mor = mor, pop = pop, incd = incd, mord = mord,
       ns = if (any(k)) sum(P$ns[i][k] * wts[k]) / sum(wts[k]) else NA_real_,
       nsd = if (any(k)) colSums(mc$SN[i[k], , drop = FALSE] * wts[k]) / sum(wts[k]) else NA_real_)
}
dasgupta <- function(a, b) {               # point estimates, per age group, per 100,000 (standardised)
  Ia <- a$inc / a$pop; Ib <- b$inc / b$pop
  Fa <- ifelse(a$inc > 0, a$mor / a$inc, 0); Fb <- ifelse(b$inc > 0, b$mor / b$inc, 0)
  data.table(age_index = 0:17, inc_effect = 1e5 * W * (Ia - Ib) * (Fa + Fb) / 2, fat_effect = 1e5 * W * (Fa - Fb) * (Ia + Ib) / 2)
}
dasgupta_draws <- function(a, b) {         # totals per draw
  Ia <- sweep(a$incd, 2, a$pop, "/"); Ib <- sweep(b$incd, 2, b$pop, "/")
  Fa <- ifelse(a$incd > 0, a$mord / a$incd, 0); Fb <- ifelse(b$incd > 0, b$mord / b$incd, 0)
  list(inc = as.vector(1e5 * ((Ia - Ib) * (Fa + Fb) / 2) %*% W), fat = as.vector(1e5 * ((Fa - Fb) * (Ia + Ib) / 2) %*% W))
}
classify <- function(r_lo, r_hi) fifelse(r_hi < 1, "lower", fifelse(r_lo > 1, "higher", "similar"))

units <- c("Eastern Asia", "South-eastern Asia", "Southern Asia", "Western Asia", "Central Asia", "Asia", FOCUS_ASIA)
variants <- list(
  main = list(comp = c("Europe", "Northern Africa", "Sub-Saharan Africa", "USA", "Australia"), hq = FALSE, units = units),
  hq_mortality_only = list(comp = c("Europe", "Northern Africa", "Sub-Saharan Africa", "USA", "Australia"), hq = TRUE, units = units),
  tur_cyp_isr_in_europe = list(comp = c("Europe incl. TUR/CYP/ISR (sens.)"), hq = FALSE,
                               units = c("Western Asia excl. TUR/CYP/ISR (sens.)", "Asia")),
  nam_anz_comparators = list(comp = c("Northern America (sens.)", "Australia/New Zealand (sens.)"), hq = FALSE, units = units),
  ## extended set (added after the guideline): Canada and New Zealand as single comparators, and the
  ## African regions and the 10 African countries with most cases against every comparator and Asia
  extended_comparators = list(comp = c("Canada", "New Zealand"), hq = FALSE, units = units),
  africa = list(comp = c("Europe", "USA", "Canada", "Australia", "New Zealand", "Asia"), hq = FALSE,
                units = c("Northern Africa", "Sub-Saharan Africa", "Africa", readRDS(file.path(PROC, "focus_africa.rds")))))

res <- list(); ages <- list()
for (v in names(variants)) {
  V <- variants[[v]]
  for (u in V$units) for (cc in V$comp) {
    ids_u <- G[[u]]; if (v == "tur_cyp_isr_in_europe" && u == "Asia") ids_u <- setdiff(ids_u, SWITCH_TO_EUROPE)
    a <- agg(ids_u, V$hq); b <- agg(G[[cc]], V$hq)
    if (is.null(a) || is.null(b)) next
    asir_a <- asr_from(a$incd, a$pop); asmr_a <- asr_from(a$mord, a$pop); asir_b <- asr_from(b$incd, b$pop); asmr_b <- asr_from(b$mord, b$pop)
    r_asmr <- asmr_a / asmr_b; r_asir <- asir_a / asir_b; r_mir <- r_asmr / r_asir
    pa <- c(asr_from(a$inc, a$pop), asr_from(a$mor, a$pop)); pb <- c(asr_from(b$inc, b$pop), asr_from(b$mor, b$pop))
    dg <- dasgupta(a, b); dgd <- dasgupta_draws(a, b)
    r_fat_ns <- (100 - a$nsd) / (100 - b$nsd)
    res[[length(res) + 1]] <- data.table(
      variant = v, unit = u, comparator = cc, n_unit = length(a$ids), n_comp = length(b$ids),
      asmr_unit = pa[2], asmr_comp = pb[2], asir_unit = pa[1], asir_comp = pb[1],
      asmr_ratio = pa[2] / pb[2], asmr_ratio_lo = q025(r_asmr), asmr_ratio_hi = q975(r_asmr),
      asir_ratio = pa[1] / pb[1], asir_ratio_lo = q025(r_asir), asir_ratio_hi = q975(r_asir),
      mir_ratio = (pa[2] / pa[1]) / (pb[2] / pb[1]), mir_ratio_lo = q025(r_mir), mir_ratio_hi = q975(r_mir),
      ln_asmr = log(pa[2] / pb[2]), ln_incidence_part = log(pa[1] / pb[1]), ln_fatality_part = log((pa[2] / pa[1]) / (pb[2] / pb[1])),
      asmr_diff = pa[2] - pb[2], dg_incidence_effect = sum(dg$inc_effect), dg_inc_lo = q025(dgd$inc), dg_inc_hi = q975(dgd$inc),
      dg_fatality_effect = sum(dg$fat_effect), dg_fat_lo = q025(dgd$fat), dg_fat_hi = q975(dgd$fat),
      ns_unit = a$ns, ns_comp = b$ns, fatality_ratio_ns = (100 - a$ns) / (100 - b$ns),
      fatality_ratio_ns_lo = q025(r_fat_ns), fatality_ratio_ns_hi = q975(r_fat_ns))
    if (v == "main") ages[[length(ages) + 1]] <- dg[, `:=`(unit = u, comparator = cc)]
  }
}
res <- rbindlist(res)
res[, `:=`(mortality = classify(asmr_ratio_lo, asmr_ratio_hi), incidence = classify(asir_ratio_lo, asir_ratio_hi),
           fatality_mir = classify(mir_ratio_lo, mir_ratio_hi), fatality_ns = classify(fatality_ratio_ns_lo, fatality_ratio_ns_hi))]
res[, pattern := paste0(incidence, " incidence / ", fatality_mir, " fatality -> ", mortality, " mortality")]
res[, dg_residual := asmr_diff - dg_incidence_effect - dg_fatality_effect]
res[, mir_and_ns_agree := fatality_mir == fatality_ns]
res[nchar(unit) == 3, unit := paste0(unit, " (", P$country[match(unit, P$iso3)], ")")]
write_tab(res, "T_M2_decomposition.csv")
ages <- rbindlist(ages); ages[, age_group := AGE_LABELS[age_index + 1]]
write_tab(ages, "M2_dasgupta_by_age_main.csv")
log_msg("max |Das Gupta residual| (per 100,000):", signif(max(abs(res$dg_residual)), 3))
log_msg("MIR- and survival-based fatality classifications agree in", res[variant == "main", sum(mir_and_ns_agree)], "of", res[variant == "main", .N], "main comparisons")

## country-level agreement between MIR and (100 - net survival)
cs <- P[!is.na(ns), .(iso3, mir, fat_ns = 100 - ns, hq_mortality, ns_observed_registry)]
ag <- rbind(cs[, .(set = "all countries", n = .N, spearman = cor(mir, fat_ns, method = "spearman"))],
            cs[hq_mortality == TRUE, .(set = "high-quality mortality (GLOBOCAN 1/2a/2b)", n = .N, spearman = cor(mir, fat_ns, method = "spearman"))],
            cs[ns_observed_registry == TRUE, .(set = "observed registry survival", n = .N, spearman = cor(mir, fat_ns, method = "spearman"))])
write_tab(ag, "T_M2_mir_vs_survival_agreement.csv"); print(ag)

out <- res[variant == "main" & !grepl("\\(", unit)]
print(out[, .(unit, comparator, asmr_ratio = sprintf("%.2f", asmr_ratio), asir_ratio = sprintf("%.2f", asir_ratio),
              mir_ratio = sprintf("%.2f (%.2f-%.2f)", mir_ratio, mir_ratio_lo, mir_ratio_hi),
              dg_inc = round(dg_incidence_effect, 1), dg_fat = round(dg_fatality_effect, 1), fat_ns = sprintf("%.2f", fatality_ratio_ns))], nrows = 200)
