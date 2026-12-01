###############################################################################
# 14_figures_main.R - main figures 1-8 at Q1 journal specification (see _fig_style.R)
# Every number shown is read from the result tables written by steps 06-13.
###############################################################################
source("3_R_pipeline/_config.R"); source("3_R_pipeline/_functions.R"); source("3_R_pipeline/_fig_style.R")
suppressPackageStartupMessages({ library(sf); library(rnaturalearth); library(ggbeeswarm) })
OUT <- file.path(FIG, "main")
unlink(list.files(OUT, full.names = TRUE))                     # figures are fully regenerated each run
pnl <- fread(file.path(PROC, "country_panel_latest.csv"))
cov <- fread(file.path(TAB, "T_coverage_by_study_group.csv"))
mc <- readRDS(file.path(PROC, "mc_draws.rds")); G <- readRDS(file.path(PROC, "study_groups.rds"))

## Figure 1. Study design ------------------------------------------------------------------------------
n_glob <- pnl[!is.na(incidence_asr), .N]; n_ns <- pnl[!is.na(ns), .N]; n_obs <- pnl[ns_observed_registry == TRUE, .N]
n_ci5 <- nrow(fread(file.path(PROC, "ci5plus_breast_registry_coverage.csv"))); n_hq <- pnl[hq_mortality == TRUE, .N]
gbd_full <- length(list.files(file.path(RAW, "gbd2023"), pattern = "\\.zip$")) > 1
src <- data.table(y = 7:1, lab = c(
  sprintf("GLOBOCAN 2024 (IARC)\nincidence, mortality, prevalence; %d countries; 18 age groups", n_glob),
  sprintf("WHO 5-year net survival, 2017-2021\n%d countries (%d with observed registry data)", n_ns, n_obs),
  "GBD 2023 (IHME)\nall-ages cases and deaths (agreement check)",
  sprintf("IARC CI5plus\nobserved registry incidence, %d countries", n_ci5),
  "WHO GHO + World Bank WDI\nhealth system, spending, alcohol, activity, tobacco",
  "UN WPP 2024 + UNDP HDR 2026\nfertility, age at childbearing, HDI, gender inequality",
  "NCD-RisC + UNICEF\nobesity, diabetes, breastfeeding"))
mods <- data.table(y = 8:1, lab = c("M1  Burden atlas and database agreement", "M2  Mortality gap = incidence x fatality",
  "M3  Avoidable deaths, five survival benchmarks", "M4  Early onset (age-specific; CI5plus trends)",
  "M5  Risk-factor and reproductive transition", "M6  Determinants of fatality (explainable ML)",
  "M7  Country archetypes (clustering)", "M8  Trends 1990-2023 and WHO 2.5% target"),
  pending = c(FALSE, FALSE, FALSE, FALSE, !gbd_full, FALSE, FALSE, !gbd_full))
sy <- function(y) 0.6 + (y - 1) * 1.22; my <- function(y) 0.45 + (y - 1) * 1.07
f1 <- ggplot() +
  geom_rect(data = src, aes(xmin = 0, xmax = 6.2, ymin = sy(y) - 0.5, ymax = sy(y) + 0.5), fill = SEQ[1], colour = NA) +
  geom_text(data = src, aes(x = 0.15, y = sy(y), label = lab), hjust = 0, size = 2.05, lineheight = 0.95, colour = INK, family = FONT) +
  geom_rect(aes(xmin = 7.0, xmax = 11.3, ymin = 1.3, ymax = 7.9), fill = "#f9f9f9", colour = AXIS, linewidth = 0.3) +
  annotate("text", x = 9.15, y = 7.5, label = "Harmonisation", fontface = "bold", size = 2.4, colour = INK, family = FONT) +
  annotate("text", x = 7.2, y = 4.55, hjust = 0, size = 2.05, lineheight = 1.05, colour = INK, family = FONT, label = paste0(
    "Country panel, ISO3 codes,\nUN M49 study groups\n\n",
    "Asia (5 sub-regions, 16 focus\ncountries) vs Europe, Northern and\nSub-Saharan Africa (10 focus countries),\nUSA, Canada, Australia, New Zealand\n\n",
    sprintf("Data-quality flags: %d countries with\ndeath-registration mortality;\n%d with observed survival\n\n", n_hq, n_obs),
    "Segi age standardisation\n(validated against GLOBOCAN)\n\nMonte Carlo uncertainty\n(1,000 draws)")) +
  geom_rect(data = mods, aes(xmin = 12.0, xmax = 18.2, ymin = my(y) - 0.42, ymax = my(y) + 0.42, linetype = pending),
            fill = "white", colour = C1, linewidth = 0.35) +
  geom_text(data = mods, aes(x = 12.25, y = my(y), label = paste0(lab, ifelse(pending, " (reported separately)", ""))),
            hjust = 0, size = 2.05, colour = INK, family = FONT) +
  annotate("segment", x = 6.3, xend = 6.9, y = 4.55, yend = 4.55, arrow = arrow(length = unit(1.4, "mm"), type = "closed"), colour = INK2, linewidth = 0.4) +
  annotate("segment", x = 11.4, xend = 12.0, y = 4.55, yend = 4.55, arrow = arrow(length = unit(1.4, "mm"), type = "closed"), colour = INK2, linewidth = 0.4) +
  annotate("text", x = c(3.1, 9.15, 15.1), y = 9.25, label = c("Public databases (latest releases)", "", "Analysis modules"),
           fontface = "bold", size = 2.5, colour = INK, family = FONT) +
  scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"), guide = "none") +
  coord_cartesian(xlim = c(0, 18.4), ylim = c(0, 9.5), expand = FALSE) + theme_void()
save_q1(f1, "Figure1_study_design", W2, 100 * MM, OUT)

## Figure 2. Maps --------------------------------------------------------------------------------------
world <- ne_countries(scale = "medium", returnclass = "sf")
world$iso3 <- ifelse(world$iso_a3 == "-99", world$adm0_a3, world$iso_a3)
world <- st_transform(world[world$continent != "Antarctica", ], "+proj=robin")
mapdat <- merge(world, pnl[, .(iso3, incidence_asr, mortality_asr, mir, ns)], by = "iso3", all.x = TRUE)
map_panel <- function(var, head, breaks, labs) {
  mapdat$bin <- cut(mapdat[[var]], breaks = breaks, labels = labs, include.lowest = TRUE, right = FALSE)
  ggplot(mapdat) + geom_sf(aes(fill = bin), colour = "white", linewidth = 0.05) +
    scale_fill_manual(values = SEQ[2:7][seq_along(labs)], na.value = GRID, na.translate = FALSE, drop = FALSE) +
    labs(subtitle = head) + theme_void(base_size = 7, base_family = FONT) +
    theme(legend.position = "bottom", legend.title = element_blank(), legend.key.size = unit(2.6, "mm"),
          legend.text = element_text(colour = INK2, size = 6), plot.subtitle = element_text(colour = INK, size = 7, margin = margin(b = 2)),
          plot.margin = margin(2, 2, 2, 2)) + guides(fill = guide_legend(nrow = 1))
}
f2 <- (map_panel("incidence_asr", "Incidence, age-standardised per 100,000 (GLOBOCAN 2024)", c(0, 30, 45, 60, 80, 200), c("<30", "30-44", "45-59", "60-79", ">=80")) |
       map_panel("mortality_asr", "Mortality, age-standardised per 100,000 (GLOBOCAN 2024)", c(0, 8, 11, 14, 18, 60), c("<8", "8-10", "11-13", "14-17", ">=18"))) /
      (map_panel("mir", "Mortality-to-incidence ratio", c(0, 0.15, 0.25, 0.35, 0.45, 2), c("<0.15", "0.15-0.24", "0.25-0.34", "0.35-0.44", ">=0.45")) |
       map_panel("ns", "5-year net survival, % (WHO, diagnosed 2017-2021)", c(0, 50, 65, 75, 85, 101), c("<50", "50-64", "65-74", "75-84", ">=85")))
f2 <- add_tags(f2)
save_q1(f2, "Figure2_global_burden_maps", W2, 112 * MM, OUT)

## Figure 3. Decomposition --------------------------------------------------------------------------
m2 <- fread(file.path(TAB, "T_M2_decomposition.csv"))[variant == "main" & !grepl("\\(", unit)]
lvl_u <- rev(c("Asia", "Eastern Asia", "South-eastern Asia", "Southern Asia", "Western Asia", "Central Asia"))
lvl_c <- c("Europe", "Northern Africa", "Sub-Saharan Africa", "USA", "Australia")
long <- rbind(m2[, .(unit, comparator, part = "Incidence ratio", ratio = asir_ratio)], m2[, .(unit, comparator, part = "Fatality ratio (MIR)", ratio = mir_ratio)])
long[, `:=`(unit = factor(unit, lvl_u), comparator = factor(comparator, lvl_c), part = factor(part, c("Incidence ratio", "Fatality ratio (MIR)")))]
long[, y := as.numeric(unit) + fifelse(part == "Incidence ratio", 0.17, -0.17)]
net <- m2[, .(unit = factor(unit, lvl_u), comparator = factor(comparator, lvl_c), ratio = asmr_ratio, lo = asmr_ratio_lo, hi = asmr_ratio_hi)]
f3a <- ggplot() + geom_vline(xintercept = 1, colour = AXIS, linewidth = 0.35) +
  geom_segment(data = long, aes(x = 1, xend = ratio, y = y, yend = y, colour = part), linewidth = 1.9, lineend = "round") +
  geom_errorbar(data = net, aes(xmin = lo, xmax = hi, y = as.numeric(unit)), width = 0, orientation = "y", colour = INK, linewidth = 0.35) +
  geom_point(data = net, aes(x = ratio, y = as.numeric(unit), shape = "Mortality ratio (ASMR), 95% UI"), size = 1.6, colour = INK, fill = "white", stroke = 0.6) +
  facet_grid(. ~ comparator) +
  scale_x_continuous(trans = "log2", breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4")) +
  scale_y_continuous(breaks = seq_along(lvl_u), labels = lvl_u, expand = expansion(add = 0.5)) +
  scale_colour_manual(values = c("Incidence ratio" = C1, "Fatality ratio (MIR)" = C2)) + scale_shape_manual(values = c("Mortality ratio (ASMR), 95% UI" = 21)) +
  labs(x = "Ratio, Asian region / comparator (log scale)", y = NULL) + theme_q1() + theme(panel.spacing.x = unit(4, "mm"))
dg <- fread(file.path(TAB, "M2_dasgupta_by_age_main.csv"))[unit == "Asia" & comparator %in% c("Europe", "USA", "Australia") & age_index >= 4]
dgl <- rbind(dg[, .(comparator, age_group, age_index, part = "Incidence effect", v = inc_effect)], dg[, .(comparator, age_group, age_index, part = "Fatality effect", v = fat_effect)])
dgl[, `:=`(age_group = factor(age_group, AGE_LABELS), comparator = factor(comparator, c("Europe", "USA", "Australia")), part = factor(part, c("Incidence effect", "Fatality effect")))]
dgn <- dg[, .(comparator = factor(comparator, c("Europe", "USA", "Australia")), age_group = factor(age_group, AGE_LABELS), net = inc_effect + fat_effect)]
f3b <- ggplot(dgl, aes(x = age_group, y = v)) + geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.35) +
  geom_col(aes(fill = part), width = 0.72, position = "stack") +
  geom_point(data = dgn, aes(y = net, shape = "Net difference"), size = 1.2, colour = INK, fill = "white", stroke = 0.5) +
  facet_grid(. ~ comparator, labeller = labeller(comparator = function(x) paste("Asia vs", x))) +
  scale_fill_manual(values = c("Incidence effect" = C1, "Fatality effect" = C2)) + scale_shape_manual(values = c("Net difference" = 21)) +
  labs(x = "Age group (years)", y = "Contribution to ASMR difference\n(deaths per 100,000)") +
  theme_q1(grid_x = FALSE, grid_y = TRUE) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.5))
f3 <- add_tags((f3a / f3b) + plot_layout(heights = c(1.25, 1)))
save_q1(f3, "Figure3_mortality_gap_decomposition", W2, 150 * MM, OUT)

## Figure 4. Avoidable deaths ---------------------------------------------------------------------------
m3 <- fread(file.path(TAB, "T_M3_avoidable_deaths.csv")); bm <- fread(file.path(TAB, "T_M3_benchmarks.csv"))
bar_panel <- function(d) ggplot(d, aes(y = unit, x = avoidable_deaths_5y / 1000)) +
  geom_col(fill = C1, width = 0.66) +
  geom_errorbar(aes(xmin = avoidable_lo / 1000, xmax = avoidable_hi / 1000), width = 0, orientation = "y", colour = INK, linewidth = 0.3) +
  geom_text(aes(x = avoidable_hi / 1000, label = sprintf(" %.0f%%", pct_of_expected)), hjust = 0, size = 2, colour = INK2, family = FONT) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.16))) + labs(x = "Avoidable deaths within 5 years (thousands)", y = NULL) + theme_q1()
a <- m3[benchmark == "Best-in-Asia" & unit %in% c("Eastern Asia", "South-eastern Asia", "Southern Asia", "Western Asia", "Central Asia")]
a[, unit := factor(unit, a[order(avoidable_deaths_5y), unit])]
b <- m3[benchmark == "Best-in-Asia" & substr(unit, 1, 3) %in% FOCUS_ASIA & grepl("^[A-Z]{3} \\(", unit) & avoidable_deaths_5y > 0][, unit := short_unit(unit)]
b[, unit := factor(unit, b[order(avoidable_deaths_5y), unit])]
cc <- merge(m3[unit == "Asia"], bm, by = "benchmark")
cc[, lab := sprintf("%s (%.1f%%)", sub(" \\(sens\\.\\)", "*", sub("Best-in-Asia excl. TUR/CYP/ISR", "Japan, Korea, Singapore", benchmark)), survival)]
cc[, lab := factor(lab, cc[order(avoidable_deaths_5y), lab])]
f4c <- ggplot(cc, aes(y = lab, x = avoidable_deaths_5y / 1000)) +
  geom_errorbar(aes(xmin = avoidable_lo / 1000, xmax = avoidable_hi / 1000), width = 0, orientation = "y", colour = INK, linewidth = 0.35) +
  geom_point(size = 1.8, colour = C1) + scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Avoidable deaths in Asia (thousands), by survival benchmark", y = NULL) + theme_q1()
f4 <- add_tags((bar_panel(a) / f4c) + plot_layout(heights = c(1.1, 1)) | bar_panel(b))
save_q1(f4, "Figure4_avoidable_deaths", W2, 105 * MM, OUT)

## Figure 5. Early onset ----------------------------------------------------------------------------------
grp4 <- c("Asia", "Europe", "USA", "Australia"); cols4 <- setNames(c(C1, C2, C3, C4), grp4)
ag <- rbindlist(lapply(grp4, function(g) { i <- match(G[[g]], mc$cty)
  data.table(group = g, age_index = 0:17, inc = colSums(mc$INC[i, , drop = FALSE]), mor = colSums(mc$MOR[i, , drop = FALSE]), pop = colSums(mc$POP[i, , drop = FALSE])) }))
## curves start at 25-29: Australia has 0 cases at 20-24 in GLOBOCAN 2024 (undefined on a log scale / for MIR)
ag <- ag[age_index >= 5][, `:=`(rate = 1e5 * inc / pop, mir = mor / inc, age = factor(AGE_LABELS[age_index + 1], AGE_LABELS), group = factor(group, grp4))]
endlab <- function(d, yv) d[age_index == max(age_index)][, .(group, age, y = get(yv))]
line_panel <- function(yv, ylab, logy) {
  p <- ggplot(ag, aes(x = age, y = .data[[yv]], colour = group, group = group)) + geom_line(linewidth = 0.6) + geom_point(size = 0.9) +
    geom_text_repel(data = endlab(ag, yv), aes(y = y, label = group), direction = "y", hjust = 0, nudge_x = 0.6, size = 2.2,
                    colour = INK, segment.colour = NA, family = FONT, show.legend = FALSE) +
    scale_colour_manual(values = cols4) + scale_x_discrete(expand = expansion(add = c(0.4, 2.6))) +
    labs(x = "Age group (years)", y = ylab) + theme_q1(grid_x = FALSE, grid_y = TRUE) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.5), legend.position = "none")
  if (logy) p + scale_y_log10() else p
}
ap <- fread(file.path(TAB, "T_M4_ci5plus_apc_by_country.csv"))
NAO <- "USA, Canada, Australia, NZ"
ap[, grp := fcase(study_block == "Asia", "Asia", study_block == "Europe", "Europe", iso3 %in% c("USA", "CAN", "AUS", "NZL"), NAO,
                  study_block == "Africa", "Africa", default = "Other")]
ap <- ap[grp != "Other"][, grp := factor(grp, c("Asia", "Europe", "Africa", NAO))]
f5c <- ggplot(ap, aes(x = `apc_20-49`, y = `apc_50-74`, colour = grp)) +
  geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.3) + geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, colour = AXIS, linetype = "22", linewidth = 0.3) +
  geom_point(size = 1.5, alpha = 0.95) +
  geom_text_repel(data = ap[grp != "Europe"], aes(label = country), size = 2, family = FONT, colour = INK, show.legend = FALSE, segment.colour = AXIS,
                  segment.size = 0.25, min.segment.length = 0, max.overlaps = 40, seed = SEED) +
  scale_colour_manual(values = setNames(c(C1, C2, NEUTRAL, C3), c("Asia", "Europe", "Africa", NAO))) +
  labs(x = "Annual % change in incidence, ages 20-49", y = "Annual % change, ages 50-74") + theme_q1(grid_y = TRUE)
f5 <- ((line_panel("rate", "Incidence per 100,000 (log scale)", TRUE) | line_panel("mir", "Mortality-to-incidence ratio", FALSE)) / f5c) +
  plot_layout(heights = c(1, 1.15)); f5 <- add_tags(f5)
save_q1(f5, "Figure5_early_onset", W2, 165 * MM, OUT)

## Figure 6. Determinants ---------------------------------------------------------------------------------
fi <- fread(file.path(TAB, "T_M6_feature_importance.csv"))[grepl("^primary", set)]
sv <- fread(file.path(TAB, "M6_shap_values_by_country.csv"))[grepl("^primary", set)]
bee <- function(oc, xl) {
  top <- fi[outcome == oc][order(shap_rank)][1:8]
  d <- merge(sv[outcome == oc & feature %in% top$feature], top[, .(feature, label, shap_rank)], by = "feature")
  d[, label := factor(label, rev(top$label))]
  ggplot(d, aes(x = shap, y = label, colour = value_pct)) + geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.3) +
    geom_quasirandom(size = 0.75, width = 0.32, orientation = "y", alpha = 0.95) +
    scale_colour_gradient(low = SEQ_ORD[1], high = SEQ_ORD[2], breaks = c(0.05, 0.95), labels = c("low", "high"), name = "Feature value") +
    labs(x = xl, y = NULL) + theme_q1() +
    theme(legend.title = element_text(colour = INK2, size = 6.5), legend.key.width = unit(5, "mm"), legend.key.height = unit(2, "mm"))
}
perf <- fread(file.path(TAB, "T_M6_model_performance.csv"))[model != "null"]
perf[, `:=`(model = factor(c(enet = "Elastic net", rf = "Random forest", xgb = "XGBoost")[model], c("XGBoost", "Random forest", "Elastic net")),
            outcome = factor(c(mir = "Fatality (MIR)", ns = "5-year survival")[outcome], c("Fatality (MIR)", "5-year survival")),
            sett = fifelse(grepl("^primary", set), "Observed-data countries (primary)", "All countries (sensitivity)"))]
f6c <- ggplot(perf, aes(x = r2_mean, y = model, colour = sett)) +
  geom_errorbar(aes(xmin = r2_mean - r2_sd, xmax = r2_mean + r2_sd), width = 0, orientation = "y", linewidth = 0.35, position = position_dodge(width = 0.5)) +
  geom_point(size = 1.6, position = position_dodge(width = 0.5)) + facet_grid(. ~ outcome) +
  scale_colour_manual(values = c("Observed-data countries (primary)" = C1, "All countries (sensitivity)" = C2),
                      breaks = c("Observed-data countries (primary)", "All countries (sensitivity)")) +
  scale_x_continuous(limits = c(0.4, 1), breaks = seq(0.4, 1, 0.2)) + labs(x = expression("Cross-validated" ~ R^2 ~ "(mean" %+-% "SD)"), y = NULL) +
  theme_q1() + guides(colour = guide_legend(nrow = 2))
fr <- fread(file.path(TAB, "T_M6_survival_vs_spending_residuals.csv"))[order(log_health_exp)]
fr[, asia := fifelse(study_block == "Asia", "Asian country", "Other country")]
f6d <- ggplot(fr, aes(x = exp(log_health_exp), y = ns)) + geom_line(aes(y = expected_ns), colour = INK, linewidth = 0.5) +
  geom_point(aes(colour = asia), size = 1.3) +
  geom_text_repel(data = fr[asia == "Asian country"], aes(label = country), size = 1.8, family = FONT, colour = INK, segment.colour = AXIS,
                  segment.size = 0.25, min.segment.length = 0, max.overlaps = 50, box.padding = 0.35, point.padding = 0.15, force = 3, seed = SEED) +
  scale_colour_manual(values = c("Asian country" = C1, "Other country" = NEUTRAL)) +
  scale_x_log10(labels = label_dollar(accuracy = 1, big.mark = ",")) +
  labs(x = "Health spending per capita, PPP int$ (log scale)", y = "5-year net survival (%)") + theme_q1(grid_y = TRUE)
f6 <- add_tags((bee("mir", "SHAP value (effect on MIR)") | bee("ns", "SHAP value (effect on survival, % points)")) / (f6c | f6d))
save_q1(f6, "Figure6_determinants_of_fatality", W2, 150 * MM, OUT)

## Figure 7. Archetypes ------------------------------------------------------------------------------------
cm <- fread(file.path(TAB, "M7_cluster_membership.csv")); pr <- fread(file.path(TAB, "T_M7_cluster_profiles.csv"))
nm <- setNames(sprintf("%s: survival %.0f%%, MIR %.2f (n = %d)", pr$archetype, pr$ns, pr$mir, pr$n), pr$archetype)
cm[, `:=`(arch = factor(nm[archetype], nm[c("A1", "A2", "A3")]), asia = fifelse(study_block == "Asia", "Asian country", "Other country"))]
lab <- cm[iso3 %in% c(FOCUS_ASIA, "USA", "AUS")]
f7a <- ggplot(cm, aes(pc1, pc2)) + geom_hline(yintercept = 0, colour = GRID) + geom_vline(xintercept = 0, colour = GRID) +
  geom_point(aes(colour = arch, shape = asia), size = 1.4, stroke = 0.5) +
  geom_text_repel(data = lab, aes(label = country), size = 2, family = FONT, colour = INK, max.overlaps = 40, segment.colour = AXIS,
                  segment.size = 0.25, min.segment.length = 0, seed = SEED) +
  scale_colour_manual(values = setNames(c(C1, C2, C3), levels(cm$arch))) + scale_shape_manual(values = c("Asian country" = 16, "Other country" = 1)) +
  labs(x = "Principal component 1", y = "Principal component 2") + theme_q1(grid_x = FALSE) + guides(colour = guide_legend(nrow = 3), shape = guide_legend(nrow = 2))
zl <- fread(file.path(TAB, "M7_standardised_profiles.csv")); ld <- fread(file.path(TAB, "M7_pca_loadings.csv"))
zl <- merge(zl, cm[, .(iso3, country, study_group, archetype)], by = "iso3")
CMP <- c("USA", "CAN", "AUS", "NZL")
medrows <- c("Europe (median)", "Northern Africa (median)", "Sub-Saharan Africa (median)")
rows <- rbind(zl[iso3 %in% c(FOCUS_ASIA, CMP), .(row = paste0(country, "  [", archetype, "]"), variable, z, ord = 1)],
              zl[study_group == "Europe", .(row = medrows[1], z = median(z), ord = 2), by = variable],
              zl[study_group == "Northern Africa", .(row = medrows[2], z = median(z), ord = 2), by = variable],
              zl[study_group == "Sub-Saharan Africa", .(row = medrows[3], z = median(z), ord = 2), by = variable], fill = TRUE)
ordr <- unique(rbind(zl[iso3 %in% c(FOCUS_ASIA, CMP) & variable == "ns", .(row = paste0(country, "  [", archetype, "]"), k = archetype, z)][order(k, -z)][, .(row)],
                     data.table(row = medrows)))$row
rows[, `:=`(row = factor(row, rev(ordr)), variable = factor(ld$label[match(variable, ld$variable)], ld$label))]
f7b <- ggplot(rows, aes(x = variable, y = row, fill = pmax(pmin(z, 2.5), -2.5))) + geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = DIV[["low"]], mid = DIV[["mid"]], high = DIV[["high"]], midpoint = 0, limits = c(-2.5, 2.5), name = "z-score") +
  scale_x_discrete(position = "top") + labs(x = NULL, y = NULL) + theme_q1(grid_x = FALSE) +
  theme(axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 6), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "right", legend.title = element_text(colour = INK2, size = 6.5), legend.key.height = unit(6, "mm"), legend.key.width = unit(2.5, "mm"))
f7 <- add_tags((f7a / f7b) + plot_layout(heights = c(1, 1.15)))
save_q1(f7, "Figure7_country_archetypes", W2, 215 * MM, OUT)

## Figure 8. Africa and the extended comparator set ----------------------------------------------------------
FA <- readRDS(file.path(PROC, "focus_africa.rds"))
m2x <- fread(file.path(TAB, "T_M2_decomposition.csv"))
cty_rows <- rbind(m2x[variant == "main" & comparator == "USA" & substr(unit, 1, 3) %in% FOCUS_ASIA][, cont := "Asian focus country"],
                  m2x[variant == "africa" & comparator == "USA" & substr(unit, 1, 3) %in% FA][, cont := "African focus country"])
cty_rows[, `:=`(lab = short_unit(unit), cont = factor(cont, c("Asian focus country", "African focus country")))]
f8a <- ggplot(cty_rows, aes(x = asir_ratio, y = mir_ratio)) +
  geom_abline(intercept = 0, slope = -1, colour = INK2, linetype = "22", linewidth = 0.35) +
  geom_hline(yintercept = 1, colour = AXIS, linewidth = 0.3) + geom_vline(xintercept = 1, colour = AXIS, linewidth = 0.3) +
  geom_errorbar(aes(ymin = mir_ratio_lo, ymax = mir_ratio_hi, colour = cont), width = 0, linewidth = 0.3, alpha = 0.6) +
  geom_point(aes(colour = cont), size = 1.7) +
  geom_text_repel(aes(label = lab), size = 2, family = FONT, colour = INK, segment.colour = AXIS, segment.size = 0.25,
                  min.segment.length = 0, max.overlaps = 60, box.padding = 0.3, seed = SEED) +
  annotate("text", x = 1.02, y = 1.06, label = "Mortality equal to the USA", angle = -38, hjust = 1, vjust = 0, size = 2, colour = INK2, family = FONT) +
  annotate("text", x = 1.1, y = 5.6, label = "Higher mortality than the USA", hjust = 1, size = 2.1, colour = INK2, family = FONT, fontface = "italic") +
  annotate("text", x = 0.115, y = 0.74, label = "Lower mortality than the USA", hjust = 0, size = 2.1, colour = INK2, family = FONT, fontface = "italic") +
  scale_colour_manual(values = c("Asian focus country" = C1, "African focus country" = C2)) +
  scale_x_log10(limits = c(0.11, 1.15), breaks = c(0.125, 0.25, 0.5, 1), labels = c("0.125", "0.25", "0.5", "1")) +
  scale_y_log10(limits = c(0.7, 6), breaks = c(1, 2, 4), labels = c("1", "2", "4")) +
  labs(x = "Incidence ratio, country / USA (ASIR, log scale)", y = "Fatality ratio, country / USA (MIR, log scale)") + theme_q1(grid_y = TRUE)
cmp_lv <- c("Europe", "Canada", "USA", "New Zealand", "Australia")
cb <- rbind(m2x[variant %in% c("main", "extended_comparators") & unit == "Asia" & comparator %in% cmp_lv][, who := "Asia"],
            m2x[variant == "africa" & unit == "Africa" & comparator %in% cmp_lv][, who := "Africa"])
cb[, `:=`(comparator = factor(comparator, rev(cmp_lv)), who = factor(who, c("Asia", "Africa")))]
f8b <- ggplot(cb, aes(x = mir_ratio, y = comparator, colour = who, group = who)) + geom_vline(xintercept = 1, colour = AXIS, linewidth = 0.3) +
  geom_errorbar(aes(xmin = mir_ratio_lo, xmax = mir_ratio_hi), width = 0, orientation = "y", linewidth = 0.35, position = position_dodge(width = 0.55)) +
  geom_point(size = 1.6, position = position_dodge(width = 0.55)) +
  geom_text(aes(x = mir_ratio_hi, label = sprintf(" %.2f", mir_ratio)), hjust = 0, size = 1.9, colour = INK2, family = FONT, position = position_dodge(width = 0.55)) +
  scale_colour_manual(values = c("Asia" = C1, "Africa" = C2), breaks = c("Asia", "Africa")) +
  scale_x_log10(limits = c(0.9, 6), breaks = c(1, 2, 3, 4, 5)) +
  labs(x = "Fatality ratio (MIR) vs comparator, log scale", y = NULL) + theme_q1()
m3x <- fread(file.path(TAB, "T_M3_avoidable_deaths.csv"))[benchmark == "Best-in-Asia" & substr(unit, 1, 3) %in% FA & grepl("^[A-Z]{3} \\(", unit)]
m3x[, unit := short_unit(unit)][, unit := factor(unit, m3x[order(avoidable_deaths_5y), unit])]
f8c <- ggplot(m3x, aes(y = unit, x = avoidable_deaths_5y / 1000)) + geom_col(fill = C2, width = 0.66) +
  geom_errorbar(aes(xmin = avoidable_lo / 1000, xmax = avoidable_hi / 1000), width = 0, orientation = "y", colour = INK, linewidth = 0.3) +
  geom_text(aes(x = avoidable_hi / 1000, label = sprintf(" %.0f%%", pct_of_expected)), hjust = 0, size = 2, colour = INK2, family = FONT) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.16))) + labs(x = "Avoidable deaths within 5 years (thousands)", y = NULL) + theme_q1()
f8 <- add_tags(f8a / (f8b | f8c) + plot_layout(heights = c(1.25, 1)))
save_q1(f8, "Figure8_africa_and_extended_comparators", W2, 190 * MM, OUT)
