###############################################################################
# 15_figures_supplementary.R - supplementary figures S1-S9 (same Q1 specification)
###############################################################################
source("3_R_pipeline/_config.R"); source("3_R_pipeline/_functions.R"); source("3_R_pipeline/_fig_style.R")
OUT <- file.path(FIG, "supplementary")
unlink(list.files(OUT, full.names = TRUE))
pnl <- fread(file.path(PROC, "country_panel_latest.csv"))
mc <- readRDS(file.path(PROC, "mc_draws.rds")); G <- readRDS(file.path(PROC, "study_groups.rds"))

## S1. MIR vs (100 - survival) -------------------------------------------------------------------------
s1 <- pnl[!is.na(mir) & !is.na(ns)]
s1[, quality := fcase(hq_mortality & ns_observed_registry, "Death-registration mortality and observed survival",
                      hq_mortality | ns_observed_registry, "One of the two observed", default = "Both modelled")]
s1[, quality := factor(quality, c("Death-registration mortality and observed survival", "One of the two observed", "Both modelled"))]
rho <- s1[, cor(mir, 100 - ns, method = "spearman")]
S1 <- ggplot(s1, aes(x = 100 - ns, y = mir, colour = quality)) + geom_point(size = 1.3, alpha = 0.95) +
  geom_text_repel(data = s1[iso3 %in% c(FOCUS_ASIA, "USA", "AUS")], aes(label = country), size = 1.9, colour = INK, family = FONT,
                  segment.colour = AXIS, segment.size = 0.25, min.segment.length = 0, max.overlaps = 40, seed = SEED, show.legend = FALSE) +
  annotate("text", x = 2, y = max(s1$mir), hjust = 0, vjust = 1, size = 2.3, colour = INK, family = FONT, label = sprintf("Spearman rho = %.2f (n = %d)", rho, nrow(s1))) +
  scale_colour_manual(values = setNames(c(C1, C2, C3), levels(s1$quality))) +
  labs(x = "100 - 5-year net survival (%), WHO 2017-2021", y = "Mortality-to-incidence ratio, GLOBOCAN 2024") +
  theme_q1(grid_y = TRUE) + guides(colour = guide_legend(nrow = 3))
save_q1(S1, "FigureS1_MIR_vs_survival", W15, 110 * MM, OUT)

## S2. GLOBOCAN 2024 vs GBD 2023 -----------------------------------------------------------------------
ag <- fread(file.path(TAB, "M1_globocan_vs_gbd_by_country.csv"))
ag[, asia := fifelse(study_block == "Asia", "Asian country", "Other country")]
agree <- fread(file.path(TAB, "T_M1_globocan_vs_gbd_agreement.csv"))[group == "All countries"]
sc <- function(x, y, lab, ccc) ggplot(ag, aes(x = .data[[x]], y = .data[[y]], colour = asia)) +
  geom_abline(slope = 1, intercept = 0, colour = AXIS, linetype = "22", linewidth = 0.3) + geom_point(size = 1.1, alpha = 0.95) +
  geom_text_repel(data = ag[abs(log(get(y) / get(x))) > log(1.5) & study_block == "Asia"], aes(label = country), size = 1.8, colour = INK,
                  family = FONT, segment.colour = AXIS, segment.size = 0.25, min.segment.length = 0, seed = SEED, show.legend = FALSE) +
  annotate("text", x = min(ag[[x]]), y = max(ag[[y]]), hjust = 0, vjust = 1, size = 2.2, colour = INK, family = FONT, label = sprintf("Lin's CCC (log) = %.2f", ccc)) +
  scale_x_log10(labels = label_comma()) + scale_y_log10(labels = label_comma()) +
  scale_colour_manual(values = c("Asian country" = C1, "Other country" = NEUTRAL)) +
  labs(x = paste("GLOBOCAN 2024,", lab), y = paste("GBD 2023,", lab)) + theme_q1(grid_y = TRUE)
S2 <- add_tags((sc("globocan_cases", "gbd_cases", "new cases", agree$ccc_log_cases) | sc("globocan_deaths", "gbd_deaths", "deaths", agree$ccc_log_deaths)) +
               plot_layout(guides = "collect") & theme(legend.position = "bottom"))
save_q1(S2, "FigureS2_GLOBOCAN_vs_GBD", W2, 90 * MM, OUT)

## S3. Decomposition sensitivity ----------------------------------------------------------------------
m2 <- fread(file.path(TAB, "T_M2_decomposition.csv"))[!grepl("\\(", unit) | grepl("sens", unit)]
lv <- rev(c("Asia", "Eastern Asia", "South-eastern Asia", "Southern Asia", "Western Asia", "Central Asia"))
s3 <- m2[variant %in% c("main", "hq_mortality_only") & unit %in% lv]
s3[, `:=`(variant = factor(c(main = "All countries (main)", hq_mortality_only = "Death-registration mortality only")[variant],
                           c("All countries (main)", "Death-registration mortality only")),
          unit = factor(unit, lv), comparator = factor(comparator, c("Europe", "Northern Africa", "Sub-Saharan Africa", "USA", "Australia")))]
S3a <- ggplot(s3, aes(x = mir_ratio, y = unit, colour = variant)) + geom_vline(xintercept = 1, colour = AXIS, linewidth = 0.3) +
  geom_errorbar(aes(xmin = mir_ratio_lo, xmax = mir_ratio_hi), width = 0, orientation = "y", linewidth = 0.35, position = position_dodge(width = 0.55)) +
  geom_point(size = 1.3, position = position_dodge(width = 0.55)) + facet_grid(. ~ comparator) +
  scale_x_continuous(trans = "log2", breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4")) +
  scale_colour_manual(values = c("All countries (main)" = C1, "Death-registration mortality only" = C2)) +
  labs(x = "Fatality ratio (MIR), Asian region / comparator (log scale)", y = NULL) + theme_q1() + theme(panel.spacing.x = unit(4, "mm"))
s3b <- m2[variant == "nam_anz_comparators" & unit %in% lv][, `:=`(unit = factor(unit, lv), comparator = sub(" \\(sens\\.\\)", "", comparator))]
S3b <- ggplot(s3b, aes(x = mir_ratio, y = unit)) + geom_vline(xintercept = 1, colour = AXIS, linewidth = 0.3) +
  geom_errorbar(aes(xmin = mir_ratio_lo, xmax = mir_ratio_hi), width = 0, orientation = "y", linewidth = 0.35, colour = INK) +
  geom_point(size = 1.3, colour = C1) + facet_grid(. ~ comparator) +
  scale_x_continuous(trans = "log2", breaks = c(1, 2, 4), labels = c("1", "2", "4")) +
  labs(x = "Fatality ratio (MIR), alternative comparators", y = NULL) + theme_q1()
S3 <- add_tags(S3a / (S3b + plot_spacer() + plot_layout(widths = c(1, 1.4))) + plot_layout(heights = c(1.3, 1)))
save_q1(S3, "FigureS3_decomposition_sensitivity", W2, 120 * MM, OUT)

## S4. Data coverage -------------------------------------------------------------------------------------
cv <- fread(file.path(TAB, "T_coverage_by_study_group.csv"))[study_group != "Other (context only)"]
srcs <- c(globocan2024 = "GLOBOCAN 2024", who_survival = "WHO survival", observed_registry_survival = "Observed registry survival",
          ci5plus_registry = "CI5plus registry", uhc_index = "UHC index", radiotherapy = "Radiotherapy density", mammography = "Mammography density",
          health_exp = "Health spending", gdp_ppp = "GDP", hdi = "HDI", wpp_fertility = "Fertility (WPP)", ncdrisc_bmi = "Obesity (NCD-RisC)",
          ncdrisc_diabetes = "Diabetes (NCD-RisC)", alcohol = "Alcohol", phys_inactivity = "Physical inactivity", tobacco = "Tobacco", unicef_bf_since2010 = "Breastfeeding (UNICEF)")
cl <- melt(cv, id.vars = c("study_block", "study_group", "n_countries"), measure.vars = names(srcs))
cl[, `:=`(pct = 100 * value / n_countries, source = factor(srcs[as.character(variable)], srcs),
          row = factor(sprintf("%s (n = %d)", study_group, n_countries)))]
ordr <- cv[order(factor(study_block, c("Asia", "Europe", "Africa", "USA", "Australia")), study_group), sprintf("%s (n = %d)", study_group, n_countries)]
cl[, row := factor(row, rev(ordr))]
S4 <- ggplot(cl, aes(x = source, y = row, fill = pct)) + geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.0f", pct), colour = pct > 55), size = 1.9, family = FONT, show.legend = FALSE) +
  scale_fill_gradient(low = SEQ[1], high = SEQ[7], limits = c(0, 100), name = "% of countries") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = INK)) + scale_x_discrete(position = "top") + labs(x = NULL, y = NULL) +
  theme_q1(grid_x = FALSE) + theme(axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 6), axis.line = element_blank(), axis.ticks = element_blank(),
                                   legend.position = "right", legend.title = element_text(colour = INK2, size = 6.5), legend.key.height = unit(6, "mm"))
save_q1(S4, "FigureS4_data_coverage", W2, 100 * MM, OUT)

## S5. Age-specific incidence and mortality, each Asian sub-region vs comparators ------------------------------------------
subs <- c("Eastern Asia", "South-eastern Asia", "Southern Asia", "Western Asia", "Central Asia")
rate_tab <- function(g) { i <- match(G[[g]], mc$cty)
  data.table(group = g, age_index = 0:17, inc = colSums(mc$INC[i, , drop = FALSE]), mor = colSums(mc$MOR[i, , drop = FALSE]), pop = colSums(mc$POP[i, , drop = FALSE])) }
comp <- rbindlist(lapply(c("Europe", "USA", "Australia"), rate_tab))
s5 <- rbindlist(lapply(subs, function(s) rbind(rate_tab(s)[, line := "Asian sub-region"], copy(comp)[, line := group])[, panel := s]))
s5 <- s5[age_index >= 5]
s5 <- melt(s5[, .(panel, line, age_index, Incidence = 1e5 * inc / pop, Mortality = 1e5 * mor / pop)], id.vars = c("panel", "line", "age_index"), variable.name = "measure")
s5[, `:=`(age = factor(AGE_LABELS[age_index + 1], AGE_LABELS), line = factor(line, c("Asian sub-region", "Europe", "USA", "Australia")), panel = factor(panel, subs))]
S5 <- ggplot(s5[value > 0], aes(x = age, y = value, colour = line, group = line)) + geom_line(linewidth = 0.45) + geom_point(size = 0.5) +
  facet_grid(measure ~ panel, scales = "free_y") + scale_y_log10() +
  scale_colour_manual(values = c("Asian sub-region" = C1, "Europe" = C2, "USA" = C3, "Australia" = C4)) +
  scale_x_discrete(breaks = AGE_LABELS[c(6, 8, 10, 12, 14, 16, 18)]) +
  labs(x = "Age group (years)", y = "Rate per 100,000 (log scale)") + theme_q1(grid_x = FALSE, grid_y = TRUE) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.5))
save_q1(S5, "FigureS5_age_specific_rates_by_subregion", W2, 105 * MM, OUT)

## S6. Avoidable deaths by benchmark -----------------------------------------------------------------------
m3 <- fread(file.path(TAB, "T_M3_avoidable_deaths.csv"))[unit %in% c(subs, "Asia")]
m3[, `:=`(unit = factor(unit, rev(c("Asia", subs))), benchmark = factor(sub("Best-in-Asia excl. TUR/CYP/ISR \\(sens\\.\\)", "Japan, Korea, Singapore (sens.)", benchmark),
          c("Best-in-Asia", "Japan, Korea, Singapore (sens.)", "Europe (median)", "USA", "Australia")))]
S6 <- ggplot(m3, aes(x = avoidable_deaths_5y / 1000, y = unit)) +
  geom_errorbar(aes(xmin = avoidable_lo / 1000, xmax = avoidable_hi / 1000), width = 0, orientation = "y", colour = INK, linewidth = 0.3) +
  geom_point(size = 1.3, colour = C1) + facet_grid(. ~ benchmark, labeller = label_wrap_gen(18)) +
  labs(x = "Avoidable deaths within 5 years (thousands), 95% UI", y = NULL) + theme_q1()
save_q1(S6, "FigureS6_avoidable_deaths_by_benchmark", W2, 80 * MM, OUT)

## S7. Cluster diagnostics ---------------------------------------------------------------------------------
sil <- fread(file.path(TAB, "M7_silhouette_by_k.csv")); ld <- fread(file.path(TAB, "M7_pca_loadings.csv")); pv <- fread(file.path(TAB, "M7_pca_variance.csv"))
S7a <- ggplot(sil, aes(k, mean_silhouette)) + geom_line(colour = C1, linewidth = 0.6) + geom_point(colour = C1, size = 1.4) +
  geom_point(data = sil[which.max(mean_silhouette)], shape = 21, size = 3.2, colour = INK, stroke = 0.6) +
  scale_x_continuous(breaks = 2:8) + labs(x = "Number of clusters (k)", y = "Mean silhouette width") + theme_q1(grid_y = TRUE)
S7b <- ggplot(ld) + geom_hline(yintercept = 0, colour = GRID) + geom_vline(xintercept = 0, colour = GRID) +
  geom_segment(aes(x = 0, y = 0, xend = pc1_loading, yend = pc2_loading), colour = C1, linewidth = 0.4, arrow = arrow(length = unit(1.2, "mm"))) +
  geom_text_repel(aes(x = pc1_loading, y = pc2_loading, label = label), size = 1.9, colour = INK, family = FONT, segment.colour = AXIS,
                  segment.size = 0.2, min.segment.length = 0, seed = SEED) +
  labs(x = sprintf("PC1 loading (%.0f%% of variance)", 100 * pv$cumulative_variance[1]),
       y = sprintf("PC2 loading (%.0f%% of variance)", 100 * (pv$cumulative_variance[2] - pv$cumulative_variance[1]))) + coord_equal() + theme_q1(grid_y = TRUE)
S7 <- add_tags((S7a | S7b) + plot_layout(widths = c(1, 1.4)))
save_q1(S7, "FigureS7_cluster_diagnostics", W2, 90 * MM, OUT)

## S8. Agreement of importance rankings across methods ---------------------------------------------------------
fi <- fread(file.path(TAB, "T_M6_feature_importance.csv"))[grepl("^primary", set)]
fi[, `:=`(enet_rank = frank(-abs(enet_std_coef), ties.method = "min"), rf_rank = frank(-rf_perm_importance, ties.method = "min")), by = outcome]
top <- fi[shap_rank <= 10 | enet_rank <= 10 | rf_rank <= 10, unique(feature)]
s8 <- melt(fi[feature %in% top, .(outcome, label, `Elastic net coefficient` = enet_rank, `Random forest permutation` = rf_rank, `XGBoost SHAP` = shap_rank)],
           id.vars = c("outcome", "label"), variable.name = "method", value.name = "rank")
s8[, outcome := factor(c(mir = "Fatality (MIR)", ns = "5-year survival")[outcome], c("Fatality (MIR)", "5-year survival"))]
lo <- s8[method == "XGBoost SHAP", .(m = mean(rank)), by = label][order(-m), label]
s8[, label := factor(label, lo)]
S8 <- ggplot(s8, aes(x = method, y = label, fill = pmin(rank, 24))) + geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = rank, colour = rank <= 6), size = 1.9, family = FONT, show.legend = FALSE) + facet_grid(. ~ outcome) +
  scale_fill_gradient(low = SEQ[7], high = SEQ[1], name = "Rank") + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = INK)) +
  labs(x = NULL, y = NULL) + theme_q1(grid_x = FALSE) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 6), axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "right",
        legend.title = element_text(colour = INK2, size = 6.5))
save_q1(S8, "FigureS8_importance_agreement", W2, 120 * MM, OUT)

## S9. Computational pipeline (R) -------------------------------------------------------------------------
st <- rbind(
  data.table(col = 1, step = c("01", "02", "03", "04", "05", "--"), txt = c(
    "GLOBOCAN 2024 API: incidence,\nmortality, prevalence, 18 age groups",
    "WHO GBCI survival (Zenodo + GHO):\n5-year net survival, 194 countries",
    "WHO Global Health Observatory API:\n22 health-system and risk indicators",
    "World Bank WDI API: GDP, health\nspending, out-of-pocket, urbanisation",
    "UN WPP 2024, UNDP HDR 2026,\nNCD-RisC, UNICEF, IARC CI5plus",
    "GBD 2023 (IHME): exported by the\nuser; GLOBOCAN agreement check")),
  data.table(col = 2, step = c("06", "07"), txt = c(
    "Harmonise: ISO3 codes, UN M49 study\ngroups, source coverage audit",
    "Country panel: 204 countries,\nlatest values 2015-2025, quality flags")),
  data.table(col = 3, step = c("08", "09", "10", "11", "12", "13"), txt = c(
    "M1 burden atlas; Segi ASRs;\n1,000 Monte Carlo draws",
    "M2 decomposition: log identity\nand Das Gupta by age",
    "M3 avoidable deaths:\nfive survival benchmarks",
    "M6 explainable ML: elastic net,\nrandom forest, XGBoost, SHAP",
    "M4 early onset: truncated ASRs;\nCI5plus quasi-Poisson APC",
    "M7 archetypes: PCA, k-means,\nbootstrap Jaccard stability")),
  data.table(col = 4, step = c("14", "15", "16", "17", "18", "19"), txt = c(
    "Main figures 1-8 (ggplot2):\nPDF, TIFF 600 dpi, PNG",
    "Supplementary figures S1-S9",
    "Figure legends, numbers\nread from result tables",
    "References rebuilt from PubMed\nand Crossref records (PMID/DOI)",
    "Supplementary tables S1-S19\n(Excel workbook)",
    "Manuscript and appendix:\nWord (officer) and PDF")))
st[, row := seq_len(.N), by = col][col == 2, row := row + 2L]      # harmonisation boxes centred
X0 <- c(0, 4.75, 9.5, 14.25); BW <- 4.3; BH <- 0.95; GAP <- 0.28
st[, `:=`(xmin = X0[col], xmax = X0[col] + BW, ymax = 7.6 - (row - 1) * (BH + GAP))][, ymin := ymax - BH]
st[, kind := c("data", "harm", "analysis", "output")[col]]
st[step == "--", kind := "manual"]
fills <- c(data = SEQ[1], harm = "#f4f4f4", analysis = "white", output = "white", manual = "white")
borders <- c(data = NA, harm = AXIS, analysis = C1, output = C2, manual = INK2)
heads <- data.table(x = X0 + BW / 2, lab = c("1. Data acquisition", "2. Harmonisation", "3. Analysis modules", "4. Outputs"))
S9 <- ggplot(st) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = kind, colour = kind, linetype = kind == "manual"), linewidth = 0.35) +
  annotate("rect", xmin = X0[2] - 0.15, xmax = X0[2] + BW + 0.15, ymin = 7.6 - 4 * (BH + GAP) + GAP - 0.15, ymax = 7.6 - 2 * (BH + GAP) + 0.15,
           fill = NA, colour = GRID, linewidth = 0.3) +
  geom_text(aes(x = xmin + 0.12, y = (ymin + ymax) / 2, label = ifelse(step == "--", "", step)), hjust = 0, fontface = "bold", size = 2.1, colour = INK, family = FONT) +
  geom_text(aes(x = xmin + ifelse(step == "--", 0.12, 0.6), y = (ymin + ymax) / 2, label = txt), hjust = 0, size = 1.8, lineheight = 0.95, colour = INK, family = FONT) +
  geom_text(data = heads, aes(x = x, y = 8.15, label = lab), fontface = "bold", size = 2.3, colour = INK, family = FONT) +
  annotate("segment", x = X0[1:3] + BW + 0.05, xend = X0[2:4] - 0.2, y = 7.6 - 3 * (BH + GAP) + GAP / 2, yend = 7.6 - 3 * (BH + GAP) + GAP / 2,
           arrow = arrow(length = unit(1.3, "mm"), type = "closed"), colour = INK2, linewidth = 0.4) +
  annotate("text", x = 0, y = -0.05, hjust = 0, vjust = 1, size = 1.9, colour = INK2, family = FONT, lineheight = 1,
           label = paste("MASTER_asia_breast.R runs every step in a fresh R 4.6.2 session (UTF-8 locale) and writes one log per step plus sessionInfo.",
                         "Raw downloads are never modified; a manifest records URL, size, MD5 and date. Random seed 2026. No Python was used.", sep = "\n")) +
  scale_fill_manual(values = fills, guide = "none") + scale_colour_manual(values = borders, guide = "none", na.value = NA) +
  scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"), guide = "none") +
  coord_cartesian(xlim = c(0, 18.62), ylim = c(-0.75, 8.45), expand = FALSE) + theme_void()
save_q1(S9, "FigureS9_computational_pipeline", W2, 105 * MM, OUT)
