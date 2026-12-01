###############################################################################
# 13_M7_clusters.R - Module M7: country archetypes of breast cancer control
# Standardised country profiles -> PCA (components explaining >= 80% variance) -> k-means
# (k = 2..8, chosen by mean silhouette) with Ward hierarchical clustering as a check;
# stability by bootstrap (fpc::clusterboot, Jaccard). Covariate gaps filled by one PMM imputation
# (outcome indicators complete for all countries included).
###############################################################################
source("3_R_pipeline/_config.R"); source("3_R_pipeline/_functions.R")
suppressPackageStartupMessages({ library(cluster); library(fpc); library(mice) })
set.seed(SEED)
p <- fread(file.path(PROC, "country_panel_latest.csv"))
e <- fread(file.path(TAB, "T_M4_early_onset_globocan2024.csv"))
p <- p[!is.na(incidence_asr) & !is.na(ns)]
mc <- readRDS(file.path(PROC, "mc_draws.rds")); i <- match(p$iso3, mc$cty)
yo <- function(r) { inc <- mc$INC[r, ]; pop <- mc$POP[r, ]
  (sum(1e5 * inc[5:10] / pop[5:10] * SEGI[5:10]) / sum(SEGI[5:10])) / (sum(1e5 * inc[11:18] / pop[11:18] * SEGI[11:18]) / sum(SEGI[11:18])) }
p[, young_old_ratio := sapply(i, yo)]
vars <- c(log_asir = "Incidence (ASIR, log)", mir = "Mortality-to-incidence ratio", ns = "5-year net survival",
          young_old_ratio = "Incidence ratio, ages 20-49 vs 50+", uhc_index = "UHC index", log_health_exp = "Health spending (log)",
          log_radiotherapy = "Radiotherapy density (log)", obesity_women = "Obesity, women", diabetes_women = "Diabetes, women",
          alcohol_litres = "Alcohol per capita", tfr_2023 = "Fertility rate", mac_2023 = "Mean age at childbearing", gii = "Gender Inequality Index")
p[, `:=`(log_asir = log(incidence_asr), log_health_exp = log(health_exp_pc_ppp), log_radiotherapy = log1p(radiotherapy_per_m))]
X <- p[, names(vars), with = FALSE]
log_msg("countries:", nrow(X), "| missing cells filled by PMM:", sum(is.na(X)))
X <- as.data.table(complete(mice(as.data.frame(X), m = 1, method = "pmm", printFlag = FALSE, seed = SEED)))
Z <- scale(as.matrix(X))
pc <- prcomp(Z); ve <- cumsum(pc$sdev^2) / sum(pc$sdev^2); npc <- which(ve >= 0.80)[1]
S <- pc$x[, 1:npc]
log_msg("PCs kept:", npc, sprintf("(%.0f%% of variance)", 100 * ve[npc]))
sil <- sapply(2:8, function(k) { km <- kmeans(S, k, nstart = 100); mean(silhouette(km$cluster, dist(S))[, 3]) })
k <- (2:8)[which.max(sil)]
log_msg("mean silhouette k=2..8:", paste(round(sil, 3), collapse = " "), "| chosen k =", k)
km <- kmeans(S, k, nstart = 200)
hc <- cutree(hclust(dist(S), "ward.D2"), k)
agree <- max(sapply(1:200, function(z) { perm <- sample(1:k); mean(perm[hc] == km$cluster) }))
cb <- clusterboot(S, B = 200, clustermethod = kmeansCBI, k = k, seed = SEED, count = FALSE)
p[, cluster := km$cluster]
prof <- p[, c(list(n = .N, n_asia = sum(study_block == "Asia")), lapply(.SD, function(v) round(median(v, na.rm = TRUE), 2))), by = cluster,
          .SDcols = c("incidence_asr", "mortality_asr", "mir", "ns", "young_old_ratio", "uhc_index", "health_exp_pc_ppp", "obesity_women", "tfr_2023", "mac_2023")]
prof[, jaccard_stability := round(cb$bootmean[cluster], 2)]
## name clusters by survival rank (1 = highest)
prof[, archetype := paste0("A", frank(-ns, ties.method = "first"))]
p[, archetype := prof$archetype[match(cluster, prof$cluster)]]
setorder(prof, archetype)
write_tab(prof, "T_M7_cluster_profiles.csv")
write_tab(p[, .(iso3, country, study_group, study_block, archetype, pc1 = pc$x[, 1], pc2 = pc$x[, 2])], "M7_cluster_membership.csv")
write_tab(data.table(variable = names(vars), label = vars, pc1_loading = pc$rotation[, 1], pc2_loading = pc$rotation[, 2]), "M7_pca_loadings.csv")
write_tab(data.table(k = 2:8, mean_silhouette = sil), "M7_silhouette_by_k.csv")
write_tab(data.table(variable = paste0("PC", seq_along(ve)), cumulative_variance = ve), "M7_pca_variance.csv")
zl <- data.table(iso3 = p$iso3, Z); write_tab(melt(zl, id.vars = "iso3", variable.name = "variable", value.name = "z"), "M7_standardised_profiles.csv")
log_msg("k-means vs Ward agreement (best label match):", round(agree, 2))
print(prof)
print(dcast(p[, .N, by = .(study_group, archetype)], study_group ~ archetype, fill = 0))
print(p[study_block == "Asia", .(countries = paste(sort(iso3), collapse = " ")), by = archetype][order(archetype)])
