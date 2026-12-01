###############################################################################
# 11_M6_determinants_ML.R - Module M6: health-system determinants of fatality (explainable ML)
# Outcomes: MIR (GLOBOCAN 2024) and 5-year net survival (WHO 2017-2021).
# Analysis sets (prespecified; avoids circularity):
#   MIR      primary = countries whose GLOBOCAN mortality is death-registration based (method 1/2a/2b);
#            otherwise mortality = incidence x modelled M:I ratio
#   survival primary = countries with an observed registry survival estimate; elsewhere the WHO model
#            predicted survival FROM health-system covariates (MIR, GHED, radiotherapy, obesity...)
#   sensitivity = all countries with the outcome
# Models: null (mean), elastic net, random forest, XGBoost; 10 x repeated 5-fold CV; 5 multiple
# imputations of covariates (outcome not used in imputation). Explanations: SHAP (XGBoost),
# standardised elastic-net coefficients, permutation importance (random forest).
###############################################################################
source("3_R_pipeline/_config.R"); source("3_R_pipeline/_functions.R")
suppressPackageStartupMessages({ library(glmnet); library(ranger); library(xgboost); library(mice) })
set.seed(SEED)
p <- fread(file.path(PROC, "country_panel_latest.csv"))
feat <- c(uhc_index = "UHC service coverage index", uhc_ncd = "UHC NCD sub-index", log_radiotherapy = "Radiotherapy units per million (log)",
          log_doctors = "Doctors per 10,000 (log)", log_nurses = "Nurses per 10,000 (log)", log_health_exp = "Health spending per capita, PPP (log)",
          oop_share = "Out-of-pocket share of health spending", log_gdp = "GDP per capita, PPP (log)", hdi = "Human Development Index",
          gii = "Gender Inequality Index", school_years_women = "Mean years of schooling, women", urban_pct = "Urban population (%)",
          female_lfp = "Female labour-force participation", screening_programme = "National breast screening programme",
          cancer_centres_available = "Cancer centres available (public)", pathology_available = "Pathology available (public)",
          radiotherapy_public_available = "Radiotherapy available (public)", obesity_women = "Obesity, women (%)",
          diabetes_women = "Diabetes, women (%)", alcohol_litres = "Alcohol per capita (litres)", inactivity_women = "Insufficient activity, women (%)",
          tobacco_women = "Tobacco use, women (%)", tfr_2023 = "Total fertility rate 2023", mac_2023 = "Mean age at childbearing 2023")
p[, `:=`(log_radiotherapy = log1p(radiotherapy_per_m), log_doctors = log1p(doctors_per_10k), log_nurses = log1p(nurses_per_10k),
         log_health_exp = log(health_exp_pc_ppp), log_gdp = log(gdp_pc_ppp))]
X_all <- p[, names(feat), with = FALSE]
miss <- data.table(feature = names(feat), label = feat, pct_missing = round(100 * colMeans(is.na(X_all)), 1))
write_tab(miss, "M6_feature_missingness.csv")

## multiple imputation of covariates only (all 204 countries; outcomes excluded)
M <- 5
imp <- mice(as.data.frame(X_all), m = M, method = "pmm", printFlag = FALSE, seed = SEED)
Xs <- lapply(1:M, function(k) as.data.table(complete(imp, k)))

## xgboost >= 3: xgb.train on an xgb.DMatrix; predcontrib returns SHAP values (+ intercept column)
fit_xgb <- function(Xm, y) xgb.train(params = list(objective = "reg:squarederror", max_depth = 2, eta = 0.03, subsample = 0.8,
                                                   colsample_bytree = 0.8, nthread = 2, seed = SEED),
                                     data = xgb.DMatrix(Xm, label = y), nrounds = 300, verbose = 0)
cv_eval <- function(X, y, reps = 10, k = 5) {
  out <- list()
  for (r in 1:reps) {
    fold <- sample(rep(1:k, length.out = length(y)))
    pred <- matrix(NA_real_, length(y), 4, dimnames = list(NULL, c("null", "enet", "rf", "xgb")))
    for (f in 1:k) {
      tr <- fold != f; te <- !tr
      Xtr <- as.matrix(X[tr]); Xte <- as.matrix(X[te])
      pred[te, "null"] <- mean(y[tr])
      en <- cv.glmnet(Xtr, y[tr], alpha = 0.5, nfolds = 5); pred[te, "enet"] <- predict(en, Xte, s = "lambda.min")
      rf <- ranger(x = as.data.frame(Xtr), y = y[tr], num.trees = 500, seed = SEED); pred[te, "rf"] <- predict(rf, as.data.frame(Xte))$predictions
      xb <- fit_xgb(Xtr, y[tr]); pred[te, "xgb"] <- predict(xb, xgb.DMatrix(Xte))
    }
    out[[r]] <- data.table(rep = r, model = colnames(pred), rmse = apply(pred, 2, function(z) sqrt(mean((z - y)^2))),
                           r2 = apply(pred, 2, function(z) 1 - sum((z - y)^2) / sum((y - mean(y))^2)))
  }
  rbindlist(out)
}
explain <- function(X, y, ids) {
  Xm <- as.matrix(X)
  en <- cv.glmnet(scale(Xm), y, alpha = 0.5, nfolds = 5)
  co <- as.matrix(coef(en, s = "lambda.min"))[-1, 1]
  rf <- ranger(x = as.data.frame(Xm), y = y, num.trees = 1000, importance = "permutation", seed = SEED)
  xb <- fit_xgb(Xm, y)
  sh <- predict(xb, xgb.DMatrix(Xm), predcontrib = TRUE)[, colnames(Xm)]
  list(sum = data.table(feature = colnames(Xm), enet_std_coef = co, rf_perm_importance = rf$variable.importance[colnames(Xm)],
                        shap_mean_abs = colMeans(abs(sh)),
                        shap_direction = sapply(colnames(Xm), function(f) suppressWarnings(cor(Xm[, f], sh[, f], method = "spearman")))),
       long = data.table(iso3 = rep(ids, ncol(Xm)), feature = rep(colnames(Xm), each = nrow(Xm)), shap = as.vector(sh), value = as.vector(Xm)))
}

sets <- list(
  list(outcome = "mir", set = "primary: death-registration mortality (GLOBOCAN 1/2a/2b)", keep = p$hq_mortality %in% TRUE & !is.na(p$mir)),
  list(outcome = "mir", set = "sensitivity: all countries", keep = !is.na(p$mir)),
  list(outcome = "ns",  set = "primary: observed registry survival", keep = p$ns_observed_registry %in% TRUE & !is.na(p$ns)),
  list(outcome = "ns",  set = "sensitivity: all countries (mostly WHO-modelled survival)", keep = !is.na(p$ns)))
perf <- list(); expl <- list(); shl <- list()
for (s in sets) {
  y <- p[[s$outcome]][s$keep]
  log_msg("M6:", s$outcome, "|", s$set, "| n =", length(y))
  for (k in 1:M) {
    X <- Xs[[k]][s$keep]
    perf[[length(perf) + 1]] <- cv_eval(X, y)[, `:=`(outcome = s$outcome, set = s$set, n = length(y), imputation = k)]
    ex <- explain(X, y, p$iso3[s$keep])
    expl[[length(expl) + 1]] <- ex$sum[, `:=`(outcome = s$outcome, set = s$set, imputation = k)]
    shl[[length(shl) + 1]] <- ex$long[, `:=`(outcome = s$outcome, set = s$set, imputation = k)]
  }
}
perf <- rbindlist(perf); expl <- rbindlist(expl)
ps <- perf[, .(n = n[1], r2_mean = mean(r2), r2_sd = sd(r2), rmse_mean = mean(rmse)), by = .(outcome, set, model)]
write_tab(ps, "T_M6_model_performance.csv")
es <- expl[, .(enet_std_coef = mean(enet_std_coef), rf_perm_importance = mean(rf_perm_importance),
               shap_mean_abs = mean(shap_mean_abs), shap_direction = mean(shap_direction, na.rm = TRUE)), by = .(outcome, set, feature)]
es[, label := feat[feature]]
es[, shap_rank := frank(-shap_mean_abs, ties.method = "min"), by = .(outcome, set)]
setorder(es, outcome, set, shap_rank)
write_tab(es, "T_M6_feature_importance.csv")
## per-country SHAP values (mean over the 5 imputations) for beeswarm plots
shl <- rbindlist(shl)[, .(shap = mean(shap), value = mean(value)), by = .(outcome, set, iso3, feature)]
shl[, value_pct := frank(value, ties.method = "average") / .N, by = .(outcome, set, feature)]
write_tab(shl, "M6_shap_values_by_country.csv")
print(ps[, .(outcome, set = substr(set, 1, 40), model, n, r2 = sprintf("%.2f (%.2f)", r2_mean, r2_sd))], nrows = 50)
print(es[shap_rank <= 6, .(outcome, set = substr(set, 1, 30), shap_rank, label, shap = signif(shap_mean_abs, 2),
                            direction = round(shap_direction, 2), enet = signif(enet_std_coef, 2))], nrows = 60)

## survival relative to resources (observed-survival countries): LOESS of survival on log health spending
fr <- p[ns_observed_registry %in% TRUE & !is.na(ns) & !is.na(health_exp_pc_ppp), .(iso3, country, study_block, ns, log_health_exp = log(health_exp_pc_ppp))]
lo <- loess(ns ~ log_health_exp, data = fr, span = 0.9)
fr[, `:=`(expected_ns = predict(lo), residual = ns - predict(lo))]
write_tab(fr[order(residual)], "T_M6_survival_vs_spending_residuals.csv")
print(fr[study_block == "Asia"][order(residual), .(country, ns, expected = round(expected_ns, 1), residual = round(residual, 1))])
