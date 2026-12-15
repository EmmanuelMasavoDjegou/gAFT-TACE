# 38_sensitivity.R : (i) reproducibility of the seeded imputation; (ii) complete-case sensitivity analysis for gAFT-TACE.
# (i) the development and validation imputations are regenerated from the raw data and compared with the saved imputed data.
# (ii) the gamma AFT model with the final terms is refitted on development patients with complete data (no imputation) and
#      evaluated on validation patients with complete data; the main model is evaluated on the same complete-case validation set.
suppressMessages(library(jsonlite)); source("R/utils_models.R"); source("R/utils_metrics.R")
d <- raw_analysis(); dev_raw <- d[d$period == "dev", ]; val_raw <- d[d$period == "val", ]; I <- readRDS("data/_imputed_main.rds"); R <- list()
dev2 <- add_raw(impute_train(dev_raw)); val2 <- add_raw(impute_test(dev_raw, val_raw))
R$imputation_reproducible <- list(dev_max_abs_diff = max(abs(as.matrix(dev2[POOL]) - as.matrix(I$dev[POOL]))),
                                  val_max_abs_diff = max(abs(as.matrix(val2[POOL]) - as.matrix(I$val[POOL]))))
R$missing_by_cohort <- list(dev = as.list(colSums(is.na(dev_raw[POOL]))[colSums(is.na(d[POOL])) > 0]), val = as.list(colSums(is.na(val_raw[POOL]))[colSums(is.na(d[POOL])) > 0]))
CX <- readRDS("results/main/cox_fit.rds"); list2env(CX[c("SEL", "spec", "inv")], globalenv()); make_X <- CX$make_X; environment(make_X) <- globalenv()
TERMS <- CX$TERMS; PF <- readRDS("results/main/param_fits.rds"); ga <- PF$M$gamma
need <- unique(c(SEL)); cc_dev <- add_raw(dev_raw[complete.cases(dev_raw[need]), ]); cc_val <- add_raw(val_raw[complete.cases(val_raw[need]), ])
DDc <- cbind(cc_dev[c("time", "status")], make_X(cc_dev)); DVc <- cbind(cc_val[c("time", "status")], make_X(cc_val))
gc <- fit_gg(DDc, TERMS, "gamma", start = ga$par)
Sc <- gc$S(DVc, 1:48); Sm <- ga$S(DVc, 1:48)
pf <- function(S, v) c(C = cindex(S, v, 24), IBS = mean(ibs_contrib(S, v)), OE24 = oe_ratio(S, v, 24), slope24 = cal_slope(S, v, 24))
R$complete_case <- list(n_dev = nrow(DDc), deaths_dev = sum(DDc$status), n_val = nrow(DVc), deaths_val = sum(DVc$status),
  tr_main = as.list(exp(ga$par[TERMS])), tr_cc = as.list(exp(gc$par[TERMS])),
  max_abs_log_tr_diff = max(abs(gc$par[TERMS] - ga$par[TERMS])), sigma_cc = unname(gc$sigma),
  perf_cc_model = as.list(pf(Sc, cc_val)), perf_main_model_on_cc_val = as.list(pf(Sm, cc_val)))
write_json(R, "results/main/sensitivity.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
str(R)
