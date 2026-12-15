# 23_missing_samplesize_plausibility.R
#   A. missing data: counts by variable and cohort; test that validation imputations do not depend on other validation data or outcomes;
#      complete-case validation; multiple imputation (m = 20) nested within the development/validation split
#   B. sample size: events per candidate parameter and Riley et al. (2019) criteria 1-2
#   C. plausibility: smoking and hypertension coding, albumin nonlinearity (development only)
source("R/utils_selection.R"); source("R/utils_metrics.R"); suppressMessages(library(jsonlite)); set.seed(2036)
OUT <- function(f) file.path("results/leakfree", f); R <- list()
r <- raw_analysis(); dev_raw <- r[r$period == "dev", ]; val_raw <- r[r$period == "val", ]
lf <- readRDS(OUT("leakfree_fit.rds")); M <- lf$B$model; vars <- lf$B$vars; fam <- lf$B$family; devi <- lf$devi; vali <- lf$vali
bi <- readRDS("results/boot_idx.rds")

# ---------- A1. missingness ----------
mv <- c("plt", "hgb", "htn", "smoking", "dm", "daa")
R$missing <- lapply(setNames(mv, mv), function(v) c(all = sum(is.na(r[[v]])), all_pct = 100 * mean(is.na(r[[v]])),
  dev = sum(is.na(dev_raw[[v]])), dev_pct = 100 * mean(is.na(dev_raw[[v]])), val = sum(is.na(val_raw[[v]])), val_pct = 100 * mean(is.na(val_raw[[v]]))))
R$complete_other_candidates <- all(colSums(is.na(r[setdiff(POOL, mv)])) == 0)
# ---------- A2. leakage test of the validation imputation ----------
target <- which(is.na(val_raw$hgb))[1:5]
base <- impute_test(dev_raw, val_raw, seed = 12)$hgb[target]
v2 <- val_raw; v2$time <- rev(v2$time); v2$status <- rev(v2$status)                         # validation outcomes scrambled
obs <- which(!is.na(v2$hgb)); v3 <- val_raw; v3$hgb[obs] <- v3$hgb[obs] + 5                   # other validation predictors shifted
R$leak_test <- c(outcomes_scrambled_max_change = max(abs(impute_test(dev_raw, v2, seed = 12)$hgb[target] - base)),
                 other_val_predictors_shifted_max_change = max(abs(impute_test(dev_raw, v3, seed = 12)$hgb[target] - base)))
bb <- impute_test_batch(dev_raw, val_raw, seed = 12)$hgb[target]
R$leak_test_batch <- c(outcomes_scrambled_max_change = max(abs(impute_test_batch(dev_raw, v2, seed = 12)$hgb[target] - bb)),
                       other_val_predictors_shifted_max_change = max(abs(impute_test_batch(dev_raw, v3, seed = 12)$hgb[target] - bb)))
# ---------- A3. complete-case validation ----------
Sp <- lf$Sp
cmp <- function(S, P, dd, idx) { b12 <- brier_contrib(S, dd, 12)[, 1] - brier_contrib(P, dd, 12)[, 1]; b36 <- brier_contrib(S, dd, 36)[, 1] - brier_contrib(P, dd, 36)[, 1]
  bb <- replicate(1000, { i <- sample(nrow(dd), replace = TRUE); c(mean(b12[i]), mean(b36[i])) })
  c(n = nrow(dd), C = cindex(S, dd, 12), C_mhap = cindex(P, dd, 12), d12 = mean(b12), d12_lo = unname(quantile(bb[1, ], .025)), d12_hi = unname(quantile(bb[1, ], .975)),
    d36 = mean(b36), d36_lo = unname(quantile(bb[2, ], .025)), d36_hi = unname(quantile(bb[2, ], .975)), OE12 = oe_ratio(S, dd, 12)) }
ccd <- complete.cases(dev_raw[vars]); ccv <- complete.cases(val_raw[vars])
Mcc <- fit_aft(dev_raw[ccd, ], vars, fam); vcc <- val_raw[ccv, ]
R$complete_case <- list(n_dev = sum(ccd), events_dev = sum(dev_raw$status[ccd]), n_val = sum(ccv),
  tr_max_rel_change = max(abs(exp(Mcc$coef[-1]) / exp(M$coef[-1]) - 1)), Q = Mcc$Q, metrics = cmp(Mcc$S(vcc), Sp[ccv, ], vcc))
# ---------- A4. multiple imputation, nested (m = 20) ----------
m <- 20; Sl <- list(); cf <- list(); vv <- list()
for (k in 1:m) { d_k <- impute_train(dev_raw, seed = 500 + k); v_k <- impute_test(dev_raw, val_raw, seed = 600 + k)
  mk <- fit_aft(d_k, vars, fam); Sl[[k]] <- mk$S(v_k); cf[[k]] <- mk$coef
  X <- cbind(1, as.matrix(d_k[vars])); lt <- log(d_k$time); st <- d_k$status
  nll <- function(p) { b <- p[seq_len(ncol(X))]; sc <- exp(p[ncol(X) + 1]); q <- p[ncol(X) + 2]; w <- as.numeric((lt - X %*% b) / sc)
    -sum(ifelse(st == 1, gg_logf(w, q, sc, lt), log(pmax(gg_S(w, q), 1e-300)))) }
  vv[[k]] <- diag(solve(optimHess(c(mk$coef, log(mk$scale), mk$Q), nll)))[seq_along(mk$coef)] }
Smi <- Reduce(`+`, Sl) / m; CF <- do.call(rbind, cf); W <- colMeans(do.call(rbind, vv)); Bv <- apply(CF, 2, var); Tv <- W + (1 + 1 / m) * Bv
qb <- colMeans(CF); R$mi_tr <- data.frame(term = names(qb)[-1], TR = exp(qb[-1]), lo = exp(qb[-1] - 1.96 * sqrt(Tv[-1])), hi = exp(qb[-1] + 1.96 * sqrt(Tv[-1])),
  fmi = ((1 + 1 / m) * Bv / Tv)[-1], single_TR = exp(M$coef[-1]), row.names = NULL)
R$mi_metrics <- cmp(Smi, Sp, vali); R$single_metrics <- cmp(lf$SA, Sp, vali)
# ---------- B. sample size ----------
null <- local({ lt <- log(devi$time); st <- devi$status
  nll0 <- function(p) { w <- (lt - p[1]) / exp(p[2]); -sum(ifelse(st == 1, gg_logf(w, p[3], exp(p[2]), lt), log(pmax(gg_S(w, p[3]), 1e-300)))) }
  o <- Reduce(function(a, b) if (b$value < a$value) b else a, lapply(c(0.3, 0.6, 1), function(q) optim(c(mean(lt), log(sd(lt)), q), nll0, method = "BFGS", control = list(reltol = 1e-12))))
  list(loglik = -o$value) })
n <- nrow(devi); ev <- sum(devi$status); LR <- 2 * (M$loglik - null$loglik); R2cs <- 1 - exp(-LR / n); maxR2 <- 1 - exp(2 * null$loglik / n)
p_cand <- length(POOL); p_fin <- length(vars)
riley1 <- function(p, S = 0.9) ceiling(p / ((S - 1) * log(1 - R2cs / S)))
S2 <- R2cs / (R2cs + 0.05 * maxR2); riley2 <- function(p) ceiling(p / ((S2 - 1) * log(1 - R2cs / S2)))
R$sample_size <- list(n = n, events = ev, candidate_params = p_cand, final_params = p_fin, epp_candidates = ev / p_cand, epp_final = ev / p_fin,
  LR_vs_null = LR, R2cs = R2cs, max_R2cs = maxR2, riley1_n_candidates = riley1(p_cand), riley1_n_final = riley1(p_fin),
  riley2_n_candidates = riley2(p_cand), expected_shrinkage_candidates = 1 + p_cand / (n * log(1 - R2cs)) * -1)
R$sample_size$heuristic_shrinkage_vanH <- (LR - p_cand) / LR
# ---------- C. plausibility ----------
raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
R$smoking_values <- as.list(table(raw$Smoking, useNA = "always")); R$htn_values <- as.list(table(raw$HTN, useNA = "always"))
R$smoking_by_sex <- c(male_pct = 100 * mean(r$smoking[r$male == 1], na.rm = TRUE), female_pct = 100 * mean(r$smoking[r$male == 0], na.rm = TRUE))
R$htn_pct <- 100 * mean(r$htn, na.rm = TRUE); R$smoking_pct <- 100 * mean(r$smoking, na.rm = TRUE)
R$creatinine <- c(median = median(exp(r$lcr)), q1 = unname(quantile(exp(r$lcr), .25)), q3 = unname(quantile(exp(r$lcr), .75)), pct_gt_1_5 = 100 * mean(exp(r$lcr) > 1.5))
D2 <- devi; N <- splines::ns(devi$alb, 3); for (j in 1:3) D2[[paste0("alb_ns", j)]] <- N[, j]
ms <- fit_aft(D2, c(setdiff(vars, "alb"), paste0("alb_ns", 1:3)), fam)
ag <- c(2.5, 3.0, 3.5, 4.0, 4.5); Ng <- predict(N, ag); eff <- as.numeric(Ng %*% ms$coef[paste0("alb_ns", 1:3)])
R$albumin_spline_TR_vs_3_5 <- setNames(exp(eff - eff[3]), ag); R$albumin_linear_TR_vs_3_5 <- setNames(exp(M$coef[["alb"]] * (ag - 3.5)), ag)
R$albumin_spline_LR <- 2 * (ms$loglik - M$loglik)
write_json(R, OUT("missing_samplesize_plausibility.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
str(R[setdiff(names(R), "mi_tr")]); print(R$mi_tr, digits = 3)
