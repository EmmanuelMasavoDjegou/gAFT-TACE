# 16_leakage_free_validation.R : corrected temporal validation in which nothing is chosen with validation data
#   - development data alone: imputation, choice of error distribution, predictor selection (procedure in utils_selection.R)
#   - the specification and coefficients are frozen, then applied once to the 2021-2023 cohort
#   - validation predictors are imputed from a predictor-only model estimated on development rows; validation outcomes are never used
#   - the earlier exploratory 7-predictor lognormal model is evaluated alongside, labelled exploratory
#   - sensitivity: the same procedure with BIC in place of AIC, and with the lognormal distribution imposed
source("R/utils_selection.R"); source("R/utils_metrics.R"); suppressMessages(library(jsonlite)); set.seed(2031)
dir.create("results/leakfree", showWarnings = FALSE); OUT <- function(f) file.path("results/leakfree", f)
r <- raw_analysis(); dev_raw <- r[r$period == "dev", ]; val_raw <- r[r$period == "val", ]
devi <- impute_train(dev_raw); vali <- impute_test(dev_raw, val_raw)
stopifnot(!anyNA(devi[POOL]), !anyNA(vali[POOL]))

B <- build_model(devi); M <- B$model
R <- list(family_aic = as.list(B$family_aic), family = B$family, vars = B$vars, path = B$path,
          coef = as.list(M$coef), scale = M$scale, Q = M$Q, time_ratio = as.list(exp(M$coef[-1])))
# Wald 95% CI for the time ratios of the frozen model (numerical Hessian of the generalized gamma likelihood)
if (B$family == "gengamma") {
  vars <- B$vars; X <- cbind(1, as.matrix(devi[vars])); lt <- log(devi$time); st <- devi$status
  nll <- function(p) { b <- p[seq_len(ncol(X))]; s <- exp(p[ncol(X) + 1]); Q <- p[ncol(X) + 2]; w <- as.numeric((lt - X %*% b) / s)
    -sum(ifelse(st == 1, gg_logf(w, Q, s, lt), log(pmax(gg_S(w, Q), 1e-300)))) }
  p_hat <- c(M$coef, log(M$scale), M$Q); H <- optimHess(p_hat, nll); V <- solve(H); se <- sqrt(diag(V))[seq_along(M$coef)]
  R$tr_table <- data.frame(term = names(M$coef)[-1], TR = exp(M$coef[-1]), lo = exp(M$coef[-1] - 1.96 * se[-1]), hi = exp(M$coef[-1] + 1.96 * se[-1]),
                           p = 2 * pnorm(-abs(M$coef[-1] / se[-1])), row.names = NULL)
  R$Q_ci <- M$Q + c(-1.96, 1.96) * sqrt(V[length(p_hat), length(p_hat)])
}
# sensitivity specifications (development data only)
bic_step <- function(tr, family) { cur <- FORCED; crit <- function(v) { m <- fit_aft(tr, v, family); -2 * m$loglik + log(nrow(tr)) * m$k }
  cc <- crit(cur); repeat { mv <- c(paste0("+", setdiff(CAND, cur)), paste0("-", setdiff(cur, FORCED)))
    a <- sapply(mv, function(x) { v <- substring(x, 2); crit(if (substr(x, 1, 1) == "+") c(cur, v) else setdiff(cur, v)) })
    if (min(a) >= cc - 1e-8) break; x <- names(which.min(a)); v <- substring(x, 2); cur <- if (substr(x, 1, 1) == "+") c(cur, v) else setdiff(cur, v); cc <- min(a) }
  cur }
v_bic <- bic_step(devi, B$family); v_ln <- stepwise_aic(devi, "lognormal")$vars
specs <- list(`pAFT-TACE (development-only)` = M,
              `Sensitivity: BIC selection` = fit_aft(devi, v_bic, B$family),
              `Sensitivity: lognormal imposed` = fit_aft(devi, v_ln, "lognormal"),
              `Exploratory 7-predictor lognormal` = fit_aft(devi, c(FORCED, "varices", "ascites"), "lognormal"))
R$spec_vars <- lapply(specs, function(m) m$vars); R$spec_family <- lapply(specs, function(m) m$family)

# ---- validation ----
bi <- readRDS("results/boot_idx.rds"); stopifnot(max(bi) <= nrow(vali))
km_ <- function(t) km_risk(vali, t)
Sp <- matrix(NA, nrow(vali), 48); Sp[, 12] <- vali$m3_1y; Sp[, 36] <- vali$m3_3y
breslow <- function(tr, te) { et <- sort(unique(tr$time[tr$status == 1]))
  dH <- sapply(et, function(u) sum(tr$time == u & tr$status == 1) / sum(exp(tr$mhap3)[tr$time >= u])); H0 <- sapply(1:48, function(t) sum(dH[et <= t]))
  exp(-outer(exp(te$mhap3), H0)) }
Sm <- breslow(devi, vali)
yv <- Surv(vali$time, vali$status)
uno <- function(x, tau) concordance(yv ~ x, reverse = TRUE, timewt = "n/G2", ymax = tau)$concordance
f_mh <- coxph(yv ~ vali$mhap3)
row_for <- function(name, S, lp) {
  f <- coxph(yv ~ I(-lp)); b12 <- brier_contrib(S, vali, 12)[, 1]; b36 <- brier_contrib(S, vali, 36)[, 1]
  r12 <- boot_mean(b12 - brier_contrib(Sp, vali, 12)[, 1], bi); r36 <- boot_mean(b36 - brier_contrib(Sp, vali, 36)[, 1], bi)
  ia <- ibs_contrib(S, vali); im <- ibs_contrib(Sm, vali); rl <- boot_mean(ia - im, bi)
  dc <- apply(bi[, 1:1000], 2, function(i) cindex(S[i, ], vali[i, ], 12) - cindex(Sp[i, ], vali[i, ], 12))
  data.frame(model = name, LRT = 2 * diff(f$loglik), AIC = -2 * f$loglik[2] + 2, dAIC_vs_mhap = (-2 * f$loglik[2] + 2) - (-2 * f_mh$loglik[2] + 2),
    C12 = cindex(S, vali, 12), dC = cindex(S, vali, 12) - cindex(Sp, vali, 12), dC_lo = quantile(dc, .025), dC_hi = quantile(dc, .975),
    Uno12 = uno(-lp, 12), Uno36 = uno(-lp, 36),
    Brier12 = mean(b12), d12 = r12[1], d12_lo = r12[2], d12_hi = r12[3], p12 = r12[4],
    Brier36 = mean(b36), d36 = r36[1], d36_lo = r36[2], d36_hi = r36[3], p36 = r36[4],
    IBS = mean(ia), dIBS_local = rl[1], dIBS_local_lo = rl[2], dIBS_local_hi = rl[3], p_IBS_local = rl[4],
    OE12 = oe_ratio(S, vali, 12), OE36 = oe_ratio(S, vali, 36), slope12 = cal_slope(S, vali, 12), slope36 = cal_slope(S, vali, 36), row.names = NULL) }
V <- do.call(rbind, c(list(data.frame(model = "mHAP-III, published predictions", LRT = 2 * diff(f_mh$loglik), AIC = -2 * f_mh$loglik[2] + 2, dAIC_vs_mhap = 0,
    C12 = cindex(Sp, vali, 12), dC = 0, dC_lo = NA, dC_hi = NA, Uno12 = uno(vali$mhap3, 12), Uno36 = uno(vali$mhap3, 36),
    Brier12 = mean(brier_contrib(Sp, vali, 12)), d12 = NA, d12_lo = NA, d12_hi = NA, p12 = NA,
    Brier36 = mean(brier_contrib(Sp, vali, 36)), d36 = NA, d36_lo = NA, d36_hi = NA, p36 = NA,
    IBS = NA, dIBS_local = NA, dIBS_local_lo = NA, dIBS_local_hi = NA, p_IBS_local = NA,
    OE12 = oe_ratio(Sp, vali, 12), OE36 = oe_ratio(Sp, vali, 36), slope12 = cal_slope(Sp, vali, 12), slope36 = cal_slope(Sp, vali, 36))),
  list(row_for("mHAP-III, local Cox baseline", Sm, -vali$mhap3)),
  lapply(names(specs), function(n) row_for(n, specs[[n]]$S(vali), specs[[n]]$lp(vali)))))
write.csv(V, OUT("validation_leakage_free.csv"), row.names = FALSE)
# added information in the validation cohort: development-only model vs mHAP-III
lpA <- specs[[1]]$lp(vali); g0 <- coxph(yv ~ vali$mhap3); g1 <- coxph(yv ~ I(-lpA)); g2 <- coxph(yv ~ vali$mhap3 + I(-lpA))
R$added_info <- c(aft_given_mhap = 2 * (g2$loglik[2] - g0$loglik[2]), mhap_given_aft = 2 * (g2$loglik[2] - g1$loglik[2]))
R$added_info_p <- pchisq(R$added_info, 1, lower.tail = FALSE)
# decision curves at 12 and 36 months (net benefit of classifying a patient as high risk when predicted risk >= threshold)
nb <- function(risk, pt, t) { tr <- risk >= pt; if (!any(tr)) return(0); F <- km_risk(vali[tr, ], t); mean(tr) * (F - (1 - F) * pt / (1 - pt)) }
SA <- specs[[1]]$S(vali)
for (t in c(12, 36)) { pts <- if (t == 12) seq(0.05, 0.5, 0.01) else seq(0.3, 0.9, 0.01)
  n1 <- sapply(pts, function(p) nb(1 - Sp[, t], p, t)); n2 <- sapply(pts, function(p) nb(1 - SA[, t], p, t))
  R[[paste0("nb_diff_", t)]] <- c(mean = mean(n2 - n1), min = min(n2 - n1), max = max(n2 - n1)) }
# calibration by fifths for the figure
cal5 <- function(S, t) { rk <- 1 - S[, t]; g <- cut(rk, unique(quantile(rk, 0:5 / 5)), include.lowest = TRUE)
  do.call(rbind, lapply(split(seq_along(rk), g), function(i) { k <- summary(survfit(Surv(time, status) ~ 1, vali[i, ]), times = t, extend = TRUE)
    data.frame(months = t, pred = mean(rk[i]), obs = 1 - k$surv, lo = 1 - k$upper, hi = 1 - k$lower) })) }
CAL <- rbind(cbind(model = "published", rbind(cal5(Sp, 12), cal5(Sp, 36))), cbind(model = "paft", rbind(cal5(SA, 12), cal5(SA, 36))))
write.csv(CAL, OUT("calibration_fifths.csv"), row.names = FALSE)
saveRDS(list(B = B, specs = specs, devi = devi, vali = vali, Sp = Sp, SA = SA), OUT("leakfree_fit.rds"))   # contains patient-level data: not distributed
write_json(R, OUT("summary.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
options(width = 220); print(B$family_aic); print(B$path); print(R$tr_table, digits = 3); print(R$spec_vars)
print(V[, c("model", "LRT", "dAIC_vs_mhap", "C12", "dC", "dC_lo", "dC_hi", "Uno12", "Uno36")], digits = 3)
print(V[, c("model", "Brier12", "d12", "d12_lo", "d12_hi", "p12", "Brier36", "d36", "d36_lo", "d36_hi", "p36")], digits = 3)
print(V[, c("model", "IBS", "dIBS_local", "dIBS_local_lo", "dIBS_local_hi", "p_IBS_local", "OE12", "OE36", "slope12", "slope36")], digits = 3)
print(R$added_info); print(R$added_info_p); print(R$nb_diff_12); print(R$nb_diff_36)
