# 17_nested_cv_rolling.R : the full model-building procedure (imputation, distribution choice, stepwise selection) repeated
#   A. inside each of 10 cross-validation folds over all 1,006 patients (nested CV), for the all-patient comparison with ITA.LI.CA systems
#   B. inside each rolling development window (patients treated before year w), validated in year w
#   C. a bootstrap of the whole rolling analysis that resamples patients within calendar years, so that the overlap of the
#      training sets is reflected in the uncertainty of the pooled estimate (specifications held at those chosen in B)
source("R/utils_selection.R"); source("R/utils_metrics.R"); suppressMessages({library(jsonlite); library(parallel)}); set.seed(2032)
OUT <- function(f) file.path("results/leakfree", f)
r <- raw_analysis(); n <- nrow(r); R <- list()
f7v <- c(FORCED, "varices", "ascites")
y <- Surv(r$time, r$status)

# ---------- A. nested 10-fold cross-validation ----------
fold <- sample(rep(1:10, length.out = n))
cv <- mclapply(1:10, function(k) { tr_raw <- r[fold != k, ]; te_raw <- r[fold == k, ]
  tr <- impute_train(tr_raw, seed = 100 + k); te <- impute_test(tr_raw, te_raw, seed = 200 + k)
  b <- build_model(tr); m7 <- fit_aft(tr, f7v, "lognormal")
  list(k = k, idx = which(fold == k), lp_nested = b$model$lp(te), lp_fixed = m7$lp(te), family = b$family, vars = b$vars) }, mc.cores = 2)
lp_n <- lp_f <- numeric(n); for (z in cv) { lp_n[z$idx] <- z$lp_nested; lp_f[z$idx] <- z$lp_fixed }
lr <- function(x) { f <- coxph(y ~ x); c(LRT = 2 * diff(f$loglik), AIC = -2 * f$loglik[2] + 2, C = concordancefit(y, x, reverse = TRUE)$concordance) }
R$nested_cv <- rbind(nested = lr(-lp_n), fixed_7 = lr(-lp_f), mHAP3 = lr(r$mhap3))
R$nested_cv_choices <- lapply(cv, function(z) list(family = z$family, vars = z$vars))
sel_freq <- table(unlist(lapply(cv, function(z) setdiff(z$vars, FORCED))))
R$nested_cv_selection_frequency <- as.list(sel_freq); R$nested_cv_family_frequency <- as.list(table(sapply(cv, `[[`, "family")))

# ---------- B. rolling validation with the whole procedure repeated in each window ----------
breslow <- function(tr, te) { et <- sort(unique(tr$time[tr$status == 1]))
  dH <- sapply(et, function(u) sum(tr$time == u & tr$status == 1) / sum(exp(tr$mhap3)[tr$time >= u])); H0 <- sapply(1:48, function(t) sum(dH[et <= t]))
  exp(-outer(exp(te$mhap3), H0)) }
win <- function(w) list(tr = r[r$year < w, ], te = if (w == 2022) r[r$year >= w, ] else r[r$year == w, ])
roll <- mclapply(2019:2022, function(w) { s <- win(w); tr <- impute_train(s$tr, seed = 300 + w); te <- impute_test(s$tr, s$te, seed = 400 + w)
  b <- build_model(tr); list(w = w, tr = tr, te = te, family = b$family, vars = b$vars) }, mc.cores = 2)
score_window <- function(tr, te, family, vars, boot = 1000) {
  ma <- fit_aft(tr, vars, family); Sa <- ma$S(te); m7 <- fit_aft(tr, f7v, "lognormal"); S7 <- m7$S(te)
  Sm <- breslow(tr, te); mr <- fit_aft(tr, "mhap3", "lognormal"); Sr <- mr$S(te)
  ia <- ibs_contrib(Sa, te, 3:24); i7 <- ibs_contrib(S7, te, 3:24); im <- ibs_contrib(Sm, te, 3:24); ir <- ibs_contrib(Sr, te, 3:24)
  out <- data.frame(n_dev = nrow(tr), n_val = nrow(te), deaths_val = sum(te$status), IBS_sel = mean(ia), IBS_fixed7 = mean(i7), IBS_mhap = mean(im),
    d_sel_local = mean(ia - im), d_sel_recal = mean(ia - ir), d_fixed7_local = mean(i7 - im), C_sel = cindex(Sa, te, 12), C_mhap = cindex(Sm, te, 12))
  if (boot > 0) { bi <- replicate(boot, sample(nrow(te), replace = TRUE))
    out$se_sel_local <- sd(apply(bi, 2, function(i) mean(ia[i] - im[i]))); out$se_sel_recal <- sd(apply(bi, 2, function(i) mean(ia[i] - ir[i])))
    out$se_fixed7_local <- sd(apply(bi, 2, function(i) mean(i7[i] - im[i])))
    for (t in c(12, 36)) if (sum(te$time >= t) >= 25) { P <- matrix(NA, nrow(te), 48); P[, 12] <- te$m3_1y; P[, 36] <- te$m3_3y
      v <- brier_contrib(Sa, te, t)[, 1] - brier_contrib(P, te, t)[, 1]; out[[paste0("d_pub", t)]] <- mean(v); out[[paste0("se_pub", t)]] <- sd(apply(bi, 2, function(i) mean(v[i]))) } }
  out }
W <- do.call(rbind, lapply(roll, function(z) cbind(window = if (z$w == 2022) "2022-2023" else as.character(z$w), family = z$family,
  vars = paste(setdiff(z$vars, FORCED), collapse = "+"), score_window(z$tr, z$te, z$family, z$vars))))
dl <- function(est, se) { ok <- !is.na(est); est <- est[ok]; se <- se[ok]; w <- 1 / se^2; fe <- sum(w * est) / sum(w); Q <- sum(w * (est - fe)^2); k <- length(est)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))); wr <- 1 / (se^2 + tau2); re <- sum(wr * est) / sum(wr); s <- sqrt(1 / sum(wr))
  c(est = re, lo = re - 1.96 * s, hi = re + 1.96 * s, p = 2 * pnorm(-abs(re / s)), tau2 = tau2, I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0) }
R$rolling_sel_local <- dl(W$d_sel_local, W$se_sel_local); R$rolling_sel_recal <- dl(W$d_sel_recal, W$se_sel_recal)
R$rolling_fixed7_local <- dl(W$d_fixed7_local, W$se_fixed7_local)
R$rolling_sel_pub12 <- dl(W$d_pub12, W$se_pub12); R$rolling_sel_pub36 <- dl(W$d_pub36, W$se_pub36)
R$rolling_rel_sel <- 100 * R$rolling_sel_local[["est"]] / mean(W$IBS_mhap)
write.csv(W, OUT("rolling_reselected.csv"), row.names = FALSE)

# ---------- C. bootstrap of the whole rolling analysis (patients resampled within calendar year) ----------
pooled_point <- function(rr) { vals <- sapply(2019:2022, function(w) { tr <- rr[rr$year < w, ]; te <- if (w == 2022) rr[rr$year >= w, ] else rr[rr$year == w, ]
    z <- roll[[w - 2018]]; tri <- impute_train(tr, seed = 1); tei <- impute_test_batch(tr, te, seed = 2)   # batch test imputation (see note)
    sw <- score_window(tri, tei, z$family, z$vars, boot = 0); c(sel = sw$d_sel_local, fixed = sw$d_fixed7_local, n = nrow(te)) })
  c(sel = sum(vals["sel", ] * vals["n", ]) / sum(vals["n", ]), fixed = sum(vals["fixed", ] * vals["n", ]) / sum(vals["n", ])) }
yrs <- split(seq_len(n), r$year)
# Note: this bootstrap (about 40 minutes) imputes each window's test patients together (impute_test_batch); repeating it with
# patient-by-patient imputation would take about 3 hours. With SKIP_BOOT=1 the saved bootstrap results are reused.
if (Sys.getenv("SKIP_BOOT") == "1") { old <- jsonlite::fromJSON(OUT("nested_rolling.json")); R$rolling_dependence_bootstrap <- old$rolling_dependence_bootstrap
  R$rolling_dl_se <- c(sel = (R$rolling_sel_local[["hi"]] - R$rolling_sel_local[["lo"]]) / 3.92, fixed = (R$rolling_fixed7_local[["hi"]] - R$rolling_fixed7_local[["lo"]]) / 3.92)
  write_json(R, OUT("nested_rolling.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
  options(width = 220); print(R$nested_cv, digits = 4); print(sel_freq); print(W, digits = 3); str(R[grep("^rolling", names(R))]); quit(save = "no") }
B <- 200
bt <- mclapply(1:B, function(b) { set.seed(5000 + b); i <- unlist(lapply(yrs, function(ix) ix[sample.int(length(ix), replace = TRUE)]))
  rr <- r[i, ]; tryCatch(pooled_point(rr), error = function(e) c(sel = NA, fixed = NA)) }, mc.cores = 2)
bt <- do.call(rbind, bt); pt <- pooled_point(r)
R$rolling_dependence_bootstrap <- list(B = sum(complete.cases(bt)), point = as.list(pt),
  sel = c(lo = unname(quantile(bt[, "sel"], .025, na.rm = TRUE)), hi = unname(quantile(bt[, "sel"], .975, na.rm = TRUE)), se = sd(bt[, "sel"], na.rm = TRUE)),
  fixed = c(lo = unname(quantile(bt[, "fixed"], .025, na.rm = TRUE)), hi = unname(quantile(bt[, "fixed"], .975, na.rm = TRUE)), se = sd(bt[, "fixed"], na.rm = TRUE)))
R$rolling_dl_se <- c(sel = (R$rolling_sel_local[["hi"]] - R$rolling_sel_local[["lo"]]) / 3.92, fixed = (R$rolling_fixed7_local[["hi"]] - R$rolling_fixed7_local[["lo"]]) / 3.92)
write_json(R, OUT("nested_rolling.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
options(width = 220); print(R$nested_cv, digits = 4); print(sel_freq); print(R$nested_cv_family_frequency)
print(W, digits = 3); str(R[grep("^rolling", names(R))])
