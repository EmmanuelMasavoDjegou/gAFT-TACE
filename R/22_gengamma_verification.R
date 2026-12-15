# 22_gengamma_verification.R : mathematical and numerical verification of the generalized gamma AFT model
#   1. identities of the implementation (density = -dS/dt, density integrates to 1, monotone survival, Q < 0 branch)
#   2. special cases: Q -> 0 lognormal, Q = 1 Weibull, Q = sigma gamma
#   3. the fitted model: convergence from many starting values, gradient and Hessian at the optimum, profile-likelihood CI for Q
#   4. the median formula in the model-equation table
#   writes data/_dev_imputed_for_check.csv (patient-level; excluded from distribution) for the independent Python fit
source("R/utils_selection.R"); suppressMessages(library(jsonlite)); set.seed(2035)
OUT <- function(f) file.path("results/leakfree", f); R <- list()
lf <- readRDS(OUT("leakfree_fit.rds")); M <- lf$B$model; devi <- lf$devi; vali <- lf$vali; vars <- lf$B$vars
dens <- function(t, mu, s, Q) exp(gg_logf((log(t) - mu) / s, Q, s, log(t)))
Sfun <- function(t, mu, s, Q) gg_S((log(t) - mu) / s, Q)
# 1. identities over a grid of parameter values
cases <- expand.grid(mu = c(2, 3.5), s = c(0.6, 1.2), Q = c(-0.8, -0.3, 0.3, 0.6247, 1.4))
chk <- t(apply(cases, 1, function(p) { mu <- p[1]; s <- p[2]; Q <- p[3]
  tt <- exp(seq(mu - 3 * s, mu + 3 * s, length.out = 25)); h <- tt * 1e-5
  dnum <- -(Sfun(tt + h, mu, s, Q) - Sfun(tt - h, mu, s, Q)) / (2 * h)
  integ <- integrate(function(t) dens(t, mu, s, Q), 0, Inf, rel.tol = 1e-10, subdivisions = 2000)$value
  ss <- Sfun(exp(seq(-5, 10, 0.05)), mu, s, Q)
  c(max_rel_err_density = max(abs(dnum - dens(tt, mu, s, Q)) / dens(tt, mu, s, Q)), integral = integ,
    monotone = all(diff(ss) <= 1e-12), range_ok = all(ss >= 0 & ss <= 1)) }))
R$identities <- list(max_rel_err_density = max(chk[, 1]), integral_min = min(chk[, 2]), integral_max = max(chk[, 2]),
                     all_monotone = all(chk[, 3] == 1), all_in_unit = all(chk[, 4] == 1), n_cases = nrow(cases))
# 2. special cases
tt <- exp(seq(0, 5, length.out = 60)); mu <- 3; s <- 0.8
R$limit_lognormal <- max(abs(Sfun(tt, mu, s, 1e-4) - (1 - pnorm((log(tt) - mu) / s))))
R$limit_lognormal_Q0 <- max(abs(Sfun(tt, mu, s, 0) - (1 - pnorm((log(tt) - mu) / s))))
R$weibull_Q1 <- max(abs(Sfun(tt, mu, s, 1) - exp(-exp((log(tt) - mu) / s))))
g <- 1 / s^2; R$gamma_Q_eq_sigma <- max(abs(Sfun(tt, mu, s, s) - pgamma(tt, shape = g, rate = g / exp(mu), lower.tail = FALSE)))
# 3. fitted model
X <- cbind(1, as.matrix(devi[vars])); lt <- log(devi$time); st <- devi$status
nll <- function(p) { b <- p[seq_len(ncol(X))]; sc <- exp(p[ncol(X) + 1]); q <- p[ncol(X) + 2]; w <- as.numeric((lt - X %*% b) / sc)
  -sum(ifelse(st == 1, gg_logf(w, q, sc, lt), log(pmax(gg_S(w, q), 1e-300)))) }
p_hat <- c(M$coef, log(M$scale), M$Q)
R$Q <- M$Q; R$scale <- M$scale; R$loglik <- M$loglik; R$n <- nrow(devi); R$events <- sum(st)
gr <- sapply(seq_along(p_hat), function(j) { e <- rep(0, length(p_hat)); e[j] <- 1e-5 * max(1, abs(p_hat[j])); (nll(p_hat + e) - nll(p_hat - e)) / (2 * e[j]) })
H <- optimHess(p_hat, nll); ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
R$max_abs_gradient <- max(abs(gr)); R$hessian_min_eigen <- min(ev); R$hessian_condition <- max(ev) / min(ev)
starts <- lapply(1:20, function(k) p_hat + rnorm(length(p_hat), 0, c(rep(0.3, ncol(X)), 0.3, 0.5)))
fits <- sapply(starts, function(p0) { o <- optim(p0, nll, method = "BFGS", control = list(maxit = 5000, reltol = 1e-12)); c(nll = o$value, Q = o$par[length(o$par)], conv = o$convergence) })
R$multistart <- list(n = ncol(fits), converged = sum(fits["conv", ] == 0), reached_optimum = sum(fits["nll", ] < -M$loglik + 1e-3), best_minus_fit = min(fits["nll", ]) + M$loglik,
                     max_nll_gap_converged = max(fits["nll", fits["conv", ] == 0]) + M$loglik, Q_range = range(fits["Q", fits["conv", ] == 0 & fits["nll", ] < -M$loglik + 1e-3]))
se <- sqrt(diag(solve(H))); R$Q_wald <- M$Q + c(-1, 1) * 1.96 * se[length(se)]
prof <- function(q) { o <- optim(p_hat[-length(p_hat)], function(p) nll(c(p, q)), method = "BFGS", control = list(maxit = 3000, reltol = 1e-12)); o$value }
pfun <- function(q) 2 * (prof(q) + M$loglik) - qchisq(0.95, 1)
R$Q_profile <- c(uniroot(pfun, c(0.2, M$Q), tol = 1e-6)$root, uniroot(pfun, c(M$Q, 1.1), tol = 1e-6)$root); R$profile_dev_at_0 <- 2 * (prof(1e-6) + M$loglik); R$profile_dev_at_1 <- 2 * (prof(1) + M$loglik)
R$lrt_vs_lognormal_p <- pchisq(R$profile_dev_at_0, 1, lower.tail = FALSE); R$lrt_vs_weibull_p <- pchisq(R$profile_dev_at_1, 1, lower.tail = FALSE)
# 4. median formula of the equation table versus numerical root of S(t) = 0.5
w50 <- uniroot(function(z) gg_S(z, M$Q) - 0.5, c(-10, 10), tol = 1e-12)$root
lpv <- M$lp(vali); med_formula <- exp(lpv + M$scale * w50)
med_root <- sapply(lpv, function(l) uniroot(function(t) Sfun(t, l, M$scale, M$Q) - 0.5, c(1e-6, 1e5), tol = 1e-10)$root)
R$w50 <- w50; R$median_formula_max_rel_err <- max(abs(med_formula / med_root - 1))
# extrapolation: share of predicted median survival beyond the longest observed follow-up
R$max_followup_months <- max(r_all <- raw_analysis()$time); R$share_val_median_beyond_followup <- mean(med_formula > R$max_followup_months)
R$share_val_median_beyond_60 <- mean(med_formula > 60)
# export for the independent check (patient-level; data/ is not distributed)
write.csv(cbind(devi[c("time", "status", vars)]), "data/_dev_imputed_for_check.csv", row.names = FALSE)
write.csv(cbind(vali[c("time", "status", vars)], S12 = M$S(vali)[, 12], S36 = M$S(vali)[, 36]), "data/_val_pred_for_check.csv", row.names = FALSE)
write_json(R, OUT("gengamma_verification.json"), auto_unbox = TRUE, digits = 10, pretty = TRUE); str(R)
