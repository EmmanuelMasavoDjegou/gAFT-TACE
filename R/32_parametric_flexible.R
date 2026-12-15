# 32_parametric_flexible.R : parametric and flexible parametric models on the development cohort, using the Cox-selected terms (script 31).
# Standard parametric PH/AFT/PO models, gamma and generalized gamma (with nested likelihood-ratio tests), Royston-Parmar PH and PO
# spline models (0-5 knots), piecewise exponential models; one full-likelihood AIC/BIC table; 5.9 standard-error comparison;
# explained variation R2_P; exploratory PH / AFT / PO plots by group.
suppressMessages(library(jsonlite)); source("R/utils_models.R"); set.seed(7)
I <- readRDS("data/_imputed_main.rds"); dev <- I$dev; CX <- readRDS("results/main/cox_fit.rds"); list2env(CX[c("SEL", "spec", "inv")], globalenv()); make_X <- CX$make_X; environment(make_X) <- globalenv()
TERMS <- CX$TERMS; DD <- cbind(dev[c("time", "status")], make_X(dev)); P <- list(); M <- list()

# ---- standard families ----
for (dz in c("exponential", "weibull", "loglogistic", "lognormal")) M[[dz]] <- fit_sr(DD, TERMS, dz)
M$gompertz <- fit_gompertz(DD, TERMS)
M$gamma <- fit_gg(DD, TERMS, "gamma")
# generalized gamma from two starts (default and the gamma solution with Q = sigma); the better optimum is kept, so the GG
# log-likelihood can never fall below that of its gamma special case
gg_a <- fit_gg(DD, TERMS, "none"); gg_b <- fit_gg(DD, TERMS, "none", start = c(M$gamma$par, Q = M$gamma$sigma))
M$gengamma <- if (gg_b$loglik > gg_a$loglik) gg_b else gg_a
P_gg_starts <- c(default = gg_a$loglik, from_gamma = gg_b$loglik)
M$gg_weibull <- fit_gg(DD, TERMS, "weibull"); M$gg_lognormal <- fit_gg(DD, TERMS, "lognormal")
# likelihood-convention checks: the generic fitter and survreg must agree for the same model
P$convention <- list(weibull_survreg = M$weibull$loglik, weibull_generic = M$gg_weibull$loglik,
  lognormal_survreg = M$lognormal$loglik, lognormal_generic = M$gg_lognormal$loglik)
# ---- flexible models ----
for (m in 0:5) { M[[paste0("rp_h", m)]] <- fit_rp(DD, TERMS, m, "hazard"); M[[paste0("rp_o", m)]] <- fit_rp(DD, TERMS, m, "odds") }
P$convention$rp_h0_vs_weibull <- c(M$rp_h0$loglik, M$weibull$loglik); P$convention$rp_o0_vs_loglogistic <- c(M$rp_o0$loglik, M$loglogistic$loglik)
for (J in c(4, 6, 8, 10)) M[[paste0("pwe", J)]] <- fit_pwe(DD, TERMS, J)

lab <- function(k) switch(k, exponential = "Exponential (PH/AFT)", weibull = "Weibull (PH/AFT)", loglogistic = "Log-logistic (AFT/PO)", lognormal = "Lognormal (AFT)",
  gompertz = "Gompertz (PH)", gamma = "Gamma (AFT)", gengamma = "Generalized gamma (AFT)", gg_weibull = NA, gg_lognormal = NA,
  if (grepl("^rp_h", k)) paste0("Royston-Parmar PH, ", sub("rp_h", "", k), " knots") else if (grepl("^rp_o", k)) paste0("Royston-Parmar PO, ", sub("rp_o", "", k), " knots")
  else paste0("Piecewise exponential, ", sub("pwe", "", k), " intervals"))
tab <- do.call(rbind, lapply(names(M), function(k) { l <- lab(k); if (is.na(l)) return(NULL)
  data.frame(key = k, model = l, k = M[[k]]$k, loglik = M[[k]]$loglik, AIC = M[[k]]$AIC, BIC = M[[k]]$BIC, BIC_d = M[[k]]$BIC_d) }))
tab$dAIC <- tab$AIC - min(tab$AIC); tab$dBIC <- tab$BIC - min(tab$BIC); tab$dBIC_d <- tab$BIC_d - min(tab$BIC_d); tab <- tab[order(tab$AIC), ]; P$aic_table <- tab
P$n_obs <- nrow(DD); P$n_events <- sum(DD$status); P$gg_starts <- P_gg_starts
# optimizer diagnostics for every custom fit: convergence code, starts reaching the optimum, max |gradient|, Hessian checks
P$fit_diag <- lapply(M[sapply(M, function(m) !is.null(m$diag))], function(m) m$diag)

# ---- nested likelihood-ratio tests inside the generalized gamma ----
gg <- M$gengamma; lr <- function(a, b, df = 1) { s <- 2 * (a$loglik - b$loglik); c(stat = s, p = 1 - pchisq(s, df)) }
P$gg <- list(Q = unname(gg$Q), Q_se = unname(gg$se[length(gg$se)]), sigma = unname(gg$sigma), Q_ci = unname(gg$Q + c(-1.96, 1.96) * gg$se[length(gg$se)]), loglik = gg$loglik, loglik_gamma = M$gamma$loglik,
  vs_weibull = lr(gg, M$gg_weibull), vs_lognormal = lr(gg, M$gg_lognormal), vs_gamma = lr(gg, M$gamma))

# ---- explained variation R2_P: V_P / (V_P + sigma^2 var(eps)) ----
vps <- function(lp) var(lp)
r2p <- list(
  weibull = { lp <- M$weibull$lp(DD); vps(lp) / (vps(lp) + M$weibull$sigma^2 * pi^2 / 6) },
  loglogistic = { lp <- M$loglogistic$lp(DD); vps(lp) / (vps(lp) + M$loglogistic$sigma^2 * pi^2 / 3) },
  lognormal = { lp <- M$lognormal$lp(DD); vps(lp) / (vps(lp) + M$lognormal$sigma^2) },
  gengamma = { lp <- gg$lp(DD); vps(lp) / (vps(lp) + gg$sigma^2 * trigamma(1 / gg$Q^2) / gg$Q^2) },   # var of standard GG error = trigamma(Q^-2)/Q^2
  gompertz = { lp <- M$gompertz$lp(DD); vps(lp) / (vps(lp) + pi^2 / 6) })
best_rp_h <- tab$key[grepl("^rp_h", tab$key)][1]; best_rp_o <- tab$key[grepl("^rp_o", tab$key)][1]
r2p$rp_hazard <- { lp <- M[[best_rp_h]]$lp(DD); vps(lp) / (vps(lp) + pi^2 / 6) }
r2p$rp_odds <- { lp <- M[[best_rp_o]]$lp(DD); vps(lp) / (vps(lp) + pi^2 / 3) }
P$R2P <- r2p; P$best_rp <- c(hazard = best_rp_h, odds = best_rp_o)

# ---- 5.9: Cox vs Weibull PH standard errors; Table 6.3: Cox vs Royston-Parmar PH ----
w <- M$weibull$fit; a <- coef(w)[TERMS]; s <- w$scale; Vw <- vcov(w)     # last row/col of vcov is log(scale)
bW <- -a / s; seW <- sapply(TERMS, function(v) { g <- c(-1 / s, a[v] / s); idx <- c(v, "Log(scale)")   # d(-a/s)/da = -1/s ; d(-a/s)/dlog s = a/s
  sqrt(as.numeric(t(g) %*% Vw[idx, idx] %*% g)) })
cx <- CX$fcox; rph <- M[[best_rp_h]]
P$se_compare <- data.frame(term = TERMS, cox_b = coef(cx)[TERMS], cox_se = sqrt(diag(vcov(cx)))[TERMS], weib_b = bW, weib_se = seW,
  rp_b = rph$par[TERMS], rp_se = rph$se[match(TERMS, names(rph$par))], row.names = NULL)
P$se_ratio_weibull_over_cox <- c(summary(P$se_compare$weib_se / P$se_compare$cox_se))
P$se_ratio_rp_over_cox <- c(summary(P$se_compare$rp_se / P$se_compare$cox_se))
# generalized gamma coefficients as time ratios
P$gg_coef <- data.frame(term = names(gg$par), est = gg$par, se = gg$se, TR = exp(gg$par), lo = exp(gg$par - 1.96 * gg$se), hi = exp(gg$par + 1.96 * gg$se), row.names = NULL)

# ---- exploratory plots by group: PH (log cumulative hazard), AFT (percentile-percentile), PO (log odds) ----
grp <- list(multi = dev$multi, varices = dev$varices, smoking = dev$smoking, dm = dev$dm,
  afp_high = as.integer(dev$afp > median(dev$afp)), size_high = as.integer(dev$size > median(dev$size)), alb_low = as.integer(dev$alb < median(dev$alb)))
gq <- lapply(names(grp), function(v) { g <- grp[[v]]; f <- survfit(Surv(dev$time, dev$status) ~ g)
  qq <- quantile(f, probs = seq(.1, .9, .1))$quantile; ok <- complete.cases(t(qq)); q0 <- qq[1, ok]; q1 <- qq[2, ok]
  slope <- unname(coef(lm(q1 ~ 0 + q0))); r2 <- 1 - sum((q1 - slope * q0)^2) / sum((q1 - mean(q1))^2)
  sd_logratio <- sd(log(q1 / q0))
  tt <- seq(3, 48, 3); s <- summary(f, times = tt, extend = TRUE); S0 <- s$surv[s$strata == levels(s$strata)[1]]; S1 <- s$surv[s$strata == levels(s$strata)[2]]
  okk <- S0 > .02 & S1 > .02 & S0 < .99 & S1 < .99
  dPH <- log(-log(S1[okk])) - log(-log(S0[okk])); dPO <- qlogis(S1[okk]) - qlogis(S0[okk])
  list(var = v, qq_slope = slope, qq_r2 = r2, sd_log_percentile_ratio = sd_logratio, lch_diff_range = range(dPH), logodds_diff_range = range(dPO),
       q0 = q0, q1 = q1, t = tt[okk], dPH = dPH, dPO = dPO) })
names(gq) <- names(grp); P$group_plots <- lapply(gq, function(z) z[c("var", "qq_slope", "qq_r2", "sd_log_percentile_ratio", "lch_diff_range", "logodds_diff_range")])
saveRDS(list(M = M, tab = tab, gq = gq), "results/main/param_fits.rds")
write_json(P, "results/main/parametric.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)

pdf("results/main/fig/group_plots.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
cols <- c("#1f4e79", "#c0504d", "#4f8a3c", "#8064a2", "#f79646", "#4bacc6", "#7f7f7f"); nm <- c("Multiple tumors", "Varices", "Smoking", "Diabetes", "AFP > median", "Size > median", "Albumin < median")
rng <- range(unlist(lapply(gq, `[[`, "dPH"))); plot(NA, xlim = c(3, 48), ylim = rng, xlab = "Months", ylab = "Difference in log cumulative hazard")
for (k in seq_along(gq)) lines(gq[[k]]$t, gq[[k]]$dPH, col = cols[k], lwd = 2); abline(h = 0, lty = 3); title("(a) PH: flat if proportional", adj = 0, cex.main = 1)
rng <- range(c(0, unlist(lapply(gq, function(z) c(z$q0, z$q1))))); plot(NA, xlim = rng, ylim = rng, xlab = "Percentile, reference group (months)", ylab = "Percentile, index group (months)")
for (k in seq_along(gq)) { points(gq[[k]]$q0, gq[[k]]$q1, col = cols[k], pch = 16, cex = .6); abline(0, gq[[k]]$qq_slope, col = cols[k], lty = 2) }
abline(0, 1, lty = 3); title("(b) AFT: straight line through 0", adj = 0, cex.main = 1)
rng <- range(unlist(lapply(gq, `[[`, "dPO"))); plot(NA, xlim = c(3, 48), ylim = rng, xlab = "Months", ylab = "Difference in log odds of survival")
for (k in seq_along(gq)) lines(gq[[k]]$t, gq[[k]]$dPO, col = cols[k], lwd = 2); abline(h = 0, lty = 3); title("(c) PO: flat if proportional odds", adj = 0, cex.main = 1)
legend("bottomleft", nm, col = cols, lwd = 2, bty = "n", cex = .7); dev.off()
print(tab, digits = 6, row.names = FALSE); str(P$gg); print(unlist(P$convention)); print(unlist(r2p)); print(P$se_ratio_weibull_over_cox); print(P$se_ratio_rp_over_cox)
print(do.call(rbind, lapply(P$group_plots, function(z) c(z$qq_slope, z$qq_r2, z$sd_log_percentile_ratio))))
