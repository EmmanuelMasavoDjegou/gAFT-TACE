# 33_parametric_checks.R : model checking on the development cohort for the parametric finalists.
# Residuals (standardized, Cox-Snell, martingale, sign-reversed deviance, score), influence (delta-betas, likelihood displacement, F_i, C_i)
# with refits, observed vs fitted survival in five risk groups, and the Weibull common-shape test of proportional hazards.
suppressMessages(library(jsonlite)); source("R/utils_models.R")
I <- readRDS("data/_imputed_main.rds"); dev <- I$dev; CX <- readRDS("results/main/cox_fit.rds"); list2env(CX[c("SEL", "spec", "inv")], globalenv())
make_X <- CX$make_X; environment(make_X) <- globalenv(); TERMS <- CX$TERMS; DD <- cbind(dev[c("time", "status")], make_X(dev))
PF <- readRDS("results/main/param_fits.rds"); M <- PF$M; K <- list()
ga <- M$gamma; gg <- M$gengamma
# precise covariance for the generalized gamma (numerical Hessian of the full log-likelihood)
# covariances come from fit_ml (numerical Hessian, checked for positive definiteness and conditioning)
stopifnot(isTRUE(gg$diag$hess_ok), isTRUE(ga$diag$hess_ok))
K$gg_Q <- c(Q = unname(gg$Q), se = unname(gg$se[length(gg$se)])); K$gg_Q_ci <- K$gg_Q[1] + c(-1.96, 1.96) * K$gg_Q[2]
K$fit_diag <- list(gamma = ga$diag, gengamma = gg$diag)
K$gamma_coef <- data.frame(term = names(ga$par), est = ga$par, se = ga$se, TR = exp(ga$par), lo = exp(ga$par - 1.96 * ga$se), hi = exp(ga$par + 1.96 * ga$se), row.names = NULL)
K$gamma_sigma <- c(sigma = unname(ga$sigma), Q = unname(ga$Q))

# ---- residuals ----
resid_set <- function(S_at_t, lp) { rC <- -log(pmax(S_at_t, 1e-300)); rM <- dev$status - rC
  rD <- sign(rM) * sqrt(-2 * (rM + dev$status * log(pmax(dev$status - rM, 1e-300)))); list(rC = rC, rM = rM, rD_aft = -rD, lp = lp) }
S_own <- function(f) exp(f$logS(f$par, if (!is.null(f$Xfun)) f$Xfun(DD) else as.matrix(DD[TERMS]), dev$time))
R_ga <- resid_set(S_own(ga), ga$lp(DD))
wb <- M$weibull; zW <- (log(dev$time) - wb$lp(DD)) / wb$sigma; R_wb <- resid_set(exp(-exp(zW)), wb$lp(DD))
rpo <- M[[PF$tab$key[grepl("^rp_o", PF$tab$key)][1]]]; R_rp <- resid_set(S_own(rpo), -rpo$lp(DD))
cs_slope <- function(r) { k <- survfit(Surv(r$rC, dev$status) ~ 1); ok <- k$surv > 0.02; unname(coef(lm(-log(k$surv[ok]) ~ 0 + k$time[ok]))) }
cs_maxdev <- function(r) { k <- survfit(Surv(r$rC, dev$status) ~ 1); ok <- k$surv > 0.02; max(abs(-log(k$surv[ok]) - k$time[ok])) }
K$coxsnell <- list(gamma = c(slope = cs_slope(R_ga), maxdev = cs_maxdev(R_ga)), weibull = c(slope = cs_slope(R_wb), maxdev = cs_maxdev(R_wb)),
  rp_odds = c(slope = cs_slope(R_rp), maxdev = cs_maxdev(R_rp)))
K$deviance_vs_lp_cor <- c(gamma = cor(R_ga$rD_aft, R_ga$lp, method = "spearman"), weibull = cor(R_wb$rD_aft, R_wb$lp, method = "spearman"))
# deviance residuals against each continuous predictor: Spearman correlation with lowess shape (functional form after fitting)
K$deviance_vs_covariate <- sapply(names(BASEFORM), function(v) cor(R_ga$rD_aft, dev[[v]], method = "spearman"))

# ---- influence for the gamma AFT model ----
inf <- influence_ml(ga); sdb <- sweep(inf$dbeta, 2, ga$se, "/"); colnames(sdb) <- names(ga$par)
top <- unique(c(order(-inf$LD)[1:5], order(-inf$C)[1:3], order(-inf$F)[1:3]))
refit <- function(drop) { f <- fit_gg(DD[-drop, ], TERMS, "gamma", start = ga$par, nstart = 2, hess = FALSE); f$par }
base_tr <- exp(ga$par[TERMS])
K$influence <- list(max_abs_std_dbeta = apply(abs(sdb), 2, max), top_LD = data.frame(id = dev$id[order(-inf$LD)[1:5]], LD = sort(inf$LD, decreasing = TRUE)[1:5]),
  top_F = dev$id[order(-inf$F)[1:3]], top_C = dev$id[order(-inf$C)[1:3]], flagged = dev$id[top],
  flagged_values = dev[top, c("id", "time", "status", "afp", "alb", "bili", "cr", "hgb", "size", "multi", "varices", "smoking", "dm")])
K$influence$refit_each <- t(sapply(top, function(i) round(exp(refit(i)[TERMS]) / base_tr, 3)))
K$influence$refit_all_maxratio <- { r <- exp(refit(top)[TERMS]) / base_tr; c(min = min(r), max = max(r)) }

# ---- observed vs fitted survival in five risk groups ----
grid <- 1:60; Sga <- ga$S(DD, grid); grpq <- cut(-ga$lp(DD), quantile(-ga$lp(DD), 0:5 / 5), include.lowest = TRUE, labels = FALSE)
cx <- CX$fcox; bh <- basehaz(cx, centered = FALSE); H0 <- approx(bh$time, bh$hazard, grid, method = "constant", rule = 2, f = 0)$y
Scx <- exp(-outer(exp(predict(cx, type = "lp", reference = "zero")), H0))
og <- lapply(1:5, function(g) { k <- survfit(Surv(time, status) ~ 1, dev[grpq == g, ]); s <- summary(k, times = c(12, 24, 36), extend = TRUE)$surv
  list(km = s, gamma = colMeans(Sga[grpq == g, c(12, 24, 36)]), cox = colMeans(Scx[grpq == g, c(12, 24, 36)]), n = sum(grpq == g)) })
K$risk_groups <- og; K$risk_groups_maxabs <- c(gamma = max(sapply(og, function(o) max(abs(o$km - o$gamma)))), cox = max(sapply(og, function(o) max(abs(o$km - o$cox)))))

# ---- Weibull common-shape test of proportional hazards across groups ----
grpv <- list(multi = "multi", varices = "varices", smoking = "smoking", dm = "dm")
grpv2 <- list(afp_high = as.integer(dev$afp > median(dev$afp)), size_high = as.integer(dev$size > median(dev$size)), alb_low = as.integer(dev$alb < median(dev$alb)))
shape_test <- function(g, others) { d0 <- cbind(DD, g = g); f <- as.formula(paste("Surv(time, status) ~", paste(others, collapse = " + ")))
  sep <- sum(sapply(0:1, function(k) survreg(f, d0[d0$g == k, ], dist = "weibull")$loglik[2]))
  fc <- as.formula(paste("Surv(time, status) ~ (", paste(others, collapse = " + "), ") * g")); com <- survreg(fc, d0, dist = "weibull")$loglik[2]
  s <- 2 * (sep - com); c(stat = s, p = 1 - pchisq(s, 1)) }
st <- list(); for (v in names(grpv)) st[[v]] <- shape_test(dev[[v]], setdiff(TERMS, v))
for (v in names(grpv2)) { drop <- switch(v, afp_high = grep("^afp", TERMS, value = TRUE), size_high = "size", alb_low = "alb"); st[[v]] <- shape_test(grpv2[[v]], setdiff(TERMS, drop)) }
K$weibull_shape_tests <- st
saveRDS(list(ga = ga, inf = inf, R_ga = R_ga, R_wb = R_wb, R_rp = R_rp, og = og), "results/main/param_checks.rds")
write_json(K, "results/main/param_checks.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)

pdf("results/main/fig/param_checks.pdf", width = 10, height = 6.4); par(mfrow = c(2, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
cols <- c("#1f4e79", "#c0504d", "#4f8a3c")
plot(NA, xlim = c(0, 3.5), ylim = c(0, 3.5), xlab = "Cox-Snell residual", ylab = "Cumulative hazard of residual")
for (k in 1:3) { r <- list(R_ga, R_wb, R_rp)[[k]]; km <- survfit(Surv(r$rC, dev$status) ~ 1); points(km$time, -log(km$surv), col = cols[k], pch = 16, cex = .3) }
abline(0, 1, lty = 2); legend("topleft", c("Gamma AFT", "Weibull PH", "RP odds, 3 knots"), col = cols, pch = 16, bty = "n", cex = .8); title("(a) Cox-Snell", adj = 0, cex.main = 1)
plot(R_ga$lp, R_ga$rD_aft, pch = 16, cex = .4, col = "#1f4e79", xlab = "Linear predictor (log time scale)", ylab = "Deviance residual (sign reversed)")
lines(lowess(R_ga$lp, R_ga$rD_aft), col = "#c0504d", lwd = 2); abline(h = 0, lty = 3); title("(b) Deviance vs linear predictor", adj = 0, cex.main = 1)
plot(rank(dev$time), R_ga$rM, pch = 16, cex = .4, col = ifelse(dev$status == 1, "#1f4e79", "grey60"), xlab = "Rank of survival time", ylab = "Martingale residual")
title("(c) Martingale vs rank of time", adj = 0, cex.main = 1)
plot(rank(dev$time), sdb[, "size"], pch = 16, cex = .4, col = "#1f4e79", xlab = "Rank of survival time", ylab = "Standardized delta-beta, tumor size"); abline(h = 0, lty = 3)
title("(d) Delta-beta, tumor size", adj = 0, cex.main = 1)
plot(rank(dev$time), inf$LD, pch = 16, cex = .4, col = "#1f4e79", xlab = "Rank of survival time", ylab = "Likelihood displacement")
ii <- order(-inf$LD)[1:3]; text(rank(dev$time)[ii], inf$LD[ii], dev$id[ii], pos = 2, cex = .7); title("(e) Likelihood displacement", adj = 0, cex.main = 1)
plot(NA, xlim = c(0, 60), ylim = c(0, 1), xlab = "Months since first TACE", ylab = "Survival")
gcol <- c("#08306b", "#2171b5", "#6baed6", "#e6550d", "#a50f15")
for (g in 1:5) { k <- survfit(Surv(time, status) ~ 1, dev[grpq == g, ]); lines(k, col = gcol[g], conf.int = FALSE, lwd = 1); lines(grid, colMeans(Sga[grpq == g, ]), col = gcol[g], lwd = 2, lty = 2) }
title("(f) Observed vs fitted, risk fifths", adj = 0, cex.main = 1); dev.off()
str(K[c("gg_Q", "gg_Q_ci", "gamma_sigma", "coxsnell", "deviance_vs_lp_cor", "risk_groups_maxabs")]); print(K$gamma_coef); print(do.call(rbind, st)); print(K$influence$refit_all_maxratio); print(K$influence$top_LD)
