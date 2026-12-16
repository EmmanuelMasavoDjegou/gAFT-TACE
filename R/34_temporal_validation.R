# 34_temporal_validation.R : temporal validation (first TACE 2021-2023) of models frozen on the development cohort, against mHAP-III.
# No validation outcome is used for any choice; models were fixed by scripts 31-33.
suppressMessages({library(jsonlite); library(riskRegression)}); source("R/utils_models.R"); source("R/utils_metrics.R"); set.seed(2025)
I <- readRDS("data/_imputed_main.rds"); dev <- I$dev; val <- I$val
CX <- readRDS("results/main/cox_fit.rds"); list2env(CX[c("SEL", "spec", "inv")], globalenv()); make_X <- CX$make_X; environment(make_X) <- globalenv()
TERMS <- CX$TERMS; DD <- cbind(dev[c("time", "status")], make_X(dev)); DV <- cbind(val[c("time", "status")], make_X(val))
PF <- readRDS("results/main/param_fits.rds"); M <- PF$M; G <- 1:48; V <- list(n = nrow(val), events = sum(val$status))

# ---- predictions S(t), t = 1..48 ----
cox_S <- function(f, Xd, Xv) { bh <- basehaz(f, centered = FALSE); H0 <- approx(bh$time, bh$hazard, G, method = "constant", rule = 2, f = 0)$y
  lp <- as.numeric(as.matrix(Xv[names(coef(f))]) %*% coef(f)); exp(-outer(exp(lp), H0)) }
S <- list()
S$gamma <- M$gamma$S(DV, G); S$gengamma <- M$gengamma$S(DV, G); S$weibull <- M$weibull$S(DV, G)
kpo <- PF$tab$key[grepl("^rp_o", PF$tab$key)][1]; S$rp_odds <- M[[kpo]]$S(DV, G)
S$cox <- cox_S(CX$fcox, DD, DV)
six <- c("lafp", "alb", "size", "lbili", "age", "inr"); f6 <- coxph(as.formula(paste("Surv(time, status) ~", paste(six, collapse = "+"))), dev, ties = "breslow"); S$six <- cox_S(f6, dev, val)
# mHAP-III: (i) published 1- and 3-year predictions; (ii) published linear predictor with a development-cohort Breslow baseline (all horizons)
et <- sort(unique(dev$time[dev$status == 1])); dH <- sapply(et, function(u) sum(dev$time == u & dev$status == 1) / sum(exp(dev$mhap3)[dev$time >= u]))
H0m <- sapply(G, function(t) sum(dH[et <= t])); S$mhap <- exp(-outer(exp(val$mhap3), H0m))
Spub <- matrix(NA, nrow(val), 48); Spub[, 12] <- val$m3_1y; Spub[, 36] <- val$m3_3y
# sensitivity: gamma AFT with the size x multiple-tumor interaction flagged by the interaction screen in script 31
DDi <- DD; DDi$size_multi <- DD$size * DD$multi; DVi <- DV; DVi$size_multi <- DV$size * DV$multi
gi <- fit_gg(DDi, c(TERMS, "size_multi"), "gamma", start = c(M$gamma$par[1:(length(TERMS) + 1)], size_multi = 0, M$gamma$par[length(TERMS) + 2])); S$gamma_int <- gi$S(DVi, G)
V$interaction_dev <- list(coef = unname(gi$par["size_multi"]), se = unname(gi$se["size_multi"]), dAIC = gi$AIC - M$gamma$AIC)
NM <- c(gamma = "Gamma AFT (gAFT-TACE)", cox = "Cox (same predictors)", weibull = "Weibull PH", rp_odds = "Royston-Parmar PO", gengamma = "Generalized gamma AFT",
  six = "Six-predictor Cox", mhap = "mHAP-III (development baseline)", gamma_int = "Gamma AFT + size x multiple")

# ---- discrimination, overall accuracy, calibration ----
yv <- Surv(val$time, val$status); TT <- c(12, 24, 36)
uno <- function(risk, t) concordance(yv ~ risk, timewt = "n/G2", ymax = t, reverse = TRUE)$concordance
met <- function(Sm) { r <- list()
  for (t in TT) { r[[paste0("C", t)]] <- cindex(Sm, val, t); r[[paste0("Uno", t)]] <- uno(1 - Sm[, t], t)
    r[[paste0("OE", t)]] <- oe_ratio(Sm, val, t); r[[paste0("slope", t)]] <- cal_slope(Sm, val, t) }
  r$IBS <- mean(ibs_contrib(Sm, val)); r$RS_D <- unname(rs_D(-log(-log(pmax(pmin(Sm[, 24], 1 - 1e-9), 1e-9))) * -1, val)[c("D", "R2D")]) |> as.list() ; r }
V$metrics <- lapply(S, met)
V$metrics_mhap_published <- list(C12 = cindex(Spub, val, 12), C36 = cindex(Spub, val, 36), OE12 = oe_ratio(Spub, val, 12), OE36 = oe_ratio(Spub, val, 36),
  slope12 = cal_slope(Spub, val, 12), slope36 = cal_slope(Spub, val, 36))
# time-dependent AUC and Brier score with IPCW (riskRegression::Score), contrasts against mHAP-III (development baseline)
risk_at <- function(Sm) 1 - Sm[, TT]
SC <- Score(lapply(S[c("mhap", "gamma", "cox", "weibull", "rp_odds", "gengamma", "six")], risk_at), formula = Surv(time, status) ~ 1, data = val, times = TT,
  metrics = c("auc", "brier"), null.model = TRUE, conf.int = TRUE, contrasts = TRUE, summary = "ibs", cens.model = "km", B = 0, se.fit = TRUE)
V$auc <- as.data.frame(SC$AUC$score); V$auc_contrasts <- as.data.frame(SC$AUC$contrasts); V$brier <- as.data.frame(SC$Brier$score); V$brier_contrasts <- as.data.frame(SC$Brier$contrasts)
# published mHAP-III at 12 and 36 months on the same IPCW scale
SCp <- Score(list(mhap_pub12 = 1 - Spub[, 12]), formula = Surv(time, status) ~ 1, data = val, times = 12, metrics = c("auc", "brier"), cens.model = "km", null.model = FALSE)
SCp36 <- Score(list(mhap_pub36 = 1 - Spub[, 36]), formula = Surv(time, status) ~ 1, data = val, times = 36, metrics = c("auc", "brier"), cens.model = "km", null.model = FALSE)
V$mhap_pub_score <- list(auc12 = SCp$AUC$score$AUC, brier12 = SCp$Brier$score$Brier, auc36 = SCp36$AUC$score$AUC, brier36 = SCp36$Brier$score$Brier)

# ---- primary comparator: published mHAP-III predictions, at the horizons where they exist (12 and 36 months) ----
pubc <- lapply(c(12, 36), function(t) { rk <- list(mhap_pub = 1 - Spub[, t], gamma = 1 - S$gamma[, t], mhap_dev = 1 - S$mhap[, t])
  sc <- Score(rk, formula = Surv(time, status) ~ 1, data = val, times = t, metrics = c("auc", "brier"), null.model = FALSE, conf.int = TRUE, contrasts = TRUE, cens.model = "km")
  list(auc = as.data.frame(sc$AUC$score), auc_contrasts = as.data.frame(sc$AUC$contrasts), brier = as.data.frame(sc$Brier$score), brier_contrasts = as.data.frame(sc$Brier$contrasts)) })
names(pubc) <- c("t12", "t36"); V$published <- pubc
# calibration-in-the-large (observed Kaplan-Meier risk minus mean predicted risk, and O/E) versus calibration slope
citl <- function(Sm, t) { o <- km_risk(val, t); e <- mean(1 - Sm[, t]); c(observed = o, expected = e, difference = o - e, OE = o / e) }
V$citl <- list(gamma = lapply(c(t12 = 12, t24 = 24, t36 = 36), function(t) citl(S$gamma, t)), mhap_dev = lapply(c(t12 = 12, t24 = 24, t36 = 36), function(t) citl(S$mhap, t)),
               mhap_pub = lapply(c(t12 = 12, t36 = 36), function(t) citl(Spub, t)))

# ---- paired bootstrap of differences (gamma minus comparator), 2000 resamples of validation patients ----
B <- 2000; idx <- replicate(B, sample.int(nrow(val), replace = TRUE))
ibs_i <- lapply(S, function(Sm) ibs_contrib(Sm, val))
bdiff <- function(a, b) boot_mean(ibs_i[[a]] - ibs_i[[b]], idx)
V$ibs_diff <- lapply(c(mhap = "mhap", cox = "cox", weibull = "weibull", rp_odds = "rp_odds", six = "six"), function(b) bdiff("gamma", b))
cdiff <- function(a, b, t) { e <- sapply(1:B, function(k) { i <- idx[, k]; cindex(S[[a]][i, ], val[i, ], t) - cindex(S[[b]][i, ], val[i, ], t) })
  est <- cindex(S[[a]], val, t) - cindex(S[[b]], val, t); c(est = est, lo = unname(quantile(e, .025)), hi = unname(quantile(e, .975)), p = max(2 * min(mean(e >= 0), mean(e <= 0)), 1 / B)) }
V$c_diff <- lapply(c(mhap = "mhap", cox = "cox", six = "six"), function(b) sapply(TT, function(t) cdiff("gamma", b, t)))
S$mhap_pub <- Spub
V$c_diff_pub <- lapply(c(t12 = 12, t36 = 36), function(t) cdiff("gamma", "mhap_pub", t))
V$c_pub_vs_gamma <- list(C_gamma = cindex(S$gamma, val, 12), C_pub12 = cindex(Spub, val, 12), C_pub36 = cindex(Spub, val, 36))
# added information beyond mHAP-III (likelihood-ratio test in validation, Cox on the two linear predictors)
lpg <- -M$gamma$lp(DV); g0 <- coxph(yv ~ val$mhap3); g1 <- coxph(yv ~ lpg); g2 <- coxph(yv ~ val$mhap3 + lpg)
V$added_info <- list(gamma_given_mhap = c(stat = 2 * (g2$loglik[2] - g0$loglik[2]), p = 1 - pchisq(2 * (g2$loglik[2] - g0$loglik[2]), 1)),
  mhap_given_gamma = c(stat = 2 * (g2$loglik[2] - g1$loglik[2]), p = 1 - pchisq(2 * (g2$loglik[2] - g1$loglik[2]), 1)))

# ---- continuous NRI at 24 months, Kaplan-Meier version (Pencina et al. 2011), gamma vs mHAP-III ----
nri <- function(rn, ro, d, t) { up <- rn > ro; dn <- rn < ro; km1 <- function(s) if (sum(s) < 2) NA else 1 - summary(survfit(Surv(time, status) ~ 1, d[s, ]), times = t, extend = TRUE)$surv
  Pev <- km1(rep(TRUE, nrow(d))); pu <- mean(up); pd <- mean(dn); Fu <- km1(up); Fd <- km1(dn)
  ev <- (Fu * pu - Fd * pd) / Pev; ne <- ((1 - Fd) * pd - (1 - Fu) * pu) / (1 - Pev); c(nri = ev + ne, events = ev, nonevents = ne) }
V$nri24 <- nri(1 - S$gamma[, 24], 1 - S$mhap[, 24], val, 24)
bn <- t(sapply(1:500, function(k) { i <- idx[, k]; nri(1 - S$gamma[i, 24], 1 - S$mhap[i, 24], val[i, ], 24) }))
V$nri24_ci <- apply(bn, 2, quantile, c(.025, .975), na.rm = TRUE)
V$nri12 <- nri(1 - S$gamma[, 12], 1 - S$mhap[, 12], val, 12)

# ---- decision curves at 12 and 24 months ----
pts <- seq(0.1, 0.8, 0.05)
V$dca <- lapply(c(12, 24), function(t) data.frame(pt = pts, all = sapply(pts, function(p) net_benefit(rep(1, nrow(val)), val, p, t)),
  gamma = sapply(pts, function(p) net_benefit(1 - S$gamma[, t], val, p, t)), cox = sapply(pts, function(p) net_benefit(1 - S$cox[, t], val, p, t)),
  mhap = sapply(pts, function(p) net_benefit(1 - S$mhap[, t], val, p, t))))
names(V$dca) <- c("t12", "t24")
# calibration in fifths of predicted 24-month risk
cal5 <- function(Sm, t) { r <- 1 - Sm[, t]; g <- cut(r, quantile(r, 0:5 / 5), include.lowest = TRUE, labels = FALSE)
  t(sapply(1:5, function(k) c(pred = mean(r[g == k]), obs = 1 - summary(survfit(Surv(time, status) ~ 1, val[g == k, ]), times = t, extend = TRUE)$surv, n = sum(g == k)))) }
V$cal5 <- list(gamma24 = cal5(S$gamma, 24), mhap24 = cal5(S$mhap, 24), cox24 = cal5(S$cox, 24), gamma12 = cal5(S$gamma, 12), mhap12 = cal5(S$mhap, 12))
saveRDS(list(S = S, Spub = Spub), "results/main/val_preds.rds")      # patient-level predictions: never distributed
write_json(V, "results/main/validation.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)

pdf("results/main/fig/validation.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
cg <- V$cal5$gamma24; cm <- V$cal5$mhap24; plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "Predicted 24-month mortality", ylab = "Observed (Kaplan-Meier)")
abline(0, 1, lty = 3); points(cg[, "pred"], cg[, "obs"], pch = 16, col = "#1f4e79", type = "b"); points(cm[, "pred"], cm[, "obs"], pch = 17, col = "#c0504d", type = "b")
legend("topleft", c("Gamma AFT", "mHAP-III"), col = c("#1f4e79", "#c0504d"), pch = c(16, 17), bty = "n"); title("(a) Calibration, fifths, 24 months", adj = 0, cex.main = 1)
au <- V$auc; plot(NA, xlim = c(10, 38), ylim = c(0.55, 0.85), xlab = "Months", ylab = "Time-dependent AUC", xaxt = "n"); axis(1, TT)
for (m in c("mhap", "gamma", "cox")) { a <- au[au$model == m, ]; col <- c(mhap = "#c0504d", gamma = "#1f4e79", cox = "#4f8a3c")[m]; off <- c(mhap = -.6, gamma = 0, cox = .6)[m]
  points(a$times + off, a$AUC, pch = 16, col = col); arrows(a$times + off, a$lower, a$times + off, a$upper, angle = 90, code = 3, length = .03, col = col) }
legend("bottomleft", c("mHAP-III", "Gamma AFT", "Cox"), col = c("#c0504d", "#1f4e79", "#4f8a3c"), pch = 16, bty = "n"); title("(b) Discrimination", adj = 0, cex.main = 1)
dc <- V$dca$t24; plot(dc$pt, dc$gamma, type = "l", lwd = 2, col = "#1f4e79", ylim = c(-0.05, max(dc$all, dc$gamma) + .02), xlab = "Threshold 24-month mortality", ylab = "Net benefit")
lines(dc$pt, dc$mhap, lwd = 2, col = "#c0504d", lty = 2); lines(dc$pt, dc$all, col = "grey40"); abline(h = 0, col = "grey70")
legend("topright", c("Gamma AFT", "mHAP-III", "Treat all", "Treat none"), col = c("#1f4e79", "#c0504d", "grey40", "grey70"), lty = c(1, 2, 1, 1), bty = "n", cex = .8)
title("(c) Decision curve, 24 months", adj = 0, cex.main = 1); dev.off()
print(do.call(rbind, lapply(V$metrics, function(m) round(unlist(m), 3)))); print(V$auc[, 1:6]); print(V$auc_contrasts[, 1:7]); print(V$brier[, 1:6]); print(V$brier_contrasts[, 1:7])
str(V[c("ibs_diff", "c_diff", "added_info", "nri24", "nri24_ci", "metrics_mhap_published", "mhap_pub_score", "interaction_dev")])
writeLines(capture.output(sessionInfo()), "results/main/session_info.txt")
