# 06_aft_tace_model.R : Stage 2 - the AFT-TACE model
#   A. choice of error distribution (generalized gamma family) in the development cohort
#   B. why an AFT form: proportional-hazards check of mHAP-III, AFT quantile-quantile plots, residual diagnostics
#   C. time ratios (development fit and final fit on all patients) and bootstrap internal validation
#   D. temporal validation against mHAP-III: discrimination, Brier score over time, calibration, decision curves
#   E. clinical tools: nomogram and integer points chart (with validation of the points version)
#   F. frozen model for the prospective cohort
suppressMessages({library(survival); library(rms); library(riskRegression); library(jsonlite)})
source("R/utils_metrics.R"); set.seed(2027)
dir.create("results/aft_tace", showWarnings = FALSE)
OUT <- function(f) file.path("results/aft_tace", f); FIG <- function(f) file.path("results/figures", f)
d <- read.csv("data/analysis.csv")
d$afp <- exp(d$lafp); d$bili <- exp(d$lbili)
dev <- d[d$period == "dev", ]; val <- d[d$period == "val", ]
grid <- 1:48; R <- list()
COL <- c(mhap = "#7a7a7a", mhapaft = "#c9a227", cox7 = "#257de0", aft = "#e0573a", ens = "#111111")
X7 <- c("lafp", "alb", "lbili", "size", "multi", "varices", "ascites")
f7 <- Surv(time, status) ~ lafp + alb + lbili + size + multi + varices + ascites
lnS <- function(lp, s, t = grid) 1 - pnorm(outer(-lp, log(t), "+") / s)    # lognormal AFT survival matrix

# ============ A. error distribution ==========================================
gg_S <- function(w, Q) { if (abs(Q) < 1e-5) return(1 - pnorm(w)); g <- Q^-2; u <- g * exp(Q * w)
  if (Q > 0) pgamma(u, g, lower.tail = FALSE) else pgamma(u, g) }
gg_logf <- function(w, Q, s, lt) { if (abs(Q) < 1e-5) return(dnorm(w, log = TRUE) - log(s) - lt); g <- Q^-2
  log(abs(Q)) + g * log(g) - lgamma(g) + g * (Q * w - exp(Q * w)) - log(s) - lt }
X <- cbind(1, as.matrix(dev[X7])); lt <- log(dev$time); st <- dev$status
w0 <- survreg(f7, dev, dist = "weibull")
gg_nll <- function(p) { b <- p[1:8]; s <- exp(p[9]); Q <- p[10]; w <- (lt - X %*% b) / s
  -sum(ifelse(st == 1, gg_logf(w, Q, s, lt), log(pmax(gg_S(w, Q), 1e-300)))) }
gg <- optim(c(coef(w0), log(w0$scale), 1), gg_nll, method = "BFGS", hessian = TRUE, control = list(maxit = 1000))
Q <- gg$par[10]; Qse <- sqrt(diag(solve(gg$hessian)))[10]
dist_tab <- do.call(rbind, lapply(c("exponential", "weibull", "lognormal", "loglogistic"), function(ds) {
  f <- survreg(f7, dev, dist = ds); data.frame(distribution = ds, k = length(coef(f)) + (ds != "exponential"), loglik = f$loglik[2]) }))
dist_tab <- rbind(dist_tab, data.frame(distribution = "generalized gamma", k = 10, loglik = -gg$value))
dist_tab$AIC <- -2 * dist_tab$loglik + 2 * dist_tab$k
ll_gg <- -gg$value
dist_tab$LR_vs_gg <- ifelse(dist_tab$distribution %in% c("weibull", "lognormal"), 2 * (ll_gg - dist_tab$loglik), NA)
dist_tab$p_vs_gg <- ifelse(is.na(dist_tab$LR_vs_gg), NA, pchisq(dist_tab$LR_vs_gg, 1, lower.tail = FALSE))
write.csv(dist_tab, OUT("distribution_choice.csv"), row.names = FALSE)
R$gg_Q <- Q; R$gg_Q_ci <- Q + c(-1.96, 1.96) * Qse

# ============ B. why AFT: PH check of mHAP-III and AFT diagnostics ==========
zm <- cox.zph(coxph(Surv(time, status) ~ mhap3, dev), transform = "km")
z7 <- cox.zph(coxph(f7, dev), transform = "km")
R$ph_mhap3_p <- zm$table[1, 3]; R$ph_cox7_global_p <- z7$table["GLOBAL", 3]
R$ph_cox7_terms <- as.list(setNames(z7$table[X7, 3], X7))
fit_dev <- survreg(f7, dev, dist = "lognormal")
lp_dev <- predict(fit_dev, type = "lp"); s_dev <- fit_dev$scale
e_std <- (log(dev$time) - lp_dev) / s_dev                          # standardized residuals
cs_aft <- -log(pmax(1 - pnorm(e_std), 1e-12))                      # Cox-Snell residuals of the AFT model
dev_res <- residuals(fit_dev, type = "deviance")
qq_pair <- function(g) { p <- seq(0.1, 0.7, 0.05)
  q <- sapply(split(dev, g), function(x) quantile(survfit(Surv(time, status) ~ 1, x), probs = p)$quantile); q }
qq_multi <- qq_pair(dev$multi); qq_afp <- qq_pair(dev$lafp > median(dev$lafp))
pdf(FIG("diagnostics.pdf"), 7.2, 5.4); par(mfrow = c(2, 3), mar = c(4, 4, 2.2, 0.8), las = 1, bty = "l", mgp = c(2.4, 0.7, 0), cex.main = 0.95)
# (a) Schoenfeld residuals for the mHAP-III linear predictor
plot(zm[1], resid = FALSE, se = TRUE, col = c(COL[["mhap"]], COL[["mhap"]]), lwd = 2, xlab = "Months since first TACE (KM scale)",
     ylab = expression(beta(t) ~ "for mHAP-III"), main = sprintf("(a) mHAP-III: PH test p = %.3f", R$ph_mhap3_p))
abline(h = coef(coxph(Surv(time, status) ~ mhap3, dev)), lty = 3)
# (b), (c) quantile-quantile plots: a straight line through the origin supports an AFT model
for (k in 1:2) { q <- list(qq_multi, qq_afp)[[k]]
  plot(q[, 1], q[, 2], pch = 19, col = COL[["aft"]], xlim = c(0, max(q, na.rm = TRUE)), ylim = c(0, max(q, na.rm = TRUE)),
       xlab = c("Single tumor: survival quantile (months)", "AFP below median: quantile (months)")[k],
       ylab = c("Multiple tumors: quantile (months)", "AFP above median: quantile (months)")[k],
       main = c("(b) Q-Q plot, tumor number", "(c) Q-Q plot, AFP")[k])
  tr <- coef(lm(q[, 2] ~ 0 + q[, 1])); abline(0, tr, col = COL[["aft"]], lwd = 1.5); abline(0, 1, lty = 3)
  legend("topleft", sprintf("time ratio %.2f", tr), bty = "n", cex = 0.85) }
# (d) standardized residuals against the lognormal, log-logistic and Weibull error laws
km_e <- survfit(Surv(e_std, dev$status) ~ 1)
plot(km_e, conf.int = FALSE, lwd = 2, xlab = "Standardized residual", ylab = "Survival of residual", main = "(d) Residual distribution", xlim = c(-3, 3))
ee <- seq(-3, 3, 0.05); lines(ee, 1 - pnorm(ee), col = COL[["aft"]], lwd = 2, lty = 2)
fl <- survreg(f7, dev, dist = "loglogistic"); el <- (log(dev$time) - predict(fl, type = "lp")) / fl$scale
fw <- survreg(f7, dev, dist = "weibull"); ew <- (log(dev$time) - predict(fw, type = "lp")) / fw$scale
legend("bottomleft", c("KM of residuals", "Normal (lognormal AFT)"), col = c("black", COL[["aft"]]), lty = c(1, 2), lwd = 2, bty = "n", cex = 0.8)
# (e) Cox-Snell residuals
na <- survfit(Surv(cs_aft, dev$status) ~ 1, ctype = 1)
plot(na$time, -log(na$surv), type = "s", lwd = 2, col = COL[["aft"]], xlab = "Cox-Snell residual", ylab = "Cumulative hazard of residual",
     main = "(e) Cox-Snell residuals", xlim = c(0, 4), ylim = c(0, 4)); abline(0, 1, lty = 2)
# (f) deviance residuals against the linear predictor
plot(lp_dev, dev_res, pch = 16, cex = 0.45, col = adjustcolor(COL[["aft"]], 0.5), xlab = "Linear predictor (log months)", ylab = "Deviance residual",
     main = "(f) Deviance residuals"); lines(lowess(lp_dev, dev_res), lwd = 2); abline(h = c(-3, 0, 3), lty = c(2, 3, 2))
dev.off()
R$n_dev_resid_beyond3 <- sum(abs(dev_res) > 3)
R$qq_tr_multi <- unname(coef(lm(qq_multi[, 2] ~ 0 + qq_multi[, 1]))); R$qq_tr_afp <- unname(coef(lm(qq_afp[, 2] ~ 0 + qq_afp[, 1])))

# ============ C. time ratios and internal validation ========================
tr_table <- function(f, label) {
  b <- coef(f); V <- vcov(f)[names(b), names(b)]
  units <- c(lafp = log(10), alb = 1, lbili = log(2), size = 1, multi = 1, varices = 1, ascites = 1)
  desc <- c(lafp = "AFP, per 10-fold increase", alb = "Albumin, per 1 g/dL", lbili = "Bilirubin, per doubling",
            size = "Largest tumor diameter, per 1 cm", multi = "Multiple tumors (vs single)", varices = "Varices (vs none)", ascites = "Ascites (vs none)")
  do.call(rbind, lapply(X7, function(v) { est <- b[v] * units[v]; se <- sqrt(V[v, v]) * units[v]
    data.frame(fit = label, term = v, predictor = desc[v], TR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
               p = 2 * pnorm(-abs(est / se)), row.names = NULL) })) }
fit_all <- survreg(f7, d, dist = "lognormal")
TR <- rbind(tr_table(fit_dev, "development"), tr_table(fit_all, "all"))
write.csv(TR, OUT("time_ratios.csv"), row.names = FALSE)
R$scale_dev <- fit_dev$scale; R$scale_all <- fit_all$scale
# bootstrap internal validation of the final model (rms::validate, 300 resamples)
dd_all <- d; dd_all$multi <- factor(dd_all$multi, 0:1, c("Single", "Multiple"))
dd_all$varices <- factor(dd_all$varices, 0:1, c("No", "Yes")); dd_all$ascites <- factor(dd_all$ascites, 0:1, c("No", "Yes"))
label(dd_all$afp) <- "AFP (ng/mL)"; label(dd_all$alb) <- "Albumin (g/dL)"; label(dd_all$bili) <- "Total bilirubin (mg/dL)"
label(dd_all$size) <- "Largest tumor (cm)"; label(dd_all$multi) <- "Tumor number"; label(dd_all$varices) <- "Varices"; label(dd_all$ascites) <- "Ascites"
ddist <- datadist(dd_all); options(datadist = "ddist")
psm_all <- psm(Surv(time, status) ~ log(afp) + alb + log(bili) + size + multi + varices + ascites, data = dd_all, dist = "lognormal", x = TRUE, y = TRUE)
vb <- rms::validate(psm_all, B = 300)
R$internal <- list(Dxy_app = vb["Dxy", "index.orig"], Dxy_corr = vb["Dxy", "index.corrected"],
                   C_app = 0.5 + vb["Dxy", "index.orig"] / 2, C_corr = 0.5 + vb["Dxy", "index.corrected"] / 2, slope = vb["Slope", "index.corrected"])

# ============ D. temporal validation ========================================
pr <- readRDS("results/preds.rds"); P <- pr$P
aft_val <- lnS(predict(fit_dev, val, type = "lp"), fit_dev$scale)
stopifnot(max(abs(aft_val - P$PAR_lognormal_S7$val)) < 1e-6)        # identical to the Stage 1 fit
M <- list(`mHAP-III (published, Cox)` = P$REF_mHAP3_cox$val, `mHAP-III, AFT-recalibrated` = P$REF_mHAP3_aft_lognormal$val,
          `Cox, 7 variables` = P$REF_cox_S7$val, `AFT-TACE` = aft_val, `Super learner (Stage 1 primary)` = P$ENS_superlearner$val)
# sensitivity analyses: other error distributions, and the model without varices (unexpected direction of effect)
fit_nov <- survreg(Surv(time, status) ~ lafp + alb + lbili + size + multi + ascites, dev, dist = "lognormal")
M$`Sensitivity: log-logistic errors` <- P$PAR_loglogistic_S7$val; M$`Sensitivity: generalized gamma errors` <- P$PAR_gengamma_S7$val
M$`Sensitivity: without varices` <- lnS(predict(fit_nov, val, type = "lp"), fit_nov$scale)
key <- c("mhap", "mhapaft", "cox7", "aft", "ens", "ens", "ens", "ens"); names(key) <- names(M)
bi <- readRDS("results/boot_idx.rds"); B <- ncol(bi)   # same bootstrap samples as Stage 1
ibs <- sapply(M, ibs_contrib, dd = val); b12 <- sapply(M, function(S) brier_contrib(S, val, 12)[, 1])
b24 <- sapply(M, function(S) brier_contrib(S, val, 24)[, 1]); b36 <- sapply(M, function(S) brier_contrib(S, val, 36)[, 1])
bootC <- function(S) apply(bi[, 1:500], 2, function(i) concordancefit(Surv(val$time[i], val$status[i]), 1 - S[i, 24], reverse = TRUE)$concordance)
Cb <- sapply(M, bootC)
oe_b <- function(S, t) apply(bi[, 1:500], 2, function(i) oe_ratio(S[i, ], val[i, ], t))
VT <- do.call(rbind, lapply(names(M), function(m) { S <- M[[m]]; oe24 <- oe_b(S, 24)
  data.frame(model = m, C = cindex(S, val), C_lo = quantile(Cb[, m], .025), C_hi = quantile(Cb[, m], .975),
    Brier12 = mean(b12[, m]), Brier24 = mean(b24[, m]), Brier36 = mean(b36[, m]), IBS = mean(ibs[, m]),
    OE12 = oe_ratio(S, val, 12), OE24 = oe_ratio(S, val, 24), OE24_lo = quantile(oe24, .025), OE24_hi = quantile(oe24, .975),
    OE36 = oe_ratio(S, val, 36), slope24 = cal_slope(S, val, 24), row.names = NULL) }))
ref <- names(M)[1]
for (m in names(M)) { a <- boot_mean(ibs[, m] - ibs[, ref], bi); b <- boot_mean(b24[, m] - b24[, ref], bi)
  dc <- Cb[, m] - Cb[, ref]
  VT[VT$model == m, c("dIBS", "dIBS_lo", "dIBS_hi", "p_IBS")] <- a
  VT[VT$model == m, c("dBrier24", "dBrier24_lo", "dBrier24_hi", "p_Brier24")] <- b
  VT[VT$model == m, c("dC", "dC_lo", "dC_hi")] <- c(mean(dc), quantile(dc, c(.025, .975))) }
VT$rel_IBS <- 100 * VT$dIBS / VT$IBS[VT$model == ref]
# AFT-TACE versus the AFT-recalibrated mHAP-III (the fairer comparator)
R$aft_vs_mhapaft_IBS <- boot_mean(ibs[, "AFT-TACE"] - ibs[, "mHAP-III, AFT-recalibrated"], bi)
R$aft_vs_mhapaft_B24 <- boot_mean(b24[, "AFT-TACE"] - b24[, "mHAP-III, AFT-recalibrated"], bi)
# temporal-validation reference values (est, lo, hi, p), used later to pool with the prospective cohort
R$temporal_ref <- list(dBrier12 = boot_mean(b12[, "AFT-TACE"] - b12[, ref], bi), dBrier24 = boot_mean(b24[, "AFT-TACE"] - b24[, ref], bi),
                       OE12 = oe_ratio(aft_val, val, 12), OE12_mhap = oe_ratio(M[[ref]], val, 12))
write_json(R$temporal_ref, "frozen_model/temporal_validation_reference.json", auto_unbox = TRUE, digits = 8, pretty = TRUE)
R$km_val <- sapply(c(12, 24, 36), function(t) 1 - km_risk(val, t))
sc <- Score(lapply(M, function(S) 1 - S[, c(12, 24, 36)]), Surv(time, status) ~ 1, data = val[, c("time", "status")], times = c(12, 24, 36),
            metrics = "auc", null.model = FALSE)
AUC <- as.data.frame(sc$AUC$score); AUCc <- as.data.frame(sc$AUC$contrasts); AUCc <- AUCc[AUCc$reference == ref, ]
write.csv(VT, OUT("validation.csv"), row.names = FALSE); write.csv(AUC, OUT("validation_auc.csv"), row.names = FALSE)
write.csv(AUCc, OUT("validation_auc_contrasts.csv"), row.names = FALSE)
# likelihood-ratio test of added information in the validation cohort (complementary log-log of 24-month risk)
y <- Surv(val$time, val$status); xa <- log(-log(aft_val[, 24])); xm <- log(-log(P$REF_mHAP3_cox$val[, 24]))
R$lr_aft_given_mhap <- 2 * diff(c(coxph(y ~ xm)$loglik[2], coxph(y ~ xm + xa)$loglik[2]))
R$lr_mhap_given_aft <- 2 * diff(c(coxph(y ~ xa)$loglik[2], coxph(y ~ xa + xm)$loglik[2]))
# --- figure: Brier score over time
tt <- 3:36; BT <- sapply(M[1:4], function(S) colMeans(brier_contrib(S, val, tt)))
km_all <- survfit(Surv(time, status) ~ 1, val); km0 <- matrix(rep(summary(km_all, times = grid, extend = TRUE)$surv, each = nrow(val)), nrow(val))
BT0 <- colMeans(brier_contrib(km0, val, tt))
pdf(FIG("brier_time.pdf"), 3.6, 3.2); par(mar = c(3.8, 3.8, 0.6, 0.6), las = 1, bty = "l", mgp = c(2.4, 0.7, 0))
plot(tt, BT0, type = "l", lty = 3, lwd = 1.5, ylim = range(c(BT, BT0)), xlab = "Months since first TACE", ylab = "Brier score")
for (j in 1:4) lines(tt, BT[, j], col = COL[[key[j]]], lwd = 2)
legend("bottomright", c("Kaplan-Meier (no predictors)", names(M)[1:4]), col = c("black", COL[key[1:4]]), lty = c(3, 1, 1, 1, 1), lwd = 2, bty = "n", cex = 0.62)
dev.off()
# --- figure: calibration at 12, 24 and 36 months (fifths of predicted risk)
cal_pts <- function(S, t) { r <- 1 - S[, t]; g <- cut(r, unique(quantile(r, 0:5 / 5)), include.lowest = TRUE)
  do.call(rbind, lapply(split(seq_along(r), g), function(i) { k <- summary(survfit(Surv(time, status) ~ 1, val[i, ]), times = t, extend = TRUE)
    c(pred = mean(r[i]), obs = 1 - k$surv, lo = 1 - k$upper, hi = 1 - k$lower) })) }
pdf(FIG("calibration.pdf"), 7.2, 2.6); par(mfrow = c(1, 3), mar = c(3.8, 3.8, 1.8, 0.6), las = 1, bty = "l", mgp = c(2.4, 0.7, 0))
for (t in c(12, 24, 36)) { plot(0:1, 0:1, type = "n", xlab = "Predicted risk of death", ylab = "Observed risk (KM)", main = sprintf("%d months", t)); abline(0, 1, lty = 3)
  for (m in c(1, 4)) { cp <- cal_pts(M[[m]], t); off <- c(-0.006, 0.006)[(m == 4) + 1]
    segments(cp[, "pred"] + off, cp[, "lo"], cp[, "pred"] + off, cp[, "hi"], col = COL[[key[m]]]); points(cp[, "pred"] + off, cp[, "obs"], pch = 19, col = COL[[key[m]]]); lines(cp[, "pred"] + off, cp[, "obs"], col = COL[[key[m]]]) }
  if (t == 12) legend("topleft", names(M)[c(1, 4)], col = COL[key[c(1, 4)]], pch = 19, bty = "n", cex = 0.75) }
dev.off()
# --- figure: decision curve at 24 months
pts <- seq(0.2, 0.8, 0.02)
NB <- sapply(M[c(1, 4)], function(S) sapply(pts, function(p) net_benefit(1 - S[, 24], val, p)))
NBall <- sapply(pts, function(p) net_benefit(rep(1, nrow(val)), val, p))
write.csv(data.frame(threshold = pts, treat_all = NBall, NB), OUT("decision_curve.csv"), row.names = FALSE)
pdf(FIG("decision_curve.pdf"), 3.6, 3.2); par(mar = c(3.8, 3.8, 0.6, 0.6), las = 1, bty = "l", mgp = c(2.4, 0.7, 0))
plot(pts, NBall, type = "l", lty = 2, col = "grey40", ylim = c(-0.02, max(NB) + 0.02), xlab = "Threshold 24-month risk of death", ylab = "Net benefit")
abline(h = 0, col = "grey70"); for (j in 1:2) lines(pts, NB[, j], col = COL[[key[c(1, 4)][j]]], lwd = 2)
legend("topright", c("Treat all", names(M)[c(1, 4)]), col = c("grey40", COL[key[c(1, 4)]]), lty = c(2, 1, 1), lwd = 2, bty = "n", cex = 0.7)
dev.off()
R$nb_mean_diff_30_70 <- mean((NB[, 2] - NB[, 1])[pts >= 0.3 & pts <= 0.7])

# ============ E. clinical tools =============================================
# --- nomogram from the final model (all patients)
surv <- Survival(psm_all); qn <- Quantile(psm_all)
nom <- nomogram(psm_all, afp = c(2, 10, 50, 200, 1000, 5000, 20000), bili = c(0.4, 0.7, 1, 1.5, 2, 3), alb = seq(2.5, 5, 0.5), size = c(1, 3, 5, 7, 10, 14),
  fun = list(function(lp) surv(12, lp), function(lp) surv(24, lp), function(lp) surv(36, lp), function(lp) qn(0.5, lp)),
  funlabel = c("1-year survival", "2-year survival", "3-year survival", "Median survival (months)"),
  fun.at = list(c(.95, .9, .8, .7, .6, .5, .4), c(.8, .7, .6, .5, .4, .3, .2, .1), c(.7, .6, .5, .4, .3, .2, .1, .05), c(6, 12, 18, 24, 36, 48, 60, 80)),
  lp = FALSE)
pdf(FIG("nomogram.pdf"), 7.4, 5.2); par(mar = c(1, 1, 1, 1)); plot(nom, xfrac = 0.27, cex.axis = 0.68, cex.var = 0.8, lmgp = 0.18, col.grid = gray(c(0.85, 0.93))); dev.off()
# --- integer points chart: 1 point = 10% shorter predicted survival time (time ratio 0.9)
cats <- list(
  afp = list(breaks = c(-Inf, 20, 200, 1000, Inf), labels = c("< 20", "20-199", "200-999", ">= 1000"), var = "lafp", f = log, dir = -1),
  alb = list(breaks = c(-Inf, 3.0, 3.5, 4.0, Inf), labels = c("< 3.0", "3.0-3.4", "3.5-3.9", ">= 4.0"), var = "alb", f = identity, dir = 1),
  bili = list(breaks = c(-Inf, 1, 2, Inf), labels = c("< 1.0", "1.0-1.9", ">= 2.0"), var = "lbili", f = log, dir = -1),
  size = list(breaks = c(-Inf, 3, 5, 7, 10, Inf), labels = c("< 3", "3-4.9", "5-6.9", "7-9.9", ">= 10"), var = "size", f = identity, dir = -1))
right <- c(afp = FALSE, alb = FALSE, bili = FALSE, size = FALSE)
UNIT <- log(0.9)
make_points <- function(fit, dat) {
  b <- coef(fit); tab <- list()
  for (v in names(cats)) { cv <- cats[[v]]; raw <- if (v %in% c("afp", "bili")) exp(dat[[cv$var]]) else dat[[v]]
    g <- cut(raw, cv$breaks, labels = cv$labels, right = right[[v]]); refv <- tapply(raw, g, median)
    contrib <- b[cv$var] * (cv$f(refv) - cv$f(refv[which(if (cv$dir < 0) refv == min(refv) else refv == max(refv))]))
    pts <- if (sign(b[cv$var]) == cv$dir) round(contrib / UNIT) else rep(0, length(refv))
    tab[[v]] <- data.frame(predictor = v, category = cv$labels, reference = as.numeric(refv), points = as.integer(pts)) }
  for (v in c("multi", "varices", "ascites")) { contrib <- b[v]
    tab[[v]] <- data.frame(predictor = v, category = c("No", "Yes"), reference = 0:1, points = c(0L, if (b[v] < 0) as.integer(round(contrib / UNIT)) else 0L)) }
  do.call(rbind, tab) }
score_points <- function(tab, dat) {
  s <- 0
  for (v in names(cats)) { cv <- cats[[v]]; raw <- if (v %in% c("afp", "bili")) exp(dat[[cv$var]]) else dat[[v]]
    g <- as.character(cut(raw, cv$breaks, labels = cv$labels, right = right[[v]])); tv <- tab[tab$predictor == v, ]; s <- s + tv$points[match(g, tv$category)] }
  for (v in c("multi", "varices", "ascites")) s <- s + tab$points[tab$predictor == v][dat[[v]] + 1]
  s }
# points derived in development, validated in the temporal cohort
pt_dev <- make_points(fit_dev, dev); dev$pts <- score_points(pt_dev, dev); val$pts <- score_points(pt_dev, val)
fp_dev <- survreg(Surv(time, status) ~ pts, dev, dist = "lognormal")
S_pts_val <- lnS(predict(fp_dev, val, type = "lp"), fp_dev$scale)
R$points_val <- list(C = cindex(S_pts_val, val), IBS = mean(ibs_contrib(S_pts_val, val)), OE24 = oe_ratio(S_pts_val, val, 24),
  dIBS_vs_mhap = boot_mean(ibs_contrib(S_pts_val, val) - ibs[, ref], bi), C_aft = cindex(aft_val, val))
# published points chart and survival table from the final model (all patients)
pt_all <- make_points(fit_all, d); d$pts <- score_points(pt_all, d)
fp_all <- survreg(Surv(time, status) ~ pts, d, dist = "lognormal")
maxp <- sum(tapply(pt_all$points, pt_all$predictor, max))
st <- data.frame(points = 0:maxp); lpp <- predict(fp_all, data.frame(pts = st$points), type = "lp")
st$surv12 <- 1 - pnorm((log(12) - lpp) / fp_all$scale); st$surv24 <- 1 - pnorm((log(24) - lpp) / fp_all$scale)
st$surv36 <- 1 - pnorm((log(36) - lpp) / fp_all$scale); st$median <- exp(lpp)
st$n_all <- as.integer(table(factor(d$pts, 0:maxp)))
# risk groups by predicted median survival in the development cohort: >= 30 months, 15-30 months, < 15 months
grp_cut <- NULL  # set below from the development-derived points (same cut-points for validation and publication)
grp <- function(p) factor(ifelse(p < grp_cut["lo"], "Low", ifelse(p < grp_cut["hi"], "Intermediate", "High")), c("Low", "Intermediate", "High"))
# validation of the groups uses the development-derived points and the same median-survival rule
st_dev <- data.frame(points = 0:60); lpd <- predict(fp_dev, data.frame(pts = st_dev$points), type = "lp")
cut_dev <- c(lo = min(st_dev$points[exp(lpd) < 30]), hi = min(st_dev$points[exp(lpd) < 15]))
val$grp <- factor(ifelse(val$pts < cut_dev["lo"], "Low", ifelse(val$pts < cut_dev["hi"], "Intermediate", "High")), c("Low", "Intermediate", "High"))
kmg <- survfit(Surv(time, status) ~ grp, val)
GV <- do.call(rbind, lapply(levels(val$grp), function(g) { x <- val[val$grp == g, ]; k <- summary(survfit(Surv(time, status) ~ 1, x), times = c(12, 24, 36), extend = TRUE)
  data.frame(group = g, n = nrow(x), deaths = sum(x$status), s12 = k$surv[1], s24 = k$surv[2], s36 = k$surv[3],
             median = unname(summary(survfit(Surv(time, status) ~ 1, x))$table["median"])) }))
grp_cut <- cut_dev
R$groups_logrank_p <- 1 - pchisq(survdiff(Surv(time, status) ~ grp, val)$chisq, 2); R$group_cut_dev <- cut_dev; R$group_cut_all <- grp_cut
pdf(FIG("risk_groups.pdf"), 3.6, 3.2); par(mar = c(3.8, 3.8, 0.6, 0.6), las = 1, bty = "l", mgp = c(2.4, 0.7, 0))
plot(kmg, col = c("#00a37a", "#c9a227", "#e0573a"), lwd = 2, xlim = c(0, 48), xlab = "Months since first TACE", ylab = "Overall survival", xaxt = "n")
axis(1, seq(0, 48, 12)); legend("topright", sprintf("%s (n = %d)", GV$group, GV$n), col = c("#00a37a", "#c9a227", "#e0573a"), lwd = 2, bty = "n", cex = 0.75)
dev.off()
write.csv(pt_all, OUT("points_chart.csv"), row.names = FALSE); write.csv(pt_dev, OUT("points_chart_development.csv"), row.names = FALSE)
write.csv(st, OUT("points_survival.csv"), row.names = FALSE); write.csv(GV, OUT("risk_groups_validation.csv"), row.names = FALSE)

# ============ F. frozen model ===============================================
# mHAP-III comparator for prospective use: published linear predictor with the baseline re-estimated in all patients
et <- sort(unique(d$time[d$status == 1]))
dH <- sapply(et, function(u) sum(d$time == u & d$status == 1) / sum(exp(d$mhap3)[d$time >= u]))
H0 <- sapply(grid, function(t) sum(dH[et <= t]))
frozen <- list(
  model = "AFT-TACE", version = "1.0", frozen_on = as.character(Sys.Date()),
  outcome = "death from any cause; time in months (30.4375 days) from the first TACE",
  distribution = "lognormal", formula = "log(T) = intercept + sum(coef * x) + scale * W,  W ~ N(0,1)",
  survival = "S(t | x) = 1 - Phi( (log(t) - mu(x)) / scale );  median survival = exp(mu(x))",
  intercept = unname(coef(fit_all)[1]), scale = fit_all$scale,
  coefficients = list(log_afp = unname(coef(fit_all)["lafp"]), albumin = unname(coef(fit_all)["alb"]), log_bilirubin = unname(coef(fit_all)["lbili"]),
    tumor_size_cm = unname(coef(fit_all)["size"]), multiple_tumors = unname(coef(fit_all)["multi"]), varices = unname(coef(fit_all)["varices"]),
    ascites = unname(coef(fit_all)["ascites"])),
  units = list(afp = "ng/mL (natural log)", albumin = "g/dL", bilirubin = "mg/dL (natural log)", tumor_size_cm = "largest diameter, cm",
               multiple_tumors = "1 if more than one tumor", varices = "1 if present", ascites = "1 if present"),
  development_ranges = lapply(list(afp = d$afp, albumin = d$alb, bilirubin = d$bili, tumor_size_cm = d$size), function(x) unname(quantile(x, c(0.01, 0.99)))),
  vcov = unname(vcov(fit_all)), n = nrow(d), deaths = sum(d$status),
  comparator_mhap3 = list(description = "published mHAP-III linear predictor, LP = log(-log(S1y/100)) from the mHAP-III 1-year survival (%), baseline cumulative hazard re-estimated in all patients",
                          months = grid, H0 = H0))
write_json(frozen, "frozen_model/AFT-TACE_frozen_model.json", auto_unbox = TRUE, digits = 10, pretty = TRUE)
write.csv(pt_all, "frozen_model/AFT-TACE_points_chart.csv", row.names = FALSE)
write.csv(st, "frozen_model/AFT-TACE_points_to_survival.csv", row.names = FALSE)
R$frozen_sha <- tools::md5sum("frozen_model/AFT-TACE_frozen_model.json")[[1]]

# ============ save summary ==================================================
R$n <- nrow(d); R$n_dev <- nrow(dev); R$n_val <- nrow(val); R$deaths_dev <- sum(dev$status); R$deaths_val <- sum(val$status)
R$maxpoints <- maxp
write_json(R, OUT("summary.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
options(width = 180)
print(dist_tab, digits = 5); cat("GG Q =", round(Q, 3), "CI", round(R$gg_Q_ci, 3), "\n")
cat("PH p (mHAP-III LP) =", signif(R$ph_mhap3_p, 3), "; Cox-7 global p =", signif(R$ph_cox7_global_p, 3), "\n"); print(round(unlist(R$ph_cox7_terms), 4))
print(TR, digits = 3); print(unlist(R$internal))
print(VT, digits = 3); print(AUC[, c("model", "times", "AUC", "lower", "upper")], digits = 3); print(AUCc[, c("model", "times", "delta.AUC", "lower", "upper", "p")], digits = 3)
cat("AFT vs AFT-recalibrated mHAP-III IBS:", round(R$aft_vs_mhapaft_IBS, 4), " B24:", round(R$aft_vs_mhapaft_B24, 4), "\n")
cat("LR AFT|mHAP", round(R$lr_aft_given_mhap, 2), " LR mHAP|AFT", round(R$lr_mhap_given_aft, 2), "\n")
print(pt_all); print(st, digits = 3); print(GV, digits = 3); print(unlist(R$points_val), digits = 4)
cat("group cut (dev, all):", cut_dev, grp_cut, " logrank p", R$groups_logrank_p, "\n")
