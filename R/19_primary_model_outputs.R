# 19_primary_model_outputs.R : outputs for the development-only pAFT-TACE model (results/leakfree/leakfree_fit.rds)
#   A. residual diagnostics (Schoenfeld, quantile plots, Cox-Snell, martingale, deviance) -> fig_aft_form_v3.pdf, fig_residuals_v3.pdf
#   B. descriptive refit to all 1,006 patients (not used for validation)
#   C. nomogram of the frozen development model (more points = shorter predicted survival) and the model-equation table
#   D. validation figure (calibration in fifths, decision curves) against mHAP-III's published predictions
#   E. additions suggested by ITA.LI.CA (age; 3-month response landmark) on top of the development-only model
#   F. pALBI in the validation cohort with leakage-free imputation of platelets
source("R/utils_selection.R"); source("R/utils_metrics.R"); suppressMessages(library(jsonlite)); set.seed(2034)
FD <- "results/figures"; TD <- "../latex/tables"; OUT <- function(f) file.path("results/leakfree", f)
BLUE <- "#2e6f9e"; RED <- "#d1495b"; GREY <- "#6b6b6b"
lf <- readRDS(OUT("leakfree_fit.rds")); B <- lf$B; M <- B$model; devi <- lf$devi; vali <- lf$vali; vars <- B$vars
stopifnot(B$family == "gengamma")
b <- M$coef; s <- M$scale; Q <- M$Q; R <- list()
par0 <- function(...) par(las = 1, bty = "l", mgp = c(2.3, 0.6, 0), tcl = -0.3, cex.axis = 0.85, cex.lab = 0.95, cex.main = 1, font.main = 1, ...)
panel <- function(lab) mtext(lab, side = 3, line = 0.4, adj = -0.2, font = 2, cex = 1)
gg_nll <- function(dd, vv) { X <- cbind(1, as.matrix(dd[vv])); lt <- log(dd$time); st <- dd$status
  function(p) { bb <- p[seq_len(ncol(X))]; sc <- exp(p[ncol(X) + 1]); q <- p[ncol(X) + 2]; w <- as.numeric((lt - X %*% bb) / sc)
    -sum(ifelse(st == 1, gg_logf(w, q, sc, lt), log(pmax(gg_S(w, q), 1e-300)))) } }
tr_ci <- function(m, dd) { V <- solve(optimHess(c(m$coef, log(m$scale), m$Q), gg_nll(dd, m$vars))); se <- sqrt(diag(V))[seq_along(m$coef)]
  data.frame(term = names(m$coef)[-1], TR = exp(m$coef[-1]), lo = exp(m$coef[-1] - 1.96 * se[-1]), hi = exp(m$coef[-1] + 1.96 * se[-1]),
             p = 2 * pnorm(-abs(m$coef[-1] / se[-1])), row.names = NULL) }

# ---------- A. diagnostics ----------
lp <- M$lp(devi); w <- (log(devi$time) - lp) / s
cs <- -log(pmax(sapply(w, gg_S, Q = Q), 1e-300)); mart <- devi$status - cs
devr <- sign(mart) * sqrt(-2 * (mart + ifelse(devi$status == 1, log(pmax(devi$status - mart, 1e-300)), 0)))
R$n_deviance_beyond3 <- sum(abs(devr) > 3); R$n_deviance_beyond2_5 <- sum(abs(devr) > 2.5); R$n_deviance_beyond3_positive <- sum(devr > 3)
out <- abs(devr) > 2.5; m2 <- fit_aft(devi[!out, ], vars, "gengamma")
R$max_change_time_ratio_pct <- max(abs(exp(m2$coef[-1]) / exp(b[-1]) - 1)) * 100
cont <- c(lafp = "log AFP", alb = "Albumin (g/dL)", lbili = "log bilirubin", size = "Largest tumor (cm)", hgb = "Hemoglobin (g/dL)", lcr = "log creatinine")
cont <- cont[names(cont) %in% vars]
R$martingale_quad_p <- as.list(sapply(names(cont), function(v) { x <- devi[[v]]; summary(lm(mart ~ x + I(x^2)))$coefficients[3, 4] }))
D2 <- devi; sv <- c(); for (v in names(cont)) { N <- splines::ns(devi[[v]], 3); for (j in 1:3) { nm <- paste0(v, "_ns", j); D2[[nm]] <- N[, j]; sv <- c(sv, nm) } }
ms <- fit_aft(D2, c(sv, setdiff(vars, names(cont))), "gengamma")
R$spline_vs_linear <- c(LR = 2 * (ms$loglik - M$loglik), df = ms$k - M$k, p = pchisq(2 * (ms$loglik - M$loglik), ms$k - M$k, lower.tail = FALSE))
fcox <- as.formula(paste("Surv(time, status) ~", paste(vars, collapse = " + ")))
cx <- coxph(fcox, devi); zp <- cox.zph(cx, transform = "identity"); zk <- cox.zph(cx, transform = "km"); R$schoenfeld_p <- as.list(zk$table[, 3])
qq <- function(g) { p <- seq(0.1, 0.7, 0.05); sapply(split(devi, g), function(x) quantile(survfit(Surv(time, status) ~ 1, x), probs = p)$quantile) }
pdf(file.path(FD, "fig_aft_form_v3.pdf"), 7.4, 5.8); par(mfrow = c(2, 3)); par0(mar = c(3.9, 4.3, 2.3, 1))
lab <- c(lafp = "log AFP", size = "Largest tumor (per cm)", varices = "Varices")
for (k in seq_along(lab)) { v <- names(lab)[k]; i <- which(rownames(zp$table) == v)
  plot(zp[i], resid = FALSE, se = TRUE, lwd = 2, col = BLUE, xlim = c(0, 60), xlab = "Months since first TACE",
       ylab = "Effect (log hazard ratio)", main = sprintf("%s (PH test p = %s)", lab[v], formatC(zk$table[v, 3], format = "f", digits = 3)))
  abline(h = coef(cx)[v], lty = 2, col = GREY)
  if (k == 1) legend("topright", c("Estimated effect (95% band)", "Constant (Cox) effect"), col = c(BLUE, GREY), lty = c(1, 2), lwd = c(2, 1), bty = "n", cex = 0.75)
  panel(LETTERS[k]) }
for (k in 1:2) { q <- list(qq(devi$multi), qq(devi$lafp > median(devi$lafp)))[[k]]; mm <- max(q, na.rm = TRUE)
  plot(q[, 1], q[, 2], pch = 19, col = RED, xlim = c(0, mm), ylim = c(0, mm),
       xlab = c("Single tumor: survival time (months)", "AFP below median: time (months)")[k],
       ylab = c("Multiple tumors: time (months)", "AFP above median: time (months)")[k],
       main = c("Survival-time quantiles, tumor number", "Survival-time quantiles, AFP")[k])
  bb <- coef(lm(q[, 2] ~ 0 + q[, 1])); abline(0, bb, col = RED, lwd = 1.5); abline(0, 1, lty = 3, col = GREY)
  R[[c("qq_tr_multi", "qq_tr_afp")[k]]] <- unname(bb)
  legend("topleft", c(sprintf("Line through origin (TR %.2f)", bb), "Equal survival"), lty = c(1, 3), col = c(RED, GREY), bty = "n", cex = 0.75)
  panel(LETTERS[k + 3]) }
km <- survfit(Surv(w, devi$status) ~ 1); ee <- seq(-4, 3, 0.05)
plot(km, conf.int = FALSE, lwd = 2, xlim = c(-4, 3), xlab = "Standardized residual", ylab = "Proportion with larger residual", main = "Residuals vs the assumed error law")
lines(ee, sapply(ee, gg_S, Q = Q), col = RED, lwd = 2, lty = 2)
legend("bottomleft", c("Observed (Kaplan-Meier)", "Generalized gamma model"), col = c("black", RED), lty = c(1, 2), lwd = 2, bty = "n", cex = 0.75); panel("F")
dev.off()
pdf(file.path(FD, "fig_residuals_v3.pdf"), 7.4, 10.6); par(mfrow = c(4, 2)); par0(mar = c(3.9, 4.3, 2.3, 1))
na <- survfit(Surv(cs, devi$status) ~ 1, ctype = 1)
plot(na$time, -log(na$surv), type = "s", lwd = 2, col = RED, xlim = c(0, 3), ylim = c(0, 3),
     xlab = "Cox-Snell residual", ylab = "Cumulative hazard of residual", main = "Cox-Snell residuals: overall fit")
abline(0, 1, lty = 2, col = GREY)
legend("topleft", c("Observed", "45-degree line (perfect fit)"), col = c(RED, GREY), lty = c(1, 2), lwd = c(2, 1), bty = "n", cex = 0.8); panel("A")
plot(lp, devr, pch = 16, cex = 0.5, col = adjustcolor(RED, 0.5), xlab = "Linear predictor (log months)", ylab = "Deviance residual",
     main = "Deviance residuals: outlying patients", ylim = c(min(devr, -3.3) - 0.3, max(devr, 3.3) + 0.3))
abline(h = c(-3, 3), lty = 2, col = GREY); abline(h = 0, col = "grey85"); lines(lowess(lp, devr), lwd = 2)
points(lp[out], devr[out], pch = 1, cex = 1.3)
legend("bottom", c("Patient", "Smoother", "|residual| = 3", "|residual| > 2.5 (circled)"), pch = c(16, NA, NA, 1), lty = c(NA, 1, 2, NA), col = c(RED, "black", GREY, "black"), lwd = c(NA, 2, 1, NA), bty = "n", cex = 0.75, ncol = 2); panel("B")
for (k in seq_along(cont)) { v <- names(cont)[k]; x <- devi[[v]]
  plot(x, mart, pch = 16, cex = 0.45, col = adjustcolor(BLUE, 0.45), xlab = cont[v], ylab = "Martingale residual",
       main = sprintf("Martingale residuals: %s", sub(" \\(.*", "", cont[v])))
  abline(h = 0, lty = 2, col = GREY); lines(lowess(x, mart, iter = 0), lwd = 2, col = "black")
  if (k == 1) legend("bottomleft", c("Patient", "Smoother (flat = linear effect adequate)"), pch = c(16, NA), lty = c(NA, 1), col = c(BLUE, "black"), lwd = c(NA, 2), bty = "n", cex = 0.75)
  panel(LETTERS[k + 2]) }
dev.off()

# ---------- B. descriptive refit to all patients ----------
alli <- impute_train(r_all <- raw_analysis(), seed = 31); Mall <- fit_aft(alli, vars, "gengamma")
TRd <- tr_ci(M, devi); TRa <- tr_ci(Mall, alli); R$tr_dev <- TRd; R$tr_all <- TRa; R$Q_all <- Mall$Q; R$scale_all <- Mall$scale
lab_tr <- c(lafp = "AFP, per 10-fold increase", alb = "Albumin, per 1 g/dL", lbili = "Bilirubin, per doubling", size = "Largest tumor diameter, per 1 cm",
  multi = "Multiple tumors (vs single)", varices = "Varices (vs none)", smoking = "Smoking (vs none, as recorded)", hgb = "Hemoglobin, per 1 g/dL",
  htn = "Hypertension (vs none)", lcr = "Creatinine, per doubling")
sc_tr <- c(lafp = log(10), lbili = log(2), lcr = log(2))
fmt_tr <- function(T, v) { k <- if (v %in% names(sc_tr)) sc_tr[[v]] else 1; x <- T[T$term == v, ]
  b0 <- log(x$TR) * k; ratio <- (log(x$hi) - log(x$lo)) / 2 * k
  sprintf("%.2f (%.2f--%.2f)", exp(b0), exp(b0 - ratio), exp(b0 + ratio)) }
fp <- function(p) ifelse(p < 0.001, "$<$0.001", sprintf("%.3f", p))
writeLines(sapply(vars, function(v) sprintf("%s & %s & %s & %s \\\\", lab_tr[v], fmt_tr(TRd, v), fp(TRd$p[TRd$term == v]), fmt_tr(TRa, v))), file.path(TD, "time_ratios_v3.tex"))
R$tr_scaled <- lapply(vars, function(v) c(dev = fmt_tr(TRd, v), all = fmt_tr(TRa, v))); names(R$tr_scaled) <- vars

# ---------- C. model equation table and nomogram (development model) ----------
eq <- c(sprintf("Intercept & %.4f \\\\", b[1]), sapply(vars, function(v) sprintf("%s & %.4f \\\\", c(lafp = "log$_e$ AFP (ng/mL)", alb = "Albumin (g/dL)", lbili = "log$_e$ bilirubin (mg/dL)",
  size = "Largest tumor diameter (cm)", multi = "Multiple tumors (1 = yes)", varices = "Varices (1 = yes)", smoking = "Smoking (1 = yes, as recorded)",
  hgb = "Hemoglobin (g/dL)", htn = "Hypertension (1 = yes)", lcr = "log$_e$ creatinine (mg/dL)")[v], b[v])),
  sprintf("Scale $\\sigma$ & %.4f \\\\", s), sprintf("Shape $Q$ & %.4f \\\\", Q))
writeLines(eq, file.path(TD, "model_equation_v3.tex"))
ax <- list(lafp = list(lab = "AFP (ng/mL)", at = log(c(0.5, 5, 50, 500, 5000, 50000, 300000)), tick = c("0.5", "5", "50", "500", "5,000", "50,000", "300,000")),
  alb = list(lab = "Albumin (g/dL)", at = c(2, 3, 4, 5.5), tick = c("2", "3", "4", "5.5")),
  lbili = list(lab = "Total bilirubin (mg/dL)", at = log(c(0.1, 0.2, 0.5, 1, 2, 3)), tick = c("0.1", "0.2", "0.5", "1", "2", "3")),
  size = list(lab = "Largest tumor (cm)", at = c(1, 4, 7, 10, 13, 16), tick = c("1", "4", "7", "10", "13", "16")),
  multi = list(lab = "Tumor number", at = 0:1, tick = c("Single", "Multiple")),
  varices = list(lab = "Varices", at = 0:1, tick = c("No", "Yes")),
  smoking = list(lab = "Smoking", at = 0:1, tick = c("No", "Yes")),
  hgb = list(lab = "Hemoglobin (g/dL)", at = c(6, 9, 12, 15, 19), tick = c("6", "9", "12", "15", "19")),
  htn = list(lab = "Hypertension", at = 0:1, tick = c("No", "Yes")),
  lcr = list(lab = "Creatinine (mg/dL)", at = log(c(0.08, 0.2, 0.5, 1, 2.2)), tick = c("0.08", "0.2", "0.5", "1", "2.2")))
ax <- ax[vars]; risk <- function(v, x) -b[[v]] * x
rng <- sapply(names(ax), function(v) diff(range(risk(v, range(ax[[v]]$at))))); U <- max(rng) / 100
pts_of <- function(v, x) (risk(v, x) - min(risk(v, range(ax[[v]]$at)))) / U
maxtot <- sum(sapply(names(ax), function(v) max(pts_of(v, range(ax[[v]]$at)))))
base_lp <- b[[1]] + sum(sapply(names(ax), function(v) -min(risk(v, range(ax[[v]]$at)))))
surv_at <- function(P, t) gg_S((log(t) - (base_lp - P * U)) / s, Q)
med_t <- function(P) exp(base_lp - P * U) * exp(s * uniroot(function(z) gg_S(z, Q) - 0.5, c(-10, 10))$root)
tot_for <- function(target, f) uniroot(function(P) f(P) - target, c(-200, maxtot + 200))$root
# check: nomogram total points reproduce the model's prediction for development patients
P_dev <- rowSums(sapply(names(ax), function(v) pts_of(v, devi[[v]])))
R$nomogram_n_outside_axes <- sum(sapply(names(ax), function(v) { a <- range(ax[[v]]$at); rbind(devi, vali)[[v]] < a[1] - 1e-9 | rbind(devi, vali)[[v]] > a[2] + 1e-9 }) > 0)
R$nomogram_check_max_abs_diff_S24 <- max(abs(sapply(P_dev, surv_at, t = 24) - M$S(devi)[, 24]))
R$nomogram <- list(points_unit_log_time = U, max_total = maxtot)
pdf(file.path(FD, "fig_nomogram_v3.pdf"), 7.6, 7.6); par(mar = c(0.5, 0.5, 0.5, 0.5))
rows <- c("Points", sapply(ax, `[[`, "lab"), "Total points", "1-year survival", "2-year survival", "3-year survival", "Median survival (months)")
ny <- length(rows); y <- rev(seq_len(ny)); x0 <- 0.27; x1 <- 0.97; tx <- function(p) x0 + (x1 - x0) * p / 100
TOT <- ceiling(maxtot / 20) * 20; ttx <- function(P) x0 + (x1 - x0) * P / TOT
plot(NA, xlim = c(0, 1), ylim = c(0.4, ny + 0.6), axes = FALSE, xlab = "", ylab = ""); text(0.01, y, rows, adj = 0, cex = 0.85)
abline(v = tx(seq(0, 100, 10)), col = "grey92")
hline <- function(yy, xs, labs, cex = 0.68) { segments(min(xs), yy, max(xs), yy); segments(xs, yy, xs, yy + 0.12); text(xs, yy - 0.2, labs, cex = cex) }
hline(y[1], tx(seq(0, 100, 10)), seq(0, 100, 10))
for (k in seq_along(ax)) { v <- names(ax)[k]; hline(y[k + 1], tx(pts_of(v, ax[[v]]$at)), ax[[v]]$tick) }
hline(y[length(ax) + 2], ttx(seq(0, TOT, 40)), seq(0, TOT, 40))
sv <- list(c(.95, .9, .8, .6, .4, .2), c(.8, .6, .4, .2, .1), c(.7, .5, .3, .1))
for (k in 1:3) { t <- c(12, 24, 36)[k]; P <- sapply(sv[[k]], function(q) tot_for(q, function(P) surv_at(P, t))); ok <- P >= 0 & P <= TOT
  hline(y[length(ax) + 2 + k], ttx(P[ok]), sv[[k]][ok]) }
mv <- c(120, 60, 36, 24, 12, 6); Pm <- sapply(mv, function(m) tot_for(m, med_t)); ok <- Pm >= 0 & Pm <= TOT
hline(y[ny], ttx(Pm[ok]), mv[ok]); dev.off()

# ---------- D. validation figure ----------
CAL <- read.csv(OUT("calibration_fifths.csv")); Sp <- lf$Sp; SA <- lf$SA
nb <- function(risk, pt, t) { tr <- risk >= pt; if (!any(tr)) return(0); F <- km_risk(vali[tr, ], t); mean(tr) * (F - (1 - F) * pt / (1 - pt)) }
cl <- c(published = GREY, paft = RED)
pdf(file.path(FD, "fig_validation_v3.pdf"), 7.2, 5.6); par(mfrow = c(2, 2)); par0(mar = c(3.9, 4.3, 2.3, 1))
for (t in c(12, 36)) { plot(0:1, 0:1, type = "n", xlab = sprintf("Predicted %d-month risk of death", t), ylab = "Observed risk (Kaplan-Meier)", main = sprintf("Calibration, %d months", t)); abline(0, 1, lty = 3)
  for (m in c("published", "paft")) { x <- CAL[CAL$model == m & CAL$months == t, ]; o <- if (m == "paft") 0.007 else -0.007
    segments(x$pred + o, x$lo, x$pred + o, x$hi, col = cl[m]); points(x$pred + o, x$obs, pch = 19, col = cl[m]); lines(x$pred + o, x$obs, col = cl[m]) }
  if (t == 12) legend("topleft", c("mHAP-III (published)", "pAFT-TACE", "Perfect calibration"), col = c(cl, "black"), pch = c(19, 19, NA), lty = c(NA, NA, 3), bty = "n", cex = 0.8)
  panel(c("A", "B")[t / 12 - (t == 36) * 1]) }
for (t in c(12, 36)) { pts <- if (t == 12) seq(0.05, 0.5, 0.01) else seq(0.3, 0.9, 0.01)
  na_ <- sapply(pts, function(p) nb(rep(1, nrow(vali)), p, t)); n1 <- sapply(pts, function(p) nb(1 - Sp[, t], p, t)); n2 <- sapply(pts, function(p) nb(1 - SA[, t], p, t))
  plot(pts, na_, type = "l", lty = 2, col = "grey40", ylim = c(-0.02, max(c(n1, n2, na_)) + 0.02), xlab = sprintf("Risk threshold for classifying as high risk (%d months)", t),
       ylab = "Net benefit", main = sprintf("Decision curve, %d months", t))
  abline(h = 0, col = "grey70", lty = 3); lines(pts, n1, col = cl[1], lwd = 2); lines(pts, n2, col = cl[2], lwd = 2)
  if (t == 12) legend("topright", c("mHAP-III (published)", "pAFT-TACE", "All high risk", "None high risk"), col = c(cl, "grey40", "grey70"), lty = c(1, 1, 2, 3), lwd = c(2, 2, 1, 1), bty = "n", cex = 0.75)
  panel(c("C", "D")[(t == 36) + 1]) }
dev.off()

# ---------- E. additions suggested by ITA.LI.CA, on top of the development-only model ----------
ma <- fit_aft(alli, vars, "gengamma"); mb <- fit_aft(alli, c(vars, "age"), "gengamma")
R$add_age_to_paft <- c(LRT = 2 * (mb$loglik - ma$loglik), p = pchisq(2 * (mb$loglik - ma$loglik), 1, lower.tail = FALSE))
raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
MO <- 30.4375; tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
resp <- raw[["mRECIST after first TACE"]][as.numeric(endd - tace) / MO > 0]
addresp <- function(dd, rr) { dd$rPR <- as.integer(rr == 2); dd$rSD <- as.integer(rr == 3); dd$rPD <- as.integer(rr == 4); dd }
Lall <- addresp(alli, resp); Lall <- Lall[Lall$time > 3, ]; Lall$time <- Lall$time - 3; Lall <- Lall[!is.na(Lall$rPR), ]
l0 <- fit_aft(Lall, vars, "gengamma"); l1 <- fit_aft(Lall, c(vars, "rPR", "rSD", "rPD"), "gengamma")
R$add_response_to_paft <- c(n = nrow(Lall), LRT = 2 * (l1$loglik - l0$loglik), p = pchisq(2 * (l1$loglik - l0$loglik), 3, lower.tail = FALSE))
rd <- resp[r_all$period == "dev"]; rv <- resp[r_all$period == "val"]
Ld <- addresp(devi, rd); Lv <- addresp(vali, rv); Ld <- Ld[Ld$time > 3 & !is.na(Ld$rPR), ]; Lv <- Lv[Lv$time > 3 & !is.na(Lv$rPR), ]
Ld$time <- Ld$time - 3; Lv$time <- Lv$time - 3
k0 <- fit_aft(Ld, vars, "gengamma"); k1 <- fit_aft(Ld, c(vars, "rPR", "rSD", "rPD"), "gengamma")
S0 <- k0$S(Lv); S1 <- k1$S(Lv); vv <- ibs_contrib(S1, Lv) - ibs_contrib(S0, Lv); bb <- replicate(1000, mean(sample(vv, replace = TRUE)))
R$landmark_response_val_paft <- c(n = nrow(Lv), C0 = cindex(S0, Lv, 12), C1 = cindex(S1, Lv, 12), dIBS = mean(vv), lo = unname(quantile(bb, .025)), hi = unname(quantile(bb, .975)))

# ---------- F. pALBI in the validation cohort: platelets imputed without validation outcomes ----------
pal_grade <- function(dd) { lb <- log10(exp(dd$lbili) * 17.1); lp_ <- log10(dd$plt)
  factor(cut(2.02 * lb - 0.37 * lb^2 - 0.04 * dd$alb * 10 - 3.48 * lp_ + 1.01 * lp_^2, c(-Inf, -2.53, -2.09, Inf), labels = 1:3)) }
yv <- Surv(vali$time, vali$status); fpv <- coxph(yv ~ pal_grade(vali))
R$pALBI_val_leakfree <- c(LRT = 2 * diff(fpv$loglik), C = concordancefit(yv, predict(fpv), reverse = TRUE)$concordance)
write_json(R, OUT("primary_outputs.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
str(R[setdiff(names(R), c("tr_dev", "tr_all"))]); print(TRd, digits = 3); print(TRa, digits = 3)
