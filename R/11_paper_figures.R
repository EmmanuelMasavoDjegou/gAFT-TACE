# 11_paper_figures.R : the five figures of the single-column manuscript (run after scripts 01-10)
#   fig1_mhap3_assessment.pdf  proportional hazards of mHAP-III and calibration of its published predictions
#   fig2_aft_diagnostics.pdf   why an AFT model fits: Q-Q plots, residual distribution, Cox-Snell residuals
#   fig3_validation.pdf        pAFT-TACE vs published mHAP-III in the validation cohort: calibration and decision curves
#   fig4_nomogram.pdf          (copied from script 06)
#   fig5_risk_groups.pdf       survival by pAFT-TACE risk group in the validation cohort
suppressMessages({library(readxl); library(survival); library(jsonlite)}); source("R/utils_metrics.R")
FD <- "results/figures"; GREY <- "#6b6b6b"; RED <- "#d1495b"; BLUE <- "#2e6f9e"
d <- read.csv("data/analysis.csv")
raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
MO <- 30.4375; tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
r <- raw[as.numeric(endd - tace) / MO > 0, ]; stopifnot(nrow(r) == nrow(d))
d$m3_1y <- r[["mHAP3 (1st year)"]] / 100; d$m3_3y <- r[["mHAP3 (3rd year)"]] / 100
dev <- d[d$period == "dev", ]; val <- d[d$period == "val", ]
f7 <- Surv(time, status) ~ lafp + alb + lbili + size + multi + varices + ascites
par0 <- function(...) par(las = 1, bty = "l", mgp = c(2.3, 0.6, 0), tcl = -0.3, cex.axis = 0.85, cex.lab = 0.95, cex.main = 1, font.main = 1, ...)
panel <- function(lab, adj = -0.18) mtext(lab, side = 3, line = 0.4, adj = adj, font = 2, cex = 1)

# ---------------- Figure 1: mHAP-III ----------------
zm <- cox.zph(coxph(Surv(time, status) ~ mhap3, d), transform = "identity")
cal <- read.csv("results/campani/published_mhap3_calibration.csv")
pdf(file.path(FD, "fig1_mhap3_assessment.pdf"), 7.2, 6.6)
layout(matrix(c(1, 1, 1, 2, 3, 4), 2, 3, byrow = TRUE), heights = c(1, 1)); par0(mar = c(3.8, 4.2, 2.2, 1))
plot(zm[1], resid = FALSE, se = TRUE, lwd = 2, col = BLUE, xlim = c(0, 60), xlab = "Months since first TACE",
     ylab = "Effect of mHAP-III (log hazard ratio)", main = "Effect of the mHAP-III score over follow-up (all 1,006 patients)")
abline(h = coef(coxph(Surv(time, status) ~ mhap3, d)), lty = 2, col = GREY)
legend("topright", c("Estimated effect over time (95% band)", "Constant effect assumed by a Cox model"), col = c(BLUE, GREY), lty = c(1, 2), lwd = c(2, 1), bty = "n", cex = 0.85)
panel("A", adj = -0.06)
for (k in seq_along(c(12, 36, 60))) { t <- c(12, 36, 60)[k]; x <- cal[cal$months == t, ]
  plot(0:1, 0:1, type = "n", xlab = "Predicted survival (published mHAP-III)", ylab = "Observed survival",
       main = sprintf("%d-year survival", t / 12)); abline(0, 1, lty = 3, col = GREY)
  segments(x$pred, x$lo, x$pred, x$hi, col = BLUE); points(x$pred, x$obs, pch = 19, col = BLUE)
  if (k == 1) legend("topleft", c("Observed (95% CI), by fifth", "Perfect calibration"), pch = c(19, NA), lty = c(NA, 3), col = c(BLUE, GREY), bty = "n", cex = 0.8)
  panel(LETTERS[k + 1]) }
dev.off()

# ---------------- Figure 2: AFT diagnostics ----------------
fit <- survreg(f7, dev, dist = "lognormal"); lp <- predict(fit, type = "lp")
e <- (log(dev$time) - lp) / fit$scale; cs <- -log(pmax(1 - pnorm(e), 1e-12))
qq <- function(g) { p <- seq(0.1, 0.7, 0.05); sapply(split(dev, g), function(x) quantile(survfit(Surv(time, status) ~ 1, x), probs = p)$quantile) }
pdf(file.path(FD, "fig2_aft_diagnostics.pdf"), 7.2, 5.8); par(mfrow = c(2, 2)); par0(mar = c(3.8, 4.2, 2.2, 1))
for (k in 1:2) { q <- list(qq(dev$multi), qq(dev$lafp > median(dev$lafp)))[[k]]; m <- max(q, na.rm = TRUE)
  plot(q[, 1], q[, 2], pch = 19, col = RED, xlim = c(0, m), ylim = c(0, m),
       xlab = c("Single tumor: survival time (months)", "AFP below median: survival time (months)")[k],
       ylab = c("Multiple tumors: survival time (months)", "AFP above median: survival time (months)")[k],
       main = c("Survival-time quantiles by tumor number", "Survival-time quantiles by AFP")[k])
  b <- coef(lm(q[, 2] ~ 0 + q[, 1])); abline(0, b, col = RED, lwd = 1.5); abline(0, 1, lty = 3, col = GREY)
  legend("topleft", c(sprintf("Line through origin (time ratio %.2f)", b), "Equal survival"), lty = c(1, 3), col = c(RED, GREY), bty = "n", cex = 0.8)
  panel(LETTERS[k]) }
km <- survfit(Surv(e, dev$status) ~ 1); ee <- seq(-3, 3, 0.05)
plot(km, conf.int = FALSE, lwd = 2, xlim = c(-3, 3), xlab = "Standardized residual", ylab = "Proportion with larger residual", main = "Residuals against the normal law")
lines(ee, 1 - pnorm(ee), col = RED, lwd = 2, lty = 2)
legend("bottomleft", c("Observed residuals (Kaplan-Meier)", "Expected under the lognormal model"), col = c("black", RED), lty = c(1, 2), lwd = 2, bty = "n", cex = 0.8); panel("C")
na <- survfit(Surv(cs, dev$status) ~ 1, ctype = 1)
plot(na$time, -log(na$surv), type = "s", lwd = 2, col = RED, xlim = c(0, 3), ylim = c(0, 3), xlab = "Cox-Snell residual", ylab = "Cumulative hazard of residual", main = "Cox-Snell residuals")
abline(0, 1, lty = 3, col = GREY)
legend("topleft", c("Observed", "Expected if the model fits (identity)"), col = c(RED, GREY), lty = c(1, 3), lwd = c(2, 1), bty = "n", cex = 0.8); panel("D")
dev.off()

# ---------------- Figure 3: validation against published mHAP-III ----------------
lnS <- function(lp, s, t = 1:48) 1 - pnorm(outer(-lp, log(t), "+") / s)
Sa <- lnS(predict(fit, val, type = "lp"), fit$scale)
Sp <- matrix(NA, nrow(val), 48); Sp[, 12] <- val$m3_1y; Sp[, 36] <- val$m3_3y
cal5 <- function(S, t) { rk <- 1 - S[, t]; g <- cut(rk, unique(quantile(rk, 0:5 / 5)), include.lowest = TRUE)
  do.call(rbind, lapply(split(seq_along(rk), g), function(i) { k <- summary(survfit(Surv(time, status) ~ 1, val[i, ]), times = t, extend = TRUE)
    c(pred = mean(rk[i]), obs = 1 - k$surv, lo = 1 - k$upper, hi = 1 - k$lower) })) }
nb <- function(risk, pt, t) { tr <- risk >= pt; if (!any(tr)) return(0); F <- km_risk(val[tr, ], t); mean(tr) * (F - (1 - F) * pt / (1 - pt)) }
pdf(file.path(FD, "fig3_validation.pdf"), 7.2, 6.0); par(mfrow = c(2, 2)); par0(mar = c(3.8, 4.2, 2.2, 1))
for (k in 1:2) { t <- c(12, 36)[k]
  plot(0:1, 0:1, type = "n", xlab = "Predicted risk of death", ylab = "Observed risk of death", main = sprintf("Calibration at %d months", t)); abline(0, 1, lty = 3, col = GREY)
  for (j in 1:2) { cp <- cal5(list(Sp, Sa)[[j]], t); o <- c(-0.008, 0.008)[j]; cl <- c(GREY, RED)[j]
    segments(cp[, "pred"] + o, cp[, "lo"], cp[, "pred"] + o, cp[, "hi"], col = cl); points(cp[, "pred"] + o, cp[, "obs"], pch = c(17, 19)[j], col = cl) }
  legend("topleft", c("mHAP-III (published)", "pAFT-TACE", "Perfect calibration"), col = c(GREY, RED, GREY), pch = c(17, 19, NA), lty = c(NA, NA, 3), bty = "n", cex = 0.8)
  panel(LETTERS[k]) }
for (k in 1:2) { t <- c(12, 36)[k]; pts <- if (t == 12) seq(0.05, 0.5, 0.01) else seq(0.3, 0.9, 0.01)
  na_ <- sapply(pts, function(p) nb(rep(1, nrow(val)), p, t)); n1 <- sapply(pts, function(p) nb(1 - Sp[, t], p, t)); n2 <- sapply(pts, function(p) nb(1 - Sa[, t], p, t))
  plot(pts, na_, type = "l", lty = 2, col = "black", ylim = c(-0.02, max(c(n1, n2)) + 0.03), xlab = sprintf("Risk threshold for acting (%d-month risk of death)", t),
       ylab = "Net benefit", main = sprintf("Decision curve at %d months", t))
  abline(h = 0, col = "grey80"); lines(pts, n1, col = GREY, lwd = 2); lines(pts, n2, col = RED, lwd = 2)
  legend("topright", c("mHAP-III (published)", "pAFT-TACE", "Act for all patients", "Act for no patient"), col = c(GREY, RED, "black", "grey80"), lty = c(1, 1, 2, 1), lwd = c(2, 2, 1, 1), bty = "n", cex = 0.8)
  panel(LETTERS[k + 2]) }
dev.off()

# ---------------- Figure 4: nomogram ----------------
file.copy(file.path(FD, "nomogram.pdf"), file.path(FD, "fig4_nomogram.pdf"), overwrite = TRUE)

# ---------------- Figure 5: risk groups ----------------
gv <- read.csv("results/aft_tace/risk_groups_validation.csv"); pts_dev <- read.csv("results/aft_tace/points_chart_development.csv")
S <- fromJSON("results/aft_tace/summary.json"); cut <- S$group_cut_dev
score <- function(tab, x) { s <- 0
  br <- list(afp = c(-Inf, 20, 200, 1000, Inf), alb = c(-Inf, 3, 3.5, 4, Inf), bili = c(-Inf, 1, 2, Inf), size = c(-Inf, 3, 5, 7, 10, Inf))
  raw <- list(afp = exp(x$lafp), alb = x$alb, bili = exp(x$lbili), size = x$size)
  for (v in names(br)) { g <- as.integer(cut(raw[[v]], br[[v]], right = FALSE)); s <- s + tab$points[tab$predictor == v][g] }
  for (v in c("multi", "varices", "ascites")) s <- s + tab$points[tab$predictor == v][x[[v]] + 1]; s }
val$pts <- score(pts_dev, val)
val$grp <- factor(ifelse(val$pts < cut[1], "Low", ifelse(val$pts < cut[2], "Intermediate", "High")), c("Low", "Intermediate", "High"))
stopifnot(all(as.integer(table(val$grp)) == gv$n))
cols <- c("#2a9d8f", "#e9a23b", RED); kmg <- survfit(Surv(time, status) ~ grp, val)
pdf(file.path(FD, "fig5_risk_groups.pdf"), 6.4, 4.2); par0(mar = c(3.8, 4.2, 1, 1))
plot(kmg, col = cols, lwd = 2.2, xlim = c(0, 48), xaxt = "n", xlab = "Months since first TACE", ylab = "Overall survival")
axis(1, seq(0, 48, 12))
legend("topright", sprintf("%s risk: %s points (n = %d)", gv$group,
       c(sprintf("0-%d", cut[1] - 1), sprintf("%d-%d", cut[1], cut[2] - 1), sprintf("%d or more", cut[2])), gv$n),
       col = cols, lwd = 2.2, bty = "n", cex = 0.85, inset = c(0, 0))
dev.off()
cat("figures written\n")
