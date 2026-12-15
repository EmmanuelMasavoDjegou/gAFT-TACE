# 13_residual_diagnostics.R : the four residual diagnostics, development cohort (n = 621)
#   Schoenfeld  : time trend in a predictor's effect -> non-proportional hazards (Cox model with the pAFT-TACE predictors)
#   Cox-Snell   : departure from the 45-degree line -> poor overall fit (pAFT-TACE)
#   Martingale  : systematic curve against a covariate -> nonlinear effect (pAFT-TACE, each continuous predictor)
#   Deviance    : large residuals -> potentially influential or poorly fitted patients (pAFT-TACE)
# For the lognormal AFT model: Cox-Snell r = -log S(T|x); martingale m = status - r;
# deviance d = sign(m) * sqrt(-2 [m + status * log(status - m)])   (Therneau, Grambsch & Fleming 1990)
suppressMessages({library(survival); library(jsonlite)})
FD <- "results/figures"; BLUE <- "#2e6f9e"; RED <- "#d1495b"; GREY <- "#6b6b6b"
d <- read.csv("data/analysis.csv"); dev <- d[d$period == "dev", ]
f7 <- Surv(time, status) ~ lafp + alb + lbili + size + multi + varices + ascites
par0 <- function(...) par(las = 1, bty = "l", mgp = c(2.3, 0.6, 0), tcl = -0.3, cex.axis = 0.85, cex.lab = 0.95, cex.main = 1, font.main = 1, ...)
panel <- function(lab) mtext(lab, side = 3, line = 0.4, adj = -0.2, font = 2, cex = 1)
R <- list()

# ---------- pAFT-TACE residuals ----------
fit <- survreg(f7, dev, dist = "lognormal"); lp <- predict(fit, type = "lp")
z <- (log(dev$time) - lp) / fit$scale
cs <- -log(pmax(pnorm(z, lower.tail = FALSE), 1e-300))
mart <- dev$status - cs
devr <- sign(mart) * sqrt(-2 * (mart + ifelse(dev$status == 1, log(pmax(dev$status - mart, 1e-300)), 0)))
R$n_deviance_beyond3 <- sum(abs(devr) > 3); R$n_deviance_beyond2_5 <- sum(abs(devr) > 2.5); R$deviance_range <- range(devr)
# influence of the most extreme patients: refit without the patients with |deviance| > 2.5
out <- abs(devr) > 2.5
if (any(out)) { f2 <- survreg(f7, dev[!out, ], dist = "lognormal")
  R$max_change_time_ratio_pct <- max(abs(exp(coef(f2)[-1]) / exp(coef(fit)[-1]) - 1)) * 100 }
# martingale residuals against each continuous predictor: lowess and a test of curvature (quadratic term)
cont <- c(lafp = "log AFP", alb = "Albumin (g/dL)", lbili = "log bilirubin", size = "Largest tumor (cm)")
R$martingale_quad_p <- sapply(names(cont), function(v) { x <- dev[[v]]; summary(lm(mart ~ x + I(x^2)))$coefficients[3, 4] })
# nonlinearity test in the model itself: natural splines vs linear terms (likelihood-ratio)
fs <- survreg(Surv(time, status) ~ splines::ns(lafp, 3) + splines::ns(alb, 3) + splines::ns(lbili, 3) + splines::ns(size, 3) + multi + varices + ascites, dev, dist = "lognormal")
R$spline_vs_linear <- c(LR = 2 * (fs$loglik[2] - fit$loglik[2]), df = length(coef(fs)) - length(coef(fit)),
                        p = pchisq(2 * (fs$loglik[2] - fit$loglik[2]), length(coef(fs)) - length(coef(fit)), lower.tail = FALSE))

# ---------- Schoenfeld residuals: Cox model with the same predictors ----------
cx <- coxph(f7, dev); zp <- cox.zph(cx, transform = "identity")          # for plotting on the month scale
zk <- cox.zph(cx, transform = "km"); R$schoenfeld_p <- as.list(zk$table[, 3])   # tests (KM time scale), as in the text

# ---------- Figure: is the AFT form appropriate? (Schoenfeld + quantile and residual checks) ----------
qq <- function(g) { p <- seq(0.1, 0.7, 0.05); sapply(split(dev, g), function(x) quantile(survfit(Surv(time, status) ~ 1, x), probs = p)$quantile) }
pdf(file.path(FD, "fig_aft_form.pdf"), 7.4, 5.8); par(mfrow = c(2, 3)); par0(mar = c(3.9, 4.3, 2.3, 1))
lab <- c(lafp = "log AFP", size = "Largest tumor (per cm)", varices = "Varices")
for (k in seq_along(lab)) { v <- names(lab)[k]; i <- which(rownames(zp$table) == v)
  plot(zp[i], resid = FALSE, se = TRUE, lwd = 2, col = BLUE, xlim = c(0, 60), xlab = "Months since first TACE",
       ylab = "Effect (log hazard ratio)", main = sprintf("%s (PH test p = %s)", lab[v], formatC(zk$table[v, 3], format = "f", digits = 3)))
  abline(h = coef(cx)[v], lty = 2, col = GREY)
  if (k == 1) legend("topright", c("Estimated effect (95% band)", "Constant (Cox) effect"), col = c(BLUE, GREY), lty = c(1, 2), lwd = c(2, 1), bty = "n", cex = 0.75)
  panel(LETTERS[k]) }
for (k in 1:2) { q <- list(qq(dev$multi), qq(dev$lafp > median(dev$lafp)))[[k]]; m <- max(q, na.rm = TRUE)
  plot(q[, 1], q[, 2], pch = 19, col = RED, xlim = c(0, m), ylim = c(0, m),
       xlab = c("Single tumor: survival time (months)", "AFP below median: time (months)")[k],
       ylab = c("Multiple tumors: time (months)", "AFP above median: time (months)")[k],
       main = c("Survival-time quantiles, tumor number", "Survival-time quantiles, AFP")[k])
  b <- coef(lm(q[, 2] ~ 0 + q[, 1])); abline(0, b, col = RED, lwd = 1.5); abline(0, 1, lty = 3, col = GREY)
  legend("topleft", c(sprintf("Line through origin (TR %.2f)", b), "Equal survival"), lty = c(1, 3), col = c(RED, GREY), bty = "n", cex = 0.75)
  panel(LETTERS[k + 3]) }
km <- survfit(Surv(z, dev$status) ~ 1); ee <- seq(-3, 3, 0.05)
plot(km, conf.int = FALSE, lwd = 2, xlim = c(-3, 3), xlab = "Standardized residual", ylab = "Proportion with larger residual", main = "Residuals vs the normal law")
lines(ee, 1 - pnorm(ee), col = RED, lwd = 2, lty = 2)
legend("bottomleft", c("Observed (Kaplan-Meier)", "Lognormal model"), col = c("black", RED), lty = c(1, 2), lwd = 2, bty = "n", cex = 0.75); panel("F")
dev.off()

# ---------- Figure: residual diagnostics of pAFT-TACE ----------
pdf(file.path(FD, "fig_residuals.pdf"), 7.4, 8.4); par(mfrow = c(3, 2)); par0(mar = c(3.9, 4.3, 2.3, 1))
na <- survfit(Surv(cs, dev$status) ~ 1, ctype = 1)
plot(na$time, -log(na$surv), type = "s", lwd = 2, col = RED, xlim = c(0, 3), ylim = c(0, 3),
     xlab = "Cox-Snell residual", ylab = "Cumulative hazard of residual", main = "Cox-Snell residuals: overall fit")
abline(0, 1, lty = 2, col = GREY)
legend("topleft", c("Observed", "45-degree line (perfect fit)"), col = c(RED, GREY), lty = c(1, 2), lwd = c(2, 1), bty = "n", cex = 0.8); panel("A")
plot(lp, devr, pch = 16, cex = 0.5, col = adjustcolor(RED, 0.5), xlab = "Linear predictor (log months)", ylab = "Deviance residual",
     main = "Deviance residuals: outlying patients", ylim = c(-5.2, max(devr) + 0.3))
abline(h = c(-3, 3), lty = 2, col = GREY); abline(h = 0, col = "grey85"); lines(lowess(lp, devr), lwd = 2)
points(lp[abs(devr) > 2.5], devr[abs(devr) > 2.5], pch = 1, cex = 1.3)
legend("bottom", c("Patient", "Smoother", "|residual| = 3", "|residual| > 2.5 (circled)"), pch = c(16, NA, NA, 1), lty = c(NA, 1, 2, NA), col = c(RED, "black", GREY, "black"), lwd = c(NA, 2, 1, NA), bty = "n", cex = 0.75, ncol = 2); panel("B")
for (k in seq_along(cont)) { v <- names(cont)[k]; x <- dev[[v]]
  plot(x, mart, pch = 16, cex = 0.45, col = adjustcolor(BLUE, 0.45), xlab = cont[v], ylab = "Martingale residual",
       main = sprintf("Martingale residuals: %s", sub(" \\(.*", "", cont[v])))
  abline(h = 0, lty = 2, col = GREY); lo <- lowess(x, mart, iter = 0); lines(lo, lwd = 2, col = "black")
  if (k == 1) legend("bottomleft", c("Patient", "Smoother (flat = linear effect adequate)"), pch = c(16, NA), lty = c(NA, 1), col = c(BLUE, "black"), lwd = c(NA, 2), bty = "n", cex = 0.75)
  panel(LETTERS[k + 2]) }
dev.off()
write_json(R, "results/tables/residual_diagnostics.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
str(R)
