# utils_metrics.R : shared performance measures for survival predictions given as S(t), t = 1..48 months
suppressMessages(library(survival))

# IPCW Brier score contributions (Graf et al. 1999); censoring distribution by reverse Kaplan-Meier in the scored cohort
brier_contrib <- function(S, dd, times) {
  G <- survfit(Surv(dd$time, 1 - dd$status) ~ 1); Gf <- stepfun(G$time, c(1, G$surv))
  sapply(times, function(t) { ev <- dd$time <= t & dd$status == 1; at <- dd$time > t
    w <- ifelse(ev, 1 / pmax(Gf(dd$time - 1e-8), 0.05), ifelse(at, 1 / Gf(t), 0))
    w * ((!ev) - S[, t])^2 }) }
# integrated Brier score over [3, 36] months, per patient (trapezoidal rule)
ibs_contrib <- function(S, dd, tt = 3:36) { B <- brier_contrib(S, dd, tt); k <- length(tt)
  as.numeric((B[, -1, drop = FALSE] %*% rep(1, k - 1) + B[, -k, drop = FALSE] %*% rep(1, k - 1)) / 2 / diff(range(tt))) }
cindex <- function(S, dd, t = 24) concordancefit(Surv(dd$time, dd$status), 1 - S[, t], reverse = TRUE)$concordance
km_risk <- function(dd, t) 1 - summary(survfit(Surv(time, status) ~ 1, dd), times = t, extend = TRUE)$surv
oe_ratio <- function(S, dd, t) km_risk(dd, t) / mean(1 - S[, t])
# calibration slope at horizon t: Cox regression of the outcome, censored at t, on the complementary log-log of predicted t-month risk
cal_slope <- function(S, dd, t = 24) { x <- log(-log(pmin(pmax(S[, t], 1e-6), 1 - 1e-6)))
  unname(coef(coxph(Surv(pmin(dd$time, t), ifelse(dd$time > t, 0, dd$status)) ~ x))) }
# net benefit of "treat if predicted t-month risk >= pt" (Vickers et al. 2008, survival version)
net_benefit <- function(risk, dd, pt, t = 24) { tr <- risk >= pt; if (!any(tr)) return(0)
  F <- km_risk(dd[tr, ], t); mean(tr) * (F - (1 - F) * pt / (1 - pt)) }
# paired bootstrap summary of a per-patient difference vector
boot_mean <- function(v, idx) { b <- apply(idx, 2, function(i) mean(v[i]))
  c(est = mean(v), lo = unname(quantile(b, .025)), hi = unname(quantile(b, .975)), p = max(2 * min(mean(b >= 0), mean(b <= 0)), 1 / ncol(idx))) }
