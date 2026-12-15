# 25_extended_verification_metrics.R
#   A. verification of every quantity derived from the frozen model: linear predictor, survival, CDF, hazard, median,
#      bounds and monotonicity for every validation patient, time ratios reported in the table, nomogram direction and scales
#   B. additional performance measures: time-dependent AUC (12, 24, 36 months), calibration at 24 months,
#      bootstrap 95% CIs for O/E and calibration slopes, inverse-probability-of-censoring weights that hit the 0.05 bound
source("R/utils_selection.R"); source("R/utils_metrics.R"); suppressMessages({library(jsonlite); library(riskRegression)}); set.seed(2037)
OUT <- function(f) file.path("results/leakfree", f); R <- list()
lf <- readRDS(OUT("leakfree_fit.rds")); M <- lf$B$model; vars <- lf$B$vars; devi <- lf$devi; vali <- lf$vali; Sp <- lf$Sp
b <- M$coef; s <- M$scale; Q <- M$Q; g <- Q^-2
# ---------- A. derived quantities ----------
lp_hand <- as.numeric(b[1] + as.matrix(vali[vars]) %*% b[vars])
R$lp_max_abs_diff <- max(abs(lp_hand - M$lp(vali)))
grid <- seq(0.25, 120, by = 0.25)
Sv <- t(sapply(lp_hand, function(l) gg_S((log(grid) - l) / s, Q)))
R$S_in_unit_interval <- all(Sv >= 0 & Sv <= 1); R$S_monotone_all_patients <- all(apply(Sv, 1, function(x) all(diff(x) <= 1e-12)))
R$S_grid_vs_model_max_diff <- max(abs(Sv[, match(c(12, 24, 36), grid)] - M$S(vali)[, c(12, 24, 36)]))
w <- function(t, l) (log(t) - l) / s
haz <- function(t, l) exp(gg_logf(w(t, l), Q, s, log(t))) / gg_S(w(t, l), Q)
hnum <- function(t, l, h = 1e-4) -(log(gg_S(w(t + h, l), Q)) - log(gg_S(w(t - h, l), Q))) / (2 * h)
pts <- expand.grid(t = c(3, 12, 24, 36, 60), i = seq_along(lp_hand)[seq(1, length(lp_hand), 20)])
R$hazard_max_rel_diff <- max(abs(mapply(function(t, i) haz(t, lp_hand[i]) / hnum(t, lp_hand[i]) - 1, pts$t, pts$i)))
cdf_pg <- function(t, l) { u <- g * exp(Q * w(t, l)); pgamma(u, g) }          # Q > 0: F = P(g, u)
R$cdf_max_abs_diff <- max(abs(mapply(function(t, i) cdf_pg(t, lp_hand[i]) - (1 - gg_S(w(t, lp_hand[i]), Q)), pts$t, pts$i)))
# hazard shape at the median patient (Q in (0, 1) with sigma < 1: arc-shaped hazard is possible)
lm_ <- median(lp_hand); tt <- c(1, 3, 6, 12, 24, 36, 60, 96); R$hazard_median_patient <- setNames(sapply(tt, haz, l = lm_), tt)
# time ratios reported in the table: exp(beta * scale unit)
units <- c(lafp = log(10), alb = 1, lbili = log(2), size = 1, multi = 1, varices = 1, smoking = 1, hgb = 1, htn = 1, lcr = log(2))
tab <- readLines("../latex/tables/time_ratios_v3.tex"); rep_tr <- as.numeric(sub("^[^&]*& ([0-9.]+) .*", "\\1", tab))
R$table_TR <- setNames(rep_tr, vars); R$computed_TR <- setNames(round(exp(b[vars] * units[vars]), 2), vars)
R$table_TR_match <- all(abs(R$table_TR - R$computed_TR) < 1e-9)
R$sign_TR_consistent <- all((b[vars] > 0) == (exp(b[vars]) > 1))
# nomogram: points for each predictor decrease predicted log time; check direction and that ticks map to model contributions
ax_at <- list(lafp = log(c(0.5, 300000)), alb = c(2, 5.5), lbili = log(c(0.1, 3)), size = c(1, 16), multi = 0:1, varices = 0:1, smoking = 0:1, hgb = c(6, 19), htn = 0:1, lcr = log(c(0.08, 2.2)))
risk <- function(v, x) -b[[v]] * x; U <- max(sapply(names(ax_at), function(v) diff(range(risk(v, ax_at[[v]]))))) / 100
pts_of <- function(v, x) (risk(v, x) - min(risk(v, ax_at[[v]]))) / U
R$nomogram_points_unit_log_time <- U
R$nomogram_direction <- sapply(names(ax_at), function(v) if (b[[v]] > 0) "higher value -> fewer points (longer survival)" else "higher value -> more points (shorter survival)")
base_lp <- b[[1]] + sum(sapply(names(ax_at), function(v) -min(risk(v, ax_at[[v]]))))
Pv <- rowSums(sapply(names(ax_at), function(v) pts_of(v, vali[[v]])))
R$nomogram_vs_model_S12_S24_S36 <- max(abs(sapply(c(12, 24, 36), function(t) gg_S((log(t) - (base_lp - Pv * U)) / s, Q)) - M$S(vali)[, c(12, 24, 36)]))
R$validation_patients_outside_nomogram_axes <- sum(sapply(names(ax_at), function(v) vali[[v]] < min(ax_at[[v]]) - 1e-9 | vali[[v]] > max(ax_at[[v]]) + 1e-9) > 0)
R$predicted_S12_range <- range(M$S(vali)[, 12]); R$predicted_S36_range <- range(M$S(vali)[, 36])
w50 <- uniroot(function(z) gg_S(z, Q) - 0.5, c(-10, 10), tol = 1e-12)$root; med <- exp(lp_hand + s * w50)
R$predicted_median_range <- range(med); R$predicted_median_quartiles <- unname(quantile(med, c(.25, .5, .75)))
# ---------- B. performance ----------
SA <- lf$SA; Sm <- local({ et <- sort(unique(devi$time[devi$status == 1]))
  dH <- sapply(et, function(u) sum(devi$time == u & devi$status == 1) / sum(exp(devi$mhap3)[devi$time >= u])); H0 <- sapply(1:48, function(t) sum(dH[et <= t]))
  exp(-outer(exp(vali$mhap3), H0)) })
sc <- Score(list(pAFT = 1 - SA[, c(12, 24, 36)], local = 1 - Sm[, c(12, 24, 36)]), formula = Surv(time, status) ~ 1, data = vali, times = c(12, 24, 36),
            metrics = "auc", null.model = FALSE, conf.int = TRUE, contrasts = TRUE, cens.model = "km")
au <- as.data.frame(sc$AUC$score); R$tdAUC <- au[, c("model", "times", "AUC", "lower", "upper")]
dl <- as.data.frame(sc$AUC$contrasts); R$tdAUC_diff <- dl[, c("times", "model", "reference", "delta.AUC", "lower", "upper", "p")]
pub <- Score(list(published = cbind(1 - Sp[, 12]), published36 = cbind(1 - Sp[, 36])), formula = Surv(time, status) ~ 1, data = vali, times = 12, metrics = "auc", null.model = FALSE)
R$tdAUC_published12 <- as.data.frame(pub$AUC$score)[1, c("AUC", "lower", "upper")]
pub36 <- Score(list(published36 = cbind(1 - Sp[, 36])), formula = Surv(time, status) ~ 1, data = vali, times = 36, metrics = "auc", null.model = FALSE)
R$tdAUC_published36 <- as.data.frame(pub36$AUC$score)[1, c("AUC", "lower", "upper")]
pa36 <- Score(list(pAFT = cbind(1 - SA[, 36]), published = cbind(1 - Sp[, 36])), formula = Surv(time, status) ~ 1, data = vali, times = 36, metrics = "auc", null.model = FALSE, contrasts = TRUE)
pa12 <- Score(list(pAFT = cbind(1 - SA[, 12]), published = cbind(1 - Sp[, 12])), formula = Surv(time, status) ~ 1, data = vali, times = 12, metrics = "auc", null.model = FALSE, contrasts = TRUE)
R$tdAUC_vs_published <- rbind(as.data.frame(pa12$AUC$contrasts), as.data.frame(pa36$AUC$contrasts))[, c("times", "model", "reference", "delta.AUC", "lower", "upper", "p")]
# calibration with bootstrap CIs (same 1,000 validation bootstrap samples as the other comparisons)
bi <- readRDS("results/boot_idx.rds")
calci <- function(S, t) { e <- c(oe_ratio(S, vali, t), cal_slope(S, vali, t))
  bb <- apply(bi, 2, function(i) c(oe_ratio(S[i, ], vali[i, ], t), cal_slope(S[i, ], vali[i, ], t)))
  c(OE = e[1], OE_lo = unname(quantile(bb[1, ], .025)), OE_hi = unname(quantile(bb[1, ], .975)), slope = e[2], slope_lo = unname(quantile(bb[2, ], .025)), slope_hi = unname(quantile(bb[2, ], .975))) }
R$calibration <- list(pAFT_12 = calci(SA, 12), pAFT_24 = calci(SA, 24), pAFT_36 = calci(SA, 36), published_12 = calci(Sp, 12), published_36 = calci(Sp, 36), local_24 = calci(Sm, 24))
R$brier24 <- c(pAFT = mean(brier_contrib(SA, vali, 24)[, 1]), local = mean(brier_contrib(Sm, vali, 24)[, 1]))
# IPCW: censoring distribution and weights at the 0.05 bound
G <- survfit(Surv(time, 1 - status) ~ 1, vali); Gf <- stepfun(G$time, c(1, G$surv))
R$G_at <- setNames(Gf(c(12, 24, 36)), c(12, 24, 36))
R$n_event_weights_bounded <- sapply(c(12, 24, 36), function(t) sum(vali$status == 1 & vali$time <= t & Gf(vali$time - 1e-8) < 0.05))
R$n_at_risk <- setNames(sapply(c(12, 24, 36), function(t) sum(vali$time >= t)), c(12, 24, 36))
write_json(R, OUT("extended_verification_metrics.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
str(R[!names(R) %in% c("tdAUC", "tdAUC_diff", "tdAUC_vs_published")]); print(R$tdAUC); print(R$tdAUC_diff); print(R$tdAUC_vs_published)
