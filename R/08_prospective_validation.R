# 08_prospective_validation.R : Stage 3b - prespecified validation of the FROZEN AFT-TACE model in the prospective cohort
#
# Usage:  Rscript R/08_prospective_validation.R <cohort.csv> <output_dir>
#
# Input: one row per patient, columns (see prospective/TEMPLATE_prospective_cohort.csv)
#   id, afp (ng/mL), albumin (g/dL), bilirubin (mg/dL), tumor_size_cm, multiple_tumors (0/1), varices (0/1), ascites (0/1),
#   mhap3_1y_percent (mHAP-III predicted 1-year survival, %, from the LiverCancer.eu calculator),
#   date_first_tace, date_last_followup_or_death (YYYY-MM-DD), dead (0/1)
#
# Prespecified analysis (frozen before any prospective outcome is seen):
#   Primary   - calibration of AFT-TACE at 12 months: observed/expected ratio and calibration slope, with 95% CIs.
#   Secondary - Brier score at 12 months, AFT-TACE minus mHAP-III (negative favours AFT-TACE), 95% bootstrap CI;
#               C-index of both models and their difference; the same measures at 6 and 24 months when at least
#               25 patients remain under follow-up at that time.
#   Pooled    - the prospective Brier difference at 12 months combined with the temporal-validation estimate
#               by fixed-effect inverse-variance weighting.
# The model coefficients are read from frozen_model/AFT-TACE_frozen_model.json and are never re-estimated here.
suppressMessages({library(survival); library(jsonlite)}); source("R/utils_metrics.R"); set.seed(2028)
args <- commandArgs(TRUE); if (length(args) < 2) stop("usage: Rscript R/08_prospective_validation.R <cohort.csv> <output_dir>")
x <- read.csv(args[1], stringsAsFactors = FALSE); out <- args[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
fz <- fromJSON("frozen_model/AFT-TACE_frozen_model.json"); ref <- fromJSON("frozen_model/temporal_validation_reference.json")
need <- c("id", "afp", "albumin", "bilirubin", "tumor_size_cm", "multiple_tumors", "varices", "ascites", "mhap3_1y_percent",
          "date_first_tace", "date_last_followup_or_death", "dead")
miss <- setdiff(need, names(x)); if (length(miss)) stop("missing columns: ", paste(miss, collapse = ", "))
x <- x[complete.cases(x[need]), ]
x$time <- as.numeric(as.Date(x$date_last_followup_or_death) - as.Date(x$date_first_tace)) / 30.4375; x$status <- x$dead
if (any(x$time <= 0)) stop("follow-up end on or before first TACE for: ", paste(x$id[x$time <= 0], collapse = ", "))
# out-of-range flags (outside the 1st-99th percentile of the development data)
rg <- fz$development_ranges
flags <- data.frame(id = x$id, afp = x$afp < rg$afp[1] | x$afp > rg$afp[2], albumin = x$albumin < rg$albumin[1] | x$albumin > rg$albumin[2],
                    bilirubin = x$bilirubin < rg$bilirubin[1] | x$bilirubin > rg$bilirubin[2], size = x$tumor_size_cm < rg$tumor_size_cm[1] | x$tumor_size_cm > rg$tumor_size_cm[2])
# frozen predictions
cf <- fz$coefficients; grid <- 1:48
mu <- fz$intercept + cf$log_afp * log(x$afp) + cf$albumin * x$albumin + cf$log_bilirubin * log(x$bilirubin) + cf$tumor_size_cm * x$tumor_size_cm +
  cf$multiple_tumors * x$multiple_tumors + cf$varices * x$varices + cf$ascites * x$ascites
S_aft <- 1 - pnorm(outer(-mu, log(grid), "+") / fz$scale)
lp3 <- log(-log(pmin(pmax(x$mhap3_1y_percent, 0.5), 99.5) / 100))
S_m3 <- exp(-outer(exp(lp3), fz$comparator_mhap3$H0))
write.csv(data.frame(id = x$id, median_survival_months = exp(mu), aft_surv12 = S_aft[, 12], aft_surv24 = S_aft[, 24], mhap3_surv12 = S_m3[, 12]),
          file.path(out, "predictions.csv"), row.names = FALSE)
# measures
B <- 2000; bi <- replicate(B, sample(nrow(x), replace = TRUE))
at_risk <- function(t) sum(x$time >= t)
H <- c(6, 12, 24); H <- H[sapply(H, at_risk) >= 25 | H == 12]
res <- do.call(rbind, lapply(H, function(t) {
  oe <- oe_ratio(S_aft, x, t); oeb <- apply(bi, 2, function(i) oe_ratio(S_aft[i, ], x[i, ], t))
  sl <- tryCatch({ z <- log(-log(pmin(pmax(S_aft[, t], 1e-6), 1 - 1e-6))); f <- coxph(Surv(pmin(x$time, t), ifelse(x$time > t, 0, x$status)) ~ z); c(coef(f), confint(f)) }, error = function(e) rep(NA, 3))
  ba <- brier_contrib(S_aft, x, t)[, 1]; bm <- brier_contrib(S_m3, x, t)[, 1]; db <- boot_mean(ba - bm, bi)
  ca <- cindex(S_aft, x, t); cm <- cindex(S_m3, x, t)
  dcb <- apply(bi[, 1:1000], 2, function(i) cindex(S_aft[i, ], x[i, ], t) - cindex(S_m3[i, ], x[i, ], t))
  data.frame(months = t, at_risk = at_risk(t), deaths_by_t = sum(x$status == 1 & x$time <= t),
    OE_aft = oe, OE_lo = quantile(oeb, .025), OE_hi = quantile(oeb, .975), OE_mhap3 = oe_ratio(S_m3, x, t),
    slope_aft = sl[1], slope_lo = sl[2], slope_hi = sl[3],
    Brier_aft = mean(ba), Brier_mhap3 = mean(bm), dBrier = db["est"], dBrier_lo = db["lo"], dBrier_hi = db["hi"], p_dBrier = db["p"],
    C_aft = ca, C_mhap3 = cm, dC = ca - cm, dC_lo = quantile(dcb, .025), dC_hi = quantile(dcb, .975), row.names = NULL) }))
# pooled 12-month Brier difference (temporal + prospective), fixed-effect inverse variance
p12 <- res[res$months == 12, ]; se_p <- (p12$dBrier_hi - p12$dBrier_lo) / (2 * 1.96); se_t <- (ref$dBrier12[3] - ref$dBrier12[2]) / (2 * 1.96)
w <- c(1 / se_t^2, 1 / se_p^2); est <- sum(w * c(ref$dBrier12[1], p12$dBrier)) / sum(w); se <- sqrt(1 / sum(w))
pooled <- data.frame(source = c("temporal validation", "prospective", "pooled"), dBrier12 = c(ref$dBrier12[1], p12$dBrier, est),
                     lo = c(ref$dBrier12[2], p12$dBrier_lo, est - 1.96 * se), hi = c(ref$dBrier12[3], p12$dBrier_hi, est + 1.96 * se))
write.csv(res, file.path(out, "prospective_results.csv"), row.names = FALSE); write.csv(pooled, file.path(out, "pooled_brier12.csv"), row.names = FALSE)
write.csv(flags[rowSums(flags[-1]) > 0, ], file.path(out, "out_of_range_flags.csv"), row.names = FALSE)
# calibration figure at 12 months (thirds of predicted risk)
pdf(file.path(out, "calibration_12m.pdf"), 4, 3.6); par(mar = c(3.8, 3.8, 1.5, 0.6), las = 1, bty = "l", mgp = c(2.4, 0.7, 0))
plot(0:1, 0:1, type = "n", xlab = "Predicted 12-month risk of death", ylab = "Observed (Kaplan-Meier)", main = "AFT-TACE, prospective cohort"); abline(0, 1, lty = 3)
r <- 1 - S_aft[, 12]; g <- cut(r, unique(quantile(r, 0:3 / 3)), include.lowest = TRUE)
for (ii in split(seq_along(r), g)) { k <- summary(survfit(Surv(time, status) ~ 1, x[ii, ]), times = 12, extend = TRUE)
  segments(mean(r[ii]), 1 - k$upper, mean(r[ii]), 1 - k$lower, col = "#e0573a"); points(mean(r[ii]), 1 - k$surv, pch = 19, col = "#e0573a") }
dev.off()
sink(file.path(out, "summary.txt"))
cat("AFT-TACE prospective validation  |  frozen model version", fz$version, "frozen on", fz$frozen_on, "\n")
cat("Input:", args[1], " patients:", nrow(x), " deaths:", sum(x$status), " median follow-up (reverse KM):",
    round(summary(survfit(Surv(time, 1 - status) ~ 1, x))$table["median"], 1), "months\n")
if (grepl("MOCK", args[1])) cat("*** MOCK DATA: synthetic patients for testing the pipeline only. These numbers are not results. ***\n")
cat("\nPRIMARY (12 months): O/E =", sprintf("%.2f (%.2f-%.2f)", p12$OE_aft, p12$OE_lo, p12$OE_hi),
    "; calibration slope =", sprintf("%.2f (%.2f-%.2f)", p12$slope_aft, p12$slope_lo, p12$slope_hi), "\n\n")
print(res, digits = 3, row.names = FALSE); cat("\nPooled 12-month Brier difference (AFT-TACE minus mHAP-III):\n"); print(pooled, digits = 3, row.names = FALSE)
cat("\nPatients outside development ranges:", sum(rowSums(flags[-1]) > 0), "\n"); sink()
cat(readLines(file.path(out, "summary.txt")), sep = "\n")
