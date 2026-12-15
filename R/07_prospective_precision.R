# 07_prospective_precision.R : Stage 3a - what can a 100-patient prospective cohort show?
# Simulates the planned prospective study by resampling temporal-validation patients (out-of-sample predictions)
# under three follow-up scenarios, and writes a synthetic MOCK cohort used to dry-run 08_prospective_validation.R.
suppressMessages({library(survival); library(jsonlite)}); source("R/utils_metrics.R"); set.seed(31)
d <- read.csv("data/analysis.csv"); val <- d[d$period == "val", ]
P <- readRDS("results/preds.rds")$P; S_aft <- P$PAR_lognormal_S7$val; S_m3 <- P$REF_mHAP3_cox$val
N <- 100; NSIM <- 1000
scen <- data.frame(scenario = c("12-month accrual + 6-month minimum follow-up", "12-month accrual + 12-month minimum follow-up",
                                "12-month accrual + 18-month minimum follow-up"), F = c(6, 12, 18))
one_sim <- function(Fmin) {
  i <- sample(nrow(val), N, replace = TRUE); x <- val[i, ]; C <- Fmin + runif(N, 0, 12)
  x$status <- ifelse(x$time > C, 0L, x$status); x$time <- pmin(x$time, C)
  a <- S_aft[i, ]; m <- S_m3[i, ]; db <- brier_contrib(a, x, 12)[, 1] - brier_contrib(m, x, 12)[, 1]
  c(deaths = sum(x$status), deaths12 = sum(x$status[x$time <= 12]), OE12 = oe_ratio(a, x, 12), slope12 = cal_slope(a, x, 12),
    dBrier12 = mean(db), t_dBrier12 = mean(db) / (sd(db) / sqrt(N)), dC = cindex(a, x, 12) - cindex(m, x, 12)) }
SIM <- lapply(scen$F, function(f) t(replicate(NSIM, one_sim(f))))
TAB <- do.call(rbind, lapply(seq_along(SIM), function(k) { s <- SIM[[k]]
  data.frame(scenario = scen$scenario[k], deaths_median = median(s[, "deaths"]), deaths12_median = median(s[, "deaths12"]),
    OE12_lo = quantile(s[, "OE12"], .025), OE12_hi = quantile(s[, "OE12"], .975),
    slope12_lo = quantile(s[, "slope12"], .025), slope12_hi = quantile(s[, "slope12"], .975),
    dBrier12_lo = quantile(s[, "dBrier12"], .025), dBrier12_hi = quantile(s[, "dBrier12"], .975),
    power_dBrier12 = mean(s[, "t_dBrier12"] < qnorm(0.05)), dC_lo = quantile(s[, "dC"], .025), dC_hi = quantile(s[, "dC"], .975), row.names = NULL) }))
# patients needed for 80% power (one-sided 5%) to detect the temporal-validation Brier improvement at 12 months
db_val <- brier_contrib(S_aft, val, 12)[, 1] - brier_contrib(S_m3, val, 12)[, 1]
n80 <- ceiling(((qnorm(0.95) + qnorm(0.8)) * sd(db_val) / mean(db_val))^2)
write.csv(TAB, "results/tables/prospective_precision.csv", row.names = FALSE)
write_json(list(n_for_80pct_power_dBrier12 = n80, effect_dBrier12_temporal = mean(db_val), sd_dBrier12 = sd(db_val)),
           "results/tables/prospective_power.json", auto_unbox = TRUE, pretty = TRUE)
print(TAB, digits = 3); cat("n for 80% power:", n80, "\n")

# ---- synthetic MOCK cohort (no real patient records): predictors resampled independently per variable,
#      outcomes simulated from the frozen model itself, administrative censoring 12-24 months
fz <- fromJSON("frozen_model/AFT-TACE_frozen_model.json")
pick <- function(x) sample(x, N, replace = TRUE)
mk <- data.frame(id = sprintf("MOCK-%03d", 1:N), afp = round(exp(pick(d$lafp)) * exp(rnorm(N, 0, 0.1)), 1),
  albumin = round(pick(d$alb) + rnorm(N, 0, 0.05), 2), bilirubin = round(exp(pick(d$lbili)) * exp(rnorm(N, 0, 0.05)), 2),
  tumor_size_cm = round(pmax(0.5, pick(d$size) + rnorm(N, 0, 0.2)), 1), multiple_tumors = rbinom(N, 1, mean(d$multi)),
  varices = rbinom(N, 1, mean(d$varices)), ascites = rbinom(N, 1, mean(d$ascites)))
cf <- fz$coefficients
mu <- fz$intercept + cf$log_afp * log(mk$afp) + cf$albumin * mk$albumin + cf$log_bilirubin * log(mk$bilirubin) + cf$tumor_size_cm * mk$tumor_size_cm +
  cf$multiple_tumors * mk$multiple_tumors + cf$varices * mk$varices + cf$ascites * mk$ascites
Tm <- exp(mu + fz$scale * rnorm(N)); C <- 12 + runif(N, 0, 12)
# mHAP-III 1-year survival for the mock patients: linear approximation of the published score fitted to the workbook values
mf <- lm(mhap3 ~ alb + lbili + lafp + size + multi, d)
lp3 <- predict(mf, data.frame(alb = mk$albumin, lbili = log(mk$bilirubin), lafp = log(mk$afp), size = mk$tumor_size_cm, multi = mk$multiple_tumors))
mk$mhap3_1y_percent <- round(100 * exp(-exp(lp3)), 1)
tace <- as.Date("2025-01-01") + sample(0:364, N, replace = TRUE)
mk$date_first_tace <- tace; mk$date_last_followup_or_death <- tace + round(pmin(Tm, C) * 30.4375); mk$dead <- as.integer(Tm <= C)
write.csv(mk, "prospective/MOCK_prospective_cohort.csv", row.names = FALSE)
cat("MOCK cohort written: ", N, "synthetic patients,", sum(mk$dead), "deaths\n")
