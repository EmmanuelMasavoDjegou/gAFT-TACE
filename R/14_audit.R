# 14_audit.R : analyses required by the pre-submission statistical audit
#   A. evidence for the seven predictors from the development cohort alone
#   B. information-leakage checks (imputation, points chart, risk groups)
#   C. points chart and nomogram: direction, 1 point = 10% shorter time, reproduction of predicted survival
#   D. varices: relation with liver function and portal hypertension, stability across cohorts, time-varying effect
#   E. consistency of the recorded mHAP-III values with a single prognostic formula
#   F. concordance with an alternative estimator (Uno, truncated at the horizon) as a robustness check
suppressMessages({library(readxl); library(survival); library(jsonlite)}); source("R/utils_metrics.R")
d <- read.csv("data/analysis.csv"); dev <- d[d$period == "dev", ]; val <- d[d$period == "val", ]
raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
MO <- 30.4375; tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
r <- raw[as.numeric(endd - tace) / MO > 0, ]; stopifnot(nrow(r) == nrow(d))
A <- list()
f5 <- Surv(time, status) ~ lafp + alb + lbili + size + multi
f7 <- update(f5, . ~ . + varices + ascites)

# ---------- A. predictor evidence in the development cohort only ----------
m5 <- survreg(f5, dev, dist = "lognormal"); m7 <- survreg(f7, dev, dist = "lognormal")
m6v <- survreg(update(f5, . ~ . + varices), dev, dist = "lognormal"); m6a <- survreg(update(f5, . ~ . + ascites), dev, dist = "lognormal")
lr <- function(a, b, df) { x <- 2 * (b$loglik[2] - a$loglik[2]); c(LR = x, df = df, p = pchisq(x, df, lower.tail = FALSE)) }
A$dev_add_varices_ascites <- lr(m5, m7, 2); A$dev_add_varices <- lr(m5, m6v, 1); A$dev_add_ascites <- lr(m5, m6a, 1)
A$dev_AIC <- c(five = AIC(m5), seven = AIC(m7))
# all 19 candidates (development cohort): univariable likelihood-ratio statistics
pool <- c("age","male","daa","dm","htn","smoking","ps1","lafp","alb","lbili","inr","lcr","plt","hgb","childB","size","multi","varices","ascites")
A$candidates <- pool
A$univariable_dev <- sapply(pool, function(v) { m <- survreg(as.formula(paste("Surv(time, status) ~", v)), dev, dist = "lognormal"); 2 * diff(m$loglik) })

# ---------- B. leakage checks ----------
# imputation: which variables were imputed, and are any of them used by pAFT-TACE, mHAP-III or the reconstructed systems?
A$imputed <- list(platelets = sum(is.na(r$Plt)), hemoglobin = sum(is.na(r$hgb)), dm = sum(is.na(r$DM)), daa = sum(is.na(r$DAA)),
                  htn = sum(is.na(r$HTN)), smoking = sum(is.na(r$Smoking)))
A$paft_predictors_missing <- sapply(c("AFP", "Alb", "Total Bilirubin", "Tumor size", "Tumor number", "Varices", "Ascites"), function(v) sum(is.na(r[[v]])))
# points chart: development-derived vs final (all-patient) version
pd <- read.csv("results/aft_tace/points_chart_development.csv"); pa <- read.csv("results/aft_tace/points_chart.csv")
A$points_identical_dev_vs_final <- identical(pd$points, pa$points)
A$points_differences <- if (!identical(pd$points, pa$points)) paste(pa$predictor, pa$category, pd$points, "->", pa$points)[pd$points != pa$points] else "none"
S6 <- fromJSON("results/aft_tace/summary.json"); A$group_cut_dev <- S6$group_cut_dev

# ---------- C. points chart and nomogram ----------
# recompute final points, check the time ratio per point and reproduce predicted survival
br <- list(afp = c(-Inf, 20, 200, 1000, Inf), alb = c(-Inf, 3, 3.5, 4, Inf), bili = c(-Inf, 1, 2, Inf), size = c(-Inf, 3, 5, 7, 10, Inf))
rawv <- function(x) list(afp = exp(x$lafp), alb = x$alb, bili = exp(x$lbili), size = x$size)
score <- function(tab, x) { s <- 0; rv <- rawv(x)
  for (v in names(br)) s <- s + tab$points[tab$predictor == v][as.integer(cut(rv[[v]], br[[v]], right = FALSE))]
  for (v in c("multi", "varices", "ascites")) s <- s + tab$points[tab$predictor == v][x[[v]] + 1]; s }
d$pts <- score(pa, d)
fp <- survreg(Surv(time, status) ~ pts, d, dist = "lognormal")
A$time_ratio_per_point_fitted <- unname(exp(coef(fp)[2]))           # target 0.90 by construction
ps <- read.csv("results/aft_tace/points_survival.csv")
lpp <- coef(fp)[1] + coef(fp)[2] * ps$points
rep12 <- 1 - pnorm((log(12) - lpp) / fp$scale); repmed <- exp(lpp)
A$points_survival_max_abs_diff <- c(surv12 = max(abs(rep12 - ps$surv12)), median = max(abs(repmed - ps$median)))
# direction: integer points rise with risk; nomogram points (rms) rise with the linear predictor (log survival time)
fit_all <- survreg(f7, d, dist = "lognormal"); lp_all <- predict(fit_all, type = "lp")
A$cor_points_vs_lp <- cor(d$pts, lp_all, method = "spearman")       # expected strongly negative
A$coef_signs_final <- sign(coef(fit_all)[-1])

# ---------- D. varices ----------
vx <- d$varices == 1
cmp <- function(x) c(with = median(x[vx], na.rm = TRUE), without = median(x[!vx], na.rm = TRUE), p = wilcox.test(x[vx], x[!vx])$p.value)
cmpb <- function(x) c(with = 100 * mean(x[vx], na.rm = TRUE), without = 100 * mean(x[!vx], na.rm = TRUE), p = chisq.test(table(vx, x))$p.value)
A$varices_profile <- list(platelets = cmp(r$Plt), albumin = cmp(d$alb), bilirubin = cmp(exp(d$lbili)), afp = cmp(exp(d$lafp)), size = cmp(d$size),
                          age = cmp(r$Age), childB = cmpb(d$childB), ascites = cmpb(d$ascites), multi = cmpb(d$multi), daa = cmpb(r$DAA == 1))
A$varices_prevalence <- c(dev = 100 * mean(dev$varices), val = 100 * mean(val$varices))
tr_v <- function(dd) { m <- survreg(f7, dd, dist = "lognormal"); b <- coef(m)["varices"]; se <- sqrt(vcov(m)["varices", "varices"]); exp(c(TR = b, lo = b - 1.96 * se, hi = b + 1.96 * se)) }
A$varices_TR <- list(development = tr_v(dev), validation = tr_v(val), all = tr_v(d))
# crude survival by varices
A$varices_crude_median <- summary(survfit(Surv(time, status) ~ varices, d))$table[, "median"]
A$varices_crude_logrank_p <- 1 - pchisq(survdiff(Surv(time, status) ~ varices, d)$chisq, 1)
# Cox model with a step change in the varices effect at 24 months (development cohort)
sp <- survSplit(Surv(time, status) ~ ., data = dev, cut = 24, episode = "period24")
cx <- coxph(Surv(tstart, time, status) ~ lafp + alb + lbili + size + multi + ascites + varices:strata(period24), sp)
hv <- exp(coef(cx)[grep("varices", names(coef(cx)))]); ci <- exp(confint(cx)[grep("varices", names(coef(cx))), ])
A$varices_HR_by_period <- list(first_24m = c(HR = hv[[1]], lo = ci[1, 1], hi = ci[1, 2]), after_24m = c(HR = hv[[2]], lo = ci[2, 1], hi = ci[2, 2]))

# ---------- E. recorded mHAP-III values ----------
lm3 <- lm(mhap3 ~ alb + lbili + lafp + size + multi, d)
A$mhap3_r2_vs_components <- summary(lm3)$r.squared
A$mhap3_3y_vs_1y_r2 <- summary(lm(log(-log(r[["mHAP3 (3rd year)"]] / 100)) ~ d$mhap3))$r.squared

# ---------- F. Uno's C (truncated at the horizon) as a robustness check, validation cohort ----------
fdev <- survreg(f7, dev, dist = "lognormal"); lpv <- predict(fdev, val, type = "lp")
yv <- Surv(val$time, val$status)
uno <- function(x, tau) concordance(yv ~ x, reverse = TRUE, timewt = "n/G2", ymax = tau)$concordance
A$uno_C <- list(paft_12 = uno(-lpv, 12), mhap_12 = uno(val$mhap3, 12), paft_36 = uno(-lpv, 36), mhap_36 = uno(val$mhap3, 36))

write_json(A, "results/tables/audit.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
options(width = 160); str(A, vec.len = 6)
