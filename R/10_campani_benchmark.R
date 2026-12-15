# 10_campani_benchmark.R : head-to-head with Campani et al. (Liver Cancer 2021;10:126-136, ITA.LI.CA)
#   A. replication of their benchmark (likelihood-ratio chi-square and AIC of each system in a Cox model)
#      with the 8 systems that can be rebuilt here, plus Harrell's C and a proportional-hazards test for each
#   B. external calibration of the PUBLISHED mHAP-III absolute predictions (1- and 3-year survival)
#   C. the additions to mHAP-III proposed by Campani et al. (age, radiologic response)
#   D. the same benchmark in the temporal validation cohort, with AFT-TACE added
#   E. rolling internal-external temporal validation of AFT-TACE vs mHAP-III (four calendar-year windows)
suppressMessages({library(readxl); library(survival); library(jsonlite)}); source("R/utils_metrics.R"); set.seed(2029)
dir.create("results/campani", showWarnings = FALSE); OUT <- function(f) file.path("results/campani", f)
d <- read.csv("data/analysis.csv")
# ---- rebuild the score columns from the workbook (same filter and row order as 01_prepare_data.R) ----
raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
MO <- 30.4375; tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
keep <- as.numeric(endd - tace) / MO > 0; r <- raw[keep, ]
stopifnot(nrow(r) == nrow(d), max(abs(as.numeric(endd - tace)[keep] / MO - d$time)) < 1e-9)
d$year <- as.integer(format(tace[keep], "%Y"))
d$CTP <- factor(r[["Child-Pugh Class"]]); d$BCLC <- factor(pmin(r[["BCLC (2022)"]], 2))          # BCLC C (n=3) merged with B
d$ALBI <- factor(pmin(r$ALBI, 2)); d$HAP <- factor(r$HAP); d$mHAP2 <- factor(r[["m HAP 2"]])      # ALBI grade 3 (n=11) merged with 2
bili <- exp(d$lbili); inr <- d$inr; cr <- exp(d$lcr)
d$MELD <- 3.78 * log(pmax(bili, 1)) + 11.2 * log(pmax(inr, 1)) + 9.57 * log(pmax(cr, 1)) + 6.43
lb <- log10(bili * 17.1); lp <- log10(d$plt)                                                    # pALBI (Roayaie et al. 2015)
pal <- 2.02 * lb - 0.37 * lb^2 - 0.04 * d$alb * 10 - 3.48 * lp + 1.01 * lp^2
d$pALBI <- factor(cut(pal, c(-Inf, -2.53, -2.09, Inf), labels = 1:3))
d$mHAP3 <- d$mhap3                                                                               # published linear predictor
d$age_raw <- r$Age; d$response <- factor(r[["mRECIST after first TACE"]], 1:4, c("CR", "PR", "SD", "PD"))
d$m3_1y <- r[["mHAP3 (1st year)"]] / 100; d$m3_3y <- r[["mHAP3 (3rd year)"]] / 100; d$m3_5y <- r[["mHAP3 (5th year)"]] / 100
systems <- c("mHAP3", "mHAP2", "HAP", "BCLC", "MELD", "pALBI", "ALBI", "CTP")
labels <- c(mHAP3 = "mHAP-III", mHAP2 = "mHAP-II", HAP = "HAP", BCLC = "BCLC", MELD = "MELD", pALBI = "pALBI", ALBI = "ALBI", CTP = "Child-Pugh", AFT = "AFT-TACE")
campani <- c(mHAP3 = 41.72, mHAP2 = 22.15, HAP = 20.57, BCLC = 18.72, MELD = 5.52, pALBI = 4.42, ALBI = 1.95, CTP = 1.39)   # their Table 5, LRT chi-square
campani_aic <- c(mHAP3 = 4625.49, mHAP2 = 4649.06, HAP = 4650.64, BCLC = 4652.49, MELD = 4661.69, pALBI = 4664.79, ALBI = 4667.26, CTP = 1.39 * 0 + 4667.82)

bench <- function(dd, sys, extra = NULL) {
  y <- Surv(dd$time, dd$status)
  rows <- lapply(c(sys, names(extra)), function(s) {
    x <- if (s %in% names(extra)) extra[[s]] else dd[[s]]
    f <- coxph(y ~ x); k <- length(coef(f)); lrt <- 2 * diff(f$loglik)
    lpv <- predict(f, type = "lp")
    data.frame(system = s, df = k, LRT = lrt, p = pchisq(lrt, k, lower.tail = FALSE), AIC = -2 * f$loglik[2] + 2 * k,
               C = concordancefit(y, lpv, reverse = TRUE)$concordance, PH_p = cox.zph(f)$table["GLOBAL", 3]) })
  out <- do.call(rbind, rows); out[order(-out$LRT), ] }

# ============ A. replication in the full cohort =============================
# AFT-TACE enters with an out-of-fold linear predictor (10-fold cross-validation over all 1,006 patients)
f7 <- Surv(time, status) ~ lafp + alb + lbili + size + multi + varices + ascites
fold10 <- sample(rep(1:10, length.out = nrow(d))); lp_cv <- numeric(nrow(d))
for (k in 1:10) { m <- survreg(f7, d[fold10 != k, ], dist = "lognormal"); lp_cv[fold10 == k] <- predict(m, d[fold10 == k, ], type = "lp") }
A <- bench(d, systems, list(AFT = -lp_cv))
A$campani_LRT <- campani[A$system]; A$rank_here <- rank(-A$LRT); A$rank_campani <- NA
A$rank_campani[A$system %in% names(campani)] <- rank(-campani[A$system[A$system %in% names(campani)]])
sub8 <- A[A$system %in% names(campani), ]
R <- list(spearman_rank = cor(sub8$LRT, sub8$campani_LRT, method = "spearman"), n = nrow(d), deaths = sum(d$status))
write.csv(A, OUT("benchmark_full_cohort.csv"), row.names = FALSE)

# ============ B. calibration of the published mHAP-III predictions ===========
km <- function(dd, t) summary(survfit(Surv(time, status) ~ 1, dd), times = t, extend = TRUE)$surv
calB <- do.call(rbind, lapply(list(c(12, "m3_1y"), c(36, "m3_3y"), c(60, "m3_5y")), function(z) { t <- as.numeric(z[1]); p <- d[[z[2]]]
  g <- cut(p, unique(quantile(p, 0:5 / 5)), include.lowest = TRUE)
  grp <- do.call(rbind, lapply(split(seq_len(nrow(d)), g), function(i) { k <- summary(survfit(Surv(time, status) ~ 1, d[i, ]), times = t, extend = TRUE)
    data.frame(months = t, pred = mean(p[i]), obs = k$surv, lo = k$lower, hi = k$upper) }))
  grp$overall_pred <- mean(p); grp$overall_obs <- km(d, t); grp }))
write.csv(calB, OUT("published_mhap3_calibration.csv"), row.names = FALSE)
R$published_mhap3 <- lapply(split(calB, calB$months), function(x) c(pred = x$overall_pred[1], obs = x$overall_obs[1]))
pdf("results/figures/published_mhap3_calibration.pdf", 7.2, 2.6); par(mfrow = c(1, 3), mar = c(3.8, 3.8, 1.8, 0.6), las = 1, bty = "l", mgp = c(2.4, 0.7, 0))
for (t in c(12, 36, 60)) { x <- calB[calB$months == t, ]
  plot(0:1, 0:1, type = "n", xlab = "mHAP-III predicted survival (published)", ylab = "Observed survival (KM)", main = sprintf("%d year%s", t / 12, ifelse(t == 12, "", "s"))); abline(0, 1, lty = 3)
  segments(x$pred, x$lo, x$pred, x$hi, col = "#7a7a7a"); points(x$pred, x$obs, pch = 19, col = "#7a7a7a"); lines(x$pred, x$obs, col = "#7a7a7a") }
dev.off()

# ============ C. additions proposed by Campani et al. =======================
y <- Surv(d$time, d$status)
f0 <- coxph(y ~ mHAP3, d); fa <- coxph(y ~ mHAP3 + age_raw, d)
R$add_age <- c(LRT = 2 * (fa$loglik[2] - f0$loglik[2]), p = pchisq(2 * (fa$loglik[2] - f0$loglik[2]), 1, lower.tail = FALSE), HR_per_year = unname(exp(coef(fa)["age_raw"])))
# radiologic response after the first TACE: landmark at 3 months (patients alive and under follow-up at 3 months)
L <- d[d$time > 3, ]; L$t <- L$time - 3; yl <- Surv(L$t, L$status)
g0 <- coxph(yl ~ mHAP3, L); g1 <- coxph(yl ~ mHAP3 + response, L)
lr <- 2 * (g1$loglik[2] - g0$loglik[2])
R$add_response <- list(n = nrow(L), LRT = lr, p = pchisq(lr, 3, lower.tail = FALSE), HR = as.list(exp(coef(g1)[-1])),
                       HR_lo = as.list(exp(confint(g1)[-1, 1])), HR_hi = as.list(exp(confint(g1)[-1, 2])))
# the same additions on top of AFT-TACE (lognormal; likelihood-ratio tests)
a0 <- survreg(f7, d, dist = "lognormal"); a1 <- update(a0, . ~ . + age_raw)
R$add_age_to_aft <- c(LRT = 2 * (a1$loglik[2] - a0$loglik[2]), p = pchisq(2 * (a1$loglik[2] - a0$loglik[2]), 1, lower.tail = FALSE))
b0 <- survreg(Surv(t, status) ~ lafp + alb + lbili + size + multi + varices + ascites, L, dist = "lognormal"); b1 <- update(b0, . ~ . + response)
R$add_response_to_aft <- c(LRT = 2 * (b1$loglik[2] - b0$loglik[2]), p = pchisq(2 * (b1$loglik[2] - b0$loglik[2]), 3, lower.tail = FALSE))

# ============ D. benchmark in the temporal validation cohort, with AFT-TACE ==
dev <- d[d$period == "dev", ]; val <- d[d$period == "val", ]
fit_dev <- survreg(f7, dev, dist = "lognormal")
D <- bench(val, systems, list(AFT = -predict(fit_dev, val, type = "lp")))
write.csv(D, OUT("benchmark_validation_cohort.csv"), row.names = FALSE)

# ============ E. rolling internal-external temporal validation ==============
# window w: develop on patients first treated before year w, validate on patients treated in year w (2022 window: 2022-2023)
lnS <- function(lp, s, t = 1:48) 1 - pnorm(outer(-lp, log(t), "+") / s)
breslow <- function(tr, te) { et <- sort(unique(tr$time[tr$status == 1]))
  dH <- sapply(et, function(u) sum(tr$time == u & tr$status == 1) / sum(exp(tr$mhap3)[tr$time >= u])); H0 <- sapply(1:48, function(t) sum(dH[et <= t]))
  exp(-outer(exp(te$mhap3), H0)) }
W <- do.call(rbind, lapply(2019:2022, function(w) {
  tr <- d[d$year < w, ]; te <- if (w == 2022) d[d$year >= w, ] else d[d$year == w, ]
  m <- survreg(f7, tr, dist = "lognormal"); Sa <- lnS(predict(m, te, type = "lp"), m$scale); Sm <- breslow(tr, te)
  ma <- survreg(Surv(time, status) ~ mhap3, tr, dist = "lognormal"); Sr <- lnS(predict(ma, te, type = "lp"), ma$scale)
  ia <- ibs_contrib(Sa, te, 3:24); im <- ibs_contrib(Sm, te, 3:24); ir <- ibs_contrib(Sr, te, 3:24)
  bi <- replicate(1000, sample(nrow(te), replace = TRUE))
  db <- apply(bi, 2, function(i) mean(ia[i] - im[i])); dr <- apply(bi, 2, function(i) mean(ia[i] - ir[i]))
  dc <- apply(bi[, 1:300], 2, function(i) cindex(Sa[i, ], te[i, ], 12) - cindex(Sm[i, ], te[i, ], 12))
  data.frame(window = if (w == 2022) "2022-2023" else as.character(w), n_dev = nrow(tr), n_val = nrow(te), deaths_val = sum(te$status),
    IBS_aft = mean(ia), IBS_mhap = mean(im), dIBS = mean(ia - im), se_dIBS = sd(db), dIBS_vs_recal = mean(ia - ir), se_vs_recal = sd(dr),
    C_aft = cindex(Sa, te, 12), C_mhap = cindex(Sm, te, 12), dC = cindex(Sa, te, 12) - cindex(Sm, te, 12), se_dC = sd(dc),
    OE12_aft = oe_ratio(Sa, te, 12), OE12_mhap = oe_ratio(Sm, te, 12)) }))
dl <- function(est, se) { w <- 1 / se^2; fe <- sum(w * est) / sum(w); Q <- sum(w * (est - fe)^2); k <- length(est)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))); wr <- 1 / (se^2 + tau2); re <- sum(wr * est) / sum(wr); s <- sqrt(1 / sum(wr))
  c(est = re, lo = re - 1.96 * s, hi = re + 1.96 * s, p = 2 * pnorm(-abs(re / s)), tau2 = tau2, I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0) }
R$rolling_pooled_dIBS <- dl(W$dIBS, W$se_dIBS); R$rolling_pooled_vs_recal <- dl(W$dIBS_vs_recal, W$se_vs_recal); R$rolling_pooled_dC <- dl(W$dC, W$se_dC)
R$rolling_rel_IBS <- 100 * R$rolling_pooled_dIBS[["est"]] / mean(W$IBS_mhap)
write.csv(W, OUT("rolling_validation.csv"), row.names = FALSE)
pdf("results/figures/rolling_validation.pdf", 3.8, 2.8); par(mar = c(3.8, 6.2, 0.6, 0.8), las = 1, bty = "l", mgp = c(2.4, 0.7, 0))
k <- nrow(W); pe <- R$rolling_pooled_dIBS; yy <- c(k:1 + 1, 0.6)
est <- c(W$dIBS, pe["est"]) * 1000; lo <- c(W$dIBS - 1.96 * W$se_dIBS, pe["lo"]) * 1000; hi <- c(W$dIBS + 1.96 * W$se_dIBS, pe["hi"]) * 1000
plot(est, yy, xlim = range(c(lo, hi, 0)), ylim = c(0.2, k + 1.6), yaxt = "n", pch = c(rep(15, k), 18), cex = c(rep(1.1, k), 1.8),
     col = c(rep("#e0573a", k), "black"), xlab = "IBS difference x 1000 (AFT-TACE minus mHAP-III)", ylab = "", cex.lab = 0.8)
for (j in seq_along(yy)) segments(lo[j], yy[j], hi[j], yy[j], col = if (j <= k) "#e0573a" else "black", lwd = 1.5); abline(v = 0, lty = 2)
axis(2, yy, c(sprintf("%s (n=%d)", W$window, W$n_val), "Pooled"), tick = FALSE, cex.axis = 0.75)
dev.off()

write_json(R, OUT("summary.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
options(width = 200); print(A, digits = 3); cat("Spearman vs Campani:", R$spearman_rank, "\n"); print(D, digits = 3)
print(aggregate(cbind(pred = overall_pred, obs = overall_obs) ~ months, calB, mean))
str(R[c("add_age", "add_response", "add_age_to_aft", "add_response_to_aft")]); print(W, digits = 3)
print(R$rolling_pooled_dIBS); print(R$rolling_pooled_vs_recal); print(R$rolling_pooled_dC); cat("rel IBS", R$rolling_rel_IBS, "\n")

# ============ B2. published mHAP-III absolute predictions vs AFT-TACE in the validation cohort ==========
# the published model gives survival only at 1, 3 and 5 years; Brier scores at 12 and 36 months (5 years: too little follow-up)
fit_dev <- survreg(f7, dev, dist = "lognormal"); Sa <- lnS(predict(fit_dev, val, type = "lp"), fit_dev$scale)
Sm <- breslow(dev, val); Sp <- matrix(NA, nrow(val), 48); Sp[, 12] <- val$m3_1y; Sp[, 36] <- val$m3_3y
bi <- readRDS("results/boot_idx.rds")
PUB <- do.call(rbind, lapply(c(12, 36), function(t) {
  ba <- brier_contrib(Sa, val, t)[, 1]; bp <- brier_contrib(Sp, val, t)[, 1]; bm <- brier_contrib(Sm, val, t)[, 1]
  x <- boot_mean(ba - bp, bi)
  data.frame(months = t, obs = 1 - km_risk(val, t), pred_published = mean(Sp[, t]), pred_recal = mean(Sm[, t]), pred_aft = mean(Sa[, t]),
             OE_published = km_risk(val, t) / mean(1 - Sp[, t]), OE_aft = km_risk(val, t) / mean(1 - Sa[, t]),
             Brier_published = mean(bp), Brier_recal = mean(bm), Brier_aft = mean(ba), dBrier_aft_vs_published = x[1], lo = x[2], hi = x[3], p = x[4]) }))
write.csv(PUB, OUT("published_mhap3_vs_aft_validation.csv"), row.names = FALSE); print(PUB, digits = 3)
R$published_vs_aft <- PUB
# same comparison inside each rolling window (12 and 36 months)
WP <- do.call(rbind, lapply(2019:2022, function(w) { tr <- d[d$year < w, ]; te <- if (w == 2022) d[d$year >= w, ] else d[d$year == w, ]
  m <- survreg(f7, tr, dist = "lognormal"); S1 <- lnS(predict(m, te, type = "lp"), m$scale); P1 <- matrix(NA, nrow(te), 48); P1[, 12] <- te$m3_1y; P1[, 36] <- te$m3_3y
  do.call(rbind, lapply(c(12, 36), function(t) { if (sum(te$time >= t) < 25) return(NULL); v <- brier_contrib(S1, te, t)[, 1] - brier_contrib(P1, te, t)[, 1]
    b <- replicate(1000, mean(sample(v, replace = TRUE))); data.frame(window = w, months = t, d = mean(v), se = sd(b)) })) }))
R$rolling_vs_published_12 <- dl(WP$d[WP$months == 12], WP$se[WP$months == 12]); R$rolling_vs_published_36 <- dl(WP$d[WP$months == 36], WP$se[WP$months == 36])
write.csv(WP, OUT("rolling_vs_published.csv"), row.names = FALSE); print(WP, digits = 3); print(R$rolling_vs_published_12); print(R$rolling_vs_published_36)

# ============ F. radiologic response: does it add predictive value in temporal validation? (3-month landmark) ====
Ld <- dev[dev$time > 3, ]; Lv <- val[val$time > 3, ]; Ld$time <- Ld$time - 3; Lv$time <- Lv$time - 3
Ld$response <- d$response[match(Ld$id, d$id)]; Lv$response <- d$response[match(Lv$id, d$id)]
m0 <- survreg(f7, Ld, dist = "lognormal"); m1 <- update(m0, . ~ . + response)
S0 <- lnS(predict(m0, Lv, type = "lp"), m0$scale); S1 <- lnS(predict(m1, Lv, type = "lp"), m1$scale)
v <- ibs_contrib(S1, Lv) - ibs_contrib(S0, Lv); b <- replicate(1000, mean(sample(v, replace = TRUE)))
R$landmark_response_val <- c(n = nrow(Lv), C0 = cindex(S0, Lv), C1 = cindex(S1, Lv), IBS0 = mean(ibs_contrib(S0, Lv)), IBS1 = mean(ibs_contrib(S1, Lv)),
                             dIBS = mean(v), lo = unname(quantile(b, .025)), hi = unname(quantile(b, .975)))
R$landmark_response_dev_HR <- exp(-coef(m1)[grep("response", names(coef(m1)))] / m1$scale)   # approximate hazard-scale direction
print(R$landmark_response_val)
R$response_table <- as.list(table(d$response))
write_json(R, OUT("summary.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)

# ============ G. primary comparison table (validation cohort): published mHAP-III as the reference =========
P <- readRDS("results/preds.rds")$P
Sr <- P$REF_mHAP3_aft_lognormal$val; Sc <- P$REF_cox_S7$val
models <- list(`mHAP-III, published predictions` = Sp, `mHAP-III, Cox baseline re-estimated` = Sm, `mHAP-III, AFT-recalibrated` = Sr,
               `Cox, same 7 predictors` = Sc, `AFT-TACE` = Sa)
yv <- Surv(val$time, val$status); lpv <- list(-log(-log(val$m3_1y)), -log(-log(val$m3_1y)), -log(-log(val$m3_1y)), log(-log(Sc[, 24])) * -1, predict(fit_dev, val, type = "lp"))
slope_t <- function(S, t) { x <- log(-log(pmin(pmax(S[, t], 1e-6), 1 - 1e-6))); f <- coxph(Surv(pmin(val$time, t), ifelse(val$time > t, 0, val$status)) ~ x); unname(coef(f)) }
G <- do.call(rbind, lapply(seq_along(models), function(j) { S <- models[[j]]; f <- coxph(yv ~ I(-lpv[[j]]))
  b12 <- brier_contrib(S, val, 12)[, 1]; b36 <- brier_contrib(S, val, 36)[, 1]
  r12 <- boot_mean(b12 - brier_contrib(Sp, val, 12)[, 1], bi); r36 <- boot_mean(b36 - brier_contrib(Sp, val, 36)[, 1], bi)
  data.frame(model = names(models)[j], LRT = 2 * diff(f$loglik), AIC = -2 * f$loglik[2] + 2, C12 = cindex(S, val, 12),
    Brier12 = mean(b12), d12 = r12[1], d12_lo = r12[2], d12_hi = r12[3], p12 = r12[4],
    Brier36 = mean(b36), d36 = r36[1], d36_lo = r36[2], d36_hi = r36[3], p36 = r36[4],
    OE12 = oe_ratio(S, val, 12), OE36 = oe_ratio(S, val, 36), slope12 = slope_t(S, 12), slope36 = slope_t(S, 36), row.names = NULL) }))
write.csv(G, OUT("primary_comparison.csv"), row.names = FALSE); print(G, digits = 3)
# calibration (fifths) and decision curves at 12 and 36 months: published mHAP-III vs AFT-TACE
cal5 <- function(S, t) { r <- 1 - S[, t]; g <- cut(r, unique(quantile(r, 0:5 / 5)), include.lowest = TRUE)
  do.call(rbind, lapply(split(seq_along(r), g), function(i) { k <- summary(survfit(Surv(time, status) ~ 1, val[i, ]), times = t, extend = TRUE)
    c(pred = mean(r[i]), obs = 1 - k$surv, lo = 1 - k$upper, hi = 1 - k$lower) })) }
nb <- function(risk, pt, t) { tr <- risk >= pt; if (!any(tr)) return(0); F <- km_risk(val[tr, ], t); mean(tr) * (F - (1 - F) * pt / (1 - pt)) }
cl <- c("#7a7a7a", "#e0573a")
pdf("results/figures/published_vs_aft.pdf", 7.2, 5.0); par(mfrow = c(2, 2), mar = c(3.8, 3.8, 1.8, 0.6), las = 1, bty = "l", mgp = c(2.4, 0.7, 0))
for (t in c(12, 36)) { plot(0:1, 0:1, type = "n", xlab = "Predicted risk of death", ylab = "Observed risk (KM)", main = sprintf("Calibration, %d months", t)); abline(0, 1, lty = 3)
  for (j in 1:2) { cp <- cal5(list(Sp, Sa)[[j]], t); o <- c(-0.007, 0.007)[j]
    segments(cp[, "pred"] + o, cp[, "lo"], cp[, "pred"] + o, cp[, "hi"], col = cl[j]); points(cp[, "pred"] + o, cp[, "obs"], pch = 19, col = cl[j]); lines(cp[, "pred"] + o, cp[, "obs"], col = cl[j]) }
  if (t == 12) legend("topleft", c("mHAP-III (published)", "AFT-TACE"), col = cl, pch = 19, bty = "n", cex = 0.8) }
for (t in c(12, 36)) { pts <- if (t == 12) seq(0.05, 0.5, 0.01) else seq(0.3, 0.9, 0.01)
  na <- sapply(pts, function(p) nb(rep(1, nrow(val)), p, t)); n1 <- sapply(pts, function(p) nb(1 - Sp[, t], p, t)); n2 <- sapply(pts, function(p) nb(1 - Sa[, t], p, t))
  plot(pts, na, type = "l", lty = 2, col = "grey40", ylim = c(-0.02, max(c(n1, n2)) + 0.02), xlab = sprintf("Threshold %d-month risk of death", t), ylab = "Net benefit", main = sprintf("Decision curve, %d months", t))
  abline(h = 0, col = "grey70"); lines(pts, n1, col = cl[1], lwd = 2); lines(pts, n2, col = cl[2], lwd = 2)
  R[[paste0("nb_diff_", t)]] <- c(mean = mean(n2 - n1), max_abs = max(abs(n2 - n1))) }
dev.off()
write_json(R, OUT("summary.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)

# ============ H. cohort characteristics for the comparison with ITA.LI.CA ===================================
pc <- function(x) 100 * mean(x, na.rm = TRUE)
R$cohort <- list(n = nrow(d), age = median(d$age_raw), male = pc(d$male == 1), HCV = pc(r$HCV == 1), HBV = pc(r$HBV == 1), alcohol = pc(r$Alcohol == 1),
  bili = median(exp(d$lbili)), alb = median(d$alb), plt = median(r$Plt, na.rm = TRUE), afp = median(exp(d$lafp)), size_mm = 10 * median(d$size),
  single = pc(d$multi == 0), ps0 = pc(r$PS == 0), ps1 = pc(r$PS == 1), ps2 = pc(r$PS >= 2), ctpA = pc(d$CTP == 1), meld = median(d$MELD),
  pvt = pc(r[["PV invasion"]] == 1), ehs = pc(r$Spread == 1), one_tace = pc(r[["number of Tace sessions"]] == 1),
  median_os = unname(summary(survfit(Surv(time, status) ~ 1, d))$table["median"]),
  bclc0A = pc(r[["BCLC (2022)"]] <= 1), bclcB = pc(r[["BCLC (2022)"]] == 2), bclcC = pc(r[["BCLC (2022)"]] == 3))
write_json(R, OUT("summary.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
str(R$cohort)
