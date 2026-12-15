# 30_data_eda.R : exploratory analysis. Time origin = date of first TACE; development cohort = first TACE before 2021,
# temporal validation cohort = 2021 onwards (validation outcomes are never used below).
# Writes data/_imputed_main.rds (patient-level; never distributed) and results/main/eda.json + figures.
suppressMessages({library(jsonlite)}); source("R/utils_models.R")
dir.create("results/main/fig", recursive = TRUE, showWarnings = FALSE)
d <- raw_analysis()
raw <- as.data.frame(readxl::read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
raw <- raw[as.numeric(as.Date(ifelse(raw$dead == 1, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01") -
            as.Date(raw[["Date of first TACE"]])) > 0, ]
stopifnot(nrow(raw) == nrow(d)); d$sessions <- suppressWarnings(as.numeric(raw[["number of Tace sessions"]]))
dev_raw <- d[d$period == "dev", ]; val_raw <- d[d$period == "val", ]

# ---- imputation: development with outcome; validation one patient at a time from development rows only ----
if (!file.exists("data/_imputed_main.rds")) {
  dev <- impute_train(dev_raw); val <- impute_test(dev_raw, val_raw)
  saveRDS(list(dev = add_raw(dev), val = add_raw(val)), "data/_imputed_main.rds") }
I <- readRDS("data/_imputed_main.rds"); dev <- I$dev

E <- list()
desc <- function(x) list(n = nrow(x), deaths = sum(x$status), censored_pct = 100 * mean(x$status == 0))
E$cohort <- list(all = desc(d), dev = desc(dev_raw), val = desc(val_raw))
E$missing <- as.list(colSums(is.na(d[CANDS])))
# follow-up by reverse Kaplan-Meier
rk <- function(x) { f <- survfit(Surv(time, 1 - status) ~ 1, x); unname(summary(f)$table["median"]) }
km <- function(x) { f <- survfit(Surv(time, status) ~ 1, x, conf.type = "log-log"); s <- summary(f)$table
  c(median = unname(s["median"]), lo = unname(s["0.95LCL"]), hi = unname(s["0.95UCL"]),
    S12 = summary(f, times = 12)$surv, S24 = summary(f, times = 24)$surv, S36 = summary(f, times = 36)$surv) }
E$followup_median <- list(dev = rk(dev_raw), val = rk(val_raw)); E$km <- list(dev = km(dev_raw), val = km(val_raw))
# survival percentiles and SIQR in development
fq <- quantile(survfit(Surv(time, status) ~ 1, dev_raw), probs = c(.25, .5, .75))
E$percentiles_dev <- list(q = unname(fq$quantile), siqr = unname(diff(fq$quantile[c(1, 3)]) / 2))
# TACE sessions (descriptive answer to "how many sessions are needed")
s <- d$sessions; E$sessions <- list(n_known = sum(!is.na(s)), mean = mean(s, na.rm = TRUE), median = median(s, na.rm = TRUE),
  pct_one = 100 * mean(s == 1, na.rm = TRUE), pct_ge3 = 100 * mean(s >= 3, na.rm = TRUE), max = max(s, na.rm = TRUE))

# ---- hazard shape: life-table hazard in 3-month intervals and Nelson-Aalen ----
lt_haz <- function(x, w = 3, upto = 48) { br <- seq(0, upto, w); sapply(seq_len(length(br) - 1), function(j) {
  at <- x$time > br[j]; dj <- sum(x$time > br[j] & x$time <= br[j + 1] & x$status == 1); cj <- sum(x$time > br[j] & x$time <= br[j + 1] & x$status == 0)
  nj <- sum(at) - cj / 2; dj / (w * (nj - dj / 2)) }) }
E$lifetable_hazard_dev <- lt_haz(dev_raw)

# ---- distributional plots for the development cohort: straightness of three transformations vs log t ----
f0 <- survfit(Surv(time, status) ~ 1, dev_raw); keep <- f0$surv > 0 & f0$surv < 1 & f0$n.event > 0
lt <- log(f0$time[keep]); S <- f0$surv[keep]
tr <- list(weibull = log(-log(S)), loglogistic = log(S / (1 - S)), lognormal = qnorm(1 - S))
E$dist_plot_R2 <- sapply(tr, function(y) summary(lm(y ~ lt))$r.squared)
E$weibull_plot_slope <- unname(coef(lm(tr$weibull ~ lt))[2])

# ---- univariable comparisons in development, complete cases ----
lr <- function(g, rho = 0) { x <- dev_raw[!is.na(g), ]; g <- g[!is.na(g)]; s <- survdiff(Surv(x$time, x$status) ~ g, rho = rho)
  1 - pchisq(s$chisq, length(s$n) - 1) }
trend <- function(g) { x <- dev_raw[!is.na(g), ]; g <- g[!is.na(g)]; s <- survdiff(Surv(x$time, x$status) ~ g); w <- seq_along(s$n)
  U <- sum(w * (s$obs - s$exp)); V <- as.numeric(t(w) %*% s$var %*% w); c(stat = U^2 / V, p = 1 - pchisq(U^2 / V, 1)) }
UNI <- list()
for (v in BIN) { g <- dev_raw[[v]]; x <- dev_raw[!is.na(g), ]; gg <- g[!is.na(g)]
  f <- survfit(Surv(x$time, x$status) ~ gg); md <- summary(f)$table[, "median"]
  ss <- summary(f, times = c(6, 12, 24, 36), extend = TRUE); dif <- tapply(ss$surv, ss$strata, identity)
  cross <- any(sign(dif[[1]] - dif[[2]]) != sign(dif[[1]][2] - dif[[2]][2]))
  UNI[[v]] <- list(type = "binary", n1 = sum(gg == 1), med0 = unname(md[1]), med1 = unname(md[2]), p_logrank = lr(g), p_petopeto = lr(g, 1), crossing = cross) }
for (v in names(BASEFORM)) { x <- dev_raw[[BASEFORM[v]]]; q <- cut(x, unique(quantile(x, 0:4 / 4, na.rm = TRUE)), include.lowest = TRUE, labels = FALSE)
  tt <- trend(q); UNI[[v]] <- list(type = "quartiles", p_logrank = lr(q), p_trend = unname(tt["p"]), trend_stat = unname(tt["stat"])) }
E$univariable <- UNI
# independent censoring check: censoring is administrative; compare censoring time with calendar period
cz <- dev_raw[dev_raw$status == 0, ]; E$censoring <- list(n = nrow(cz), median_time = median(cz$time), years = as.list(table(cz$year)))
write_json(E, "results/main/eda.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)

# ---- figures ----
pdf("results/main/fig/eda.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2, 1), cex = .85)
fa <- survfit(Surv(time, status) ~ period, d)
plot(fa, col = c("#1f4e79", "#c0504d"), lwd = 2, xlab = "Months since first TACE", ylab = "Overall survival", xlim = c(0, 60), conf.int = FALSE, mark.time = TRUE, cex = .5)
legend("topright", c("Development (2014-2020)", "Validation (2021-2023)"), col = c("#1f4e79", "#c0504d"), lwd = 2, bty = "n", cex = .9); title("(a) Kaplan-Meier", adj = 0, cex.main = 1)
mid <- seq(1.5, 46.5, 3); plot(mid, E$lifetable_hazard_dev, type = "s", lwd = 2, col = "#1f4e79", xlab = "Months since first TACE", ylab = "Deaths per patient-month", ylim = c(0, max(E$lifetable_hazard_dev) * 1.15))
title("(b) Life-table hazard, development", adj = 0, cex.main = 1)
cols <- c("#1f4e79", "#c0504d", "#4f8a3c"); yy <- lapply(tr, function(y) (y - mean(y)) / sd(y))
plot(lt, yy$weibull, type = "n", ylim = range(unlist(yy)), xlab = "log time (months)", ylab = "Standardized transform of KM")
for (k in 1:3) { points(lt, yy[[k]], col = cols[k], pch = 16, cex = .35); abline(lm(yy[[k]] ~ lt), col = cols[k], lty = 2) }
legend("topleft", sprintf("%s (R2 = %.3f)", c("log(-log S): Weibull", "log[S/(1-S)]: log-logistic", "probit(1-S): lognormal"), E$dist_plot_R2), col = cols, pch = 16, bty = "n", cex = .8)
title("(c) Distribution checks", adj = 0, cex.main = 1); dev.off()
cat("EDA done\n"); print(E$km); print(E$dist_plot_R2); print(unlist(E$sessions))
