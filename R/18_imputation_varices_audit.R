# 18_imputation_varices_audit.R
#   A. imputation: which analyses depend on imputed values; pALBI under complete-case analysis and under outcome-free multiple imputation
#   B. varices: source coding, record completeness, correlates, adjusted and stratified time ratios, calendar stability,
#      and the development-only model validated with and without varices
source("R/utils_selection.R"); source("R/utils_metrics.R"); suppressMessages({library(jsonlite)}); set.seed(2033)
OUT <- function(f) file.path("results/leakfree", f)
r <- raw_analysis(); y <- Surv(r$time, r$status); R <- list()
raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
MO <- 30.4375; tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
rw <- raw[as.numeric(endd - tace) / MO > 0, ]; stopifnot(nrow(rw) == nrow(r))

# ---------- A. imputation ----------
R$missing <- as.list(colSums(is.na(r[POOL]))[colSums(is.na(r[POOL])) > 0])
sys_cols <- function(dd, plt) { bili <- exp(dd$lbili); lb <- log10(bili * 17.1); lp <- log10(plt)
  pal <- 2.02 * lb - 0.37 * lb^2 - 0.04 * dd$alb * 10 - 3.48 * lp + 1.01 * lp^2; factor(cut(pal, c(-Inf, -2.53, -2.09, Inf), labels = 1:3)) }
systems <- list(mHAP3 = r$mhap3, mHAP2 = factor(rw[["m HAP 2"]]), HAP = factor(rw$HAP), BCLC = factor(pmin(rw[["BCLC (2022)"]], 2)),
  MELD = 3.78 * log(pmax(exp(r$lbili), 1)) + 11.2 * log(pmax(r$inr, 1)) + 9.57 * log(pmax(exp(r$lcr), 1)) + 6.43,
  ALBI = factor(pmin(rw$ALBI, 2)), CTP = factor(rw[["Child-Pugh Class"]]))
lrt <- function(x, sub = TRUE) { f <- coxph(y[sub] ~ x[sub]); 2 * diff(f$loglik) }
cc <- !is.na(r$plt)
CC <- sapply(c(systems, list(pALBI = sys_cols(r, r$plt))), function(x) lrt(x, cc))
R$pALBI_complete_case <- list(n = sum(cc), deaths = sum(r$status[cc]), LRT = as.list(CC), rank_pALBI = unname(rank(-CC)["pALBI"]))
# outcome-free multiple imputation (20 imputations, predictors only, both cohorts) - the outcome is not in the imputation model
x <- r[POOL]; for (v in bin_vars) x[[v]] <- factor(x[[v]])
mi <- mice(x, m = 20, maxit = 20, printFlag = FALSE, seed = 77)
lr_mi <- sapply(1:20, function(k) lrt(sys_cols(r, complete(mi, k)$plt)))
R$pALBI_mi_no_outcome <- c(median = median(lr_mi), min = min(lr_mi), max = max(lr_mi))
R$pALBI_mi_rank <- as.list(table(sapply(lr_mi, function(l) 1 + sum(sapply(systems, lrt) > l))))
a <- read.csv("data/analysis.csv"); R$pALBI_original <- lrt(sys_cols(a, a$plt))
R$other_LRT_all <- as.list(sapply(systems, lrt))

# ---------- B. varices ----------
v <- r$varices == 1
R$varices_source <- list(values = as.list(table(raw$Varices, useNA = "always")), n_varices = sum(v), pct = 100 * mean(v))
R$record_completeness <- list(obesity_missing_pct = c(with = 100 * mean(is.na(rw$Obesity[v])), without = 100 * mean(is.na(rw$Obesity[!v])),
  p = chisq.test(table(v, is.na(rw$Obesity)))$p.value))
sess <- rw[["number of Tace sessions"]]
R$tace_sessions <- c(mean_with = mean(sess[v]), mean_without = mean(sess[!v]), p = wilcox.test(sess[v], sess[!v])$p.value)
lag <- as.numeric(as.Date(rw[["Date of first TACE"]]) - as.Date(rw[["Date of initial diagnosis"]])) / MO
R$diagnosis_to_tace <- list(negative_lag_n = sum(lag < 0, na.rm = TRUE), median_with = median(lag[v], na.rm = TRUE), median_without = median(lag[!v], na.rm = TRUE))
R$varices_by_year <- as.list(round(100 * tapply(v, r$year, mean), 1))
# adjusted time ratios in the development cohort (lognormal, for interpretability), imputed within development only
lf <- readRDS(OUT("leakfree_fit.rds")); devi <- lf$devi; vali <- lf$vali; fam <- lf$B$family
trv <- function(dd, vars, family = "lognormal") { m <- fit_aft(dd, vars, family)
  if (family == "gengamma") return(c(TR = unname(exp(m$coef["varices"])), lo = NA, hi = NA))
  b <- coef(m$fit)["varices"]; se <- sqrt(vcov(m$fit)["varices", "varices"]); exp(c(TR = unname(b), lo = unname(b - 1.96 * se), hi = unname(b + 1.96 * se))) }
R$varices_TR_adjusted <- list(
  base5 = trv(devi, c(FORCED, "varices")),
  plus_portal_hypertension = trv(devi, c(FORCED, "varices", "plt", "ascites", "childB")),
  plus_all_candidates = trv(devi, POOL),
  development_only_model = trv(devi, lf$B$vars, fam))
strat <- function(sub) trv(devi[sub, ], c(FORCED, "varices"))
R$varices_TR_strata <- list(size_le5 = strat(devi$size <= 5), size_gt5 = strat(devi$size > 5),
  afp_lt200 = strat(exp(devi$lafp) < 200), afp_ge200 = strat(exp(devi$lafp) >= 200),
  plt_lt100 = strat(devi$plt < 100), plt_ge100 = strat(devi$plt >= 100))
yrs_all <- impute_train(r, seed = 21)
R$varices_TR_era <- list(y2014_2018 = trv(yrs_all[r$year <= 2018, ], c(FORCED, "varices")), y2019_2020 = trv(yrs_all[r$year %in% 2019:2020, ], c(FORCED, "varices")),
  y2021_2023 = trv(yrs_all[r$year >= 2021, ], c(FORCED, "varices")))
# development-only model with and without varices, validated with the same metrics
Sp <- lf$Sp; bi <- readRDS("results/boot_idx.rds")
breslow <- function(tr, te) { et <- sort(unique(tr$time[tr$status == 1]))
  dH <- sapply(et, function(u) sum(tr$time == u & tr$status == 1) / sum(exp(tr$mhap3)[tr$time >= u])); H0 <- sapply(1:48, function(t) sum(dH[et <= t]))
  exp(-outer(exp(te$mhap3), H0)) }
Sm <- breslow(devi, vali)
wv <- function(vars) { m <- fit_aft(devi, vars, fam); S <- m$S(vali); c(C12 = cindex(S, vali, 12),
  d12 = boot_mean(brier_contrib(S, vali, 12)[, 1] - brier_contrib(Sp, vali, 12)[, 1], bi),
  d36 = boot_mean(brier_contrib(S, vali, 36)[, 1] - brier_contrib(Sp, vali, 36)[, 1], bi),
  dIBS_local = boot_mean(ibs_contrib(S, vali) - ibs_contrib(Sm, vali), bi), OE12 = oe_ratio(S, vali, 12)) }
R$with_without_varices <- list(with = wv(lf$B$vars), without = wv(setdiff(lf$B$vars, "varices")))
write_json(R, OUT("imputation_varices_audit.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
str(R)
