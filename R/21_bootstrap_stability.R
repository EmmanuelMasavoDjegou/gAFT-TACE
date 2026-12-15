# 21_bootstrap_stability.R : the whole model-building procedure repeated in 100 bootstrap samples of the development cohort
#   - selection stability: how often each candidate and each distribution is chosen (Heinze et al. 2018)
#   - stability of individual time ratios (creatinine, hypertension, albumin) when they are selected
#   - optimism of the procedure (Harrell): apparent minus test performance for the C-index and the calibration slope;
#     the optimism-corrected slope is a heuristic shrinkage factor for the frozen model
source("R/utils_selection.R"); source("R/utils_metrics.R"); suppressMessages({library(jsonlite); library(parallel)})
OUT <- function(f) file.path("results/leakfree", f)
r <- raw_analysis(); dev_raw <- r[r$period == "dev", ]; lf <- readRDS(OUT("leakfree_fit.rds")); devi <- lf$devi
slope_c <- function(m, dd) { lp <- m$lp(dd); d2 <- dd; d2$lpb <- lp; s <- fit_aft(d2, "lpb", m$family); c(slope = unname(s$coef["lpb"]), C = cindex(m$S(dd), dd, 12)) }
B <- 100
res <- mclapply(1:B, function(b) { set.seed(7000 + b); i <- sample(nrow(dev_raw), replace = TRUE)
  tryCatch({ bs <- impute_train(dev_raw[i, ], seed = 7000 + b); bm <- build_model(bs)
    app <- slope_c(bm$model, bs); tst <- slope_c(bm$model, devi)
    list(family = bm$family, vars = bm$vars, tr = exp(bm$model$coef[-1]), app = app, tst = tst) }, error = function(e) NULL) }, mc.cores = 2)
res <- Filter(Negate(is.null), res); nb <- length(res)
R <- list(B = nb)
R$family_freq <- as.list(table(sapply(res, `[[`, "family")) / nb)
inc <- sapply(CAND, function(v) mean(sapply(res, function(z) v %in% z$vars))); R$inclusion_freq <- as.list(sort(inc, decreasing = TRUE))
models <- table(sapply(res, function(z) paste(sort(setdiff(z$vars, FORCED)), collapse = "+"))); R$n_distinct_models <- length(models)
R$most_frequent_model <- list(vars = names(which.max(models)), freq = max(models) / nb)
R$selected_model_freq <- unname(models[paste(sort(setdiff(lf$B$vars, FORCED)), collapse = "+")] / nb)
trq <- function(v, k = 1) { x <- unlist(lapply(res, function(z) if (v %in% names(z$tr)) z$tr[[v]]^k)); c(n = length(x), q = unname(quantile(x, c(.025, .5, .975)))) }
R$tr_when_selected <- list(lcr_per_doubling = trq("lcr", log(2)), htn = trq("htn"), alb = trq("alb"), hgb = trq("hgb"), smoking = trq("smoking"), varices = trq("varices"))
app <- t(sapply(res, `[[`, "app")); tst <- t(sapply(res, `[[`, "tst"))
R$optimism <- list(C = mean(app[, "C"] - tst[, "C"]), slope = mean(app[, "slope"] - tst[, "slope"]), mean_test_slope = mean(tst[, "slope"]))
M <- lf$B$model; R$apparent_dev <- slope_c(M, devi)
R$optimism_corrected <- c(C = R$apparent_dev[["C"]] - R$optimism$C, slope = R$apparent_dev[["slope"]] - R$optimism$slope)
write_json(R, OUT("bootstrap_stability.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
str(R)
