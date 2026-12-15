# utils_selection.R : a leakage-free, fully specified model-building procedure that can be re-run on any training set
#   P(train):  1. impute missing candidate values within the training set (chained equations; imputation model may use the training outcome)
#              2. choose the error distribution among Weibull, lognormal, log-logistic and generalized gamma by AIC,
#                 with the five mHAP-III predictors (log AFP, albumin, log bilirubin, largest tumor diameter, multiple tumors)
#              3. bidirectional stepwise AIC over the 14 remaining candidates under that distribution, the five predictors always kept
#              4. refit and freeze
#   test-set predictors are imputed from a predictor-only imputation model estimated on the training rows (mice 'ignore'), never with test outcomes
suppressMessages({library(survival); library(mice); library(readxl)})
FORCED <- c("lafp", "alb", "lbili", "size", "multi")
POOL <- c("age", "male", "daa", "dm", "htn", "smoking", "ps1", "lafp", "alb", "lbili", "inr", "lcr", "plt", "hgb", "childB", "size", "multi", "varices", "ascites")
CAND <- setdiff(POOL, FORCED)
FAMILIES <- c("weibull", "lognormal", "loglogistic", "gengamma")

# ---- raw analysis data with missing values left in place (same rows and order as data/analysis.csv) ----
raw_analysis <- function() {
  raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
  MO <- 30.4375; tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
  endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
  d <- data.frame(time = as.numeric(endd - tace) / MO, status = as.integer(dead), period = ifelse(tace < as.Date("2021-01-01"), "dev", "val"),
    year = as.integer(format(tace, "%Y")), mhap3 = log(-log(raw[["mHAP3 (1st year)"]] / 100)),
    m3_1y = raw[["mHAP3 (1st year)"]] / 100, m3_3y = raw[["mHAP3 (3rd year)"]] / 100,
    age = raw$Age, male = as.integer(raw$Gender == 1), daa = raw$DAA, dm = raw$DM, htn = raw$HTN,
    smoking = raw$Smoking, ps1 = as.integer(raw$PS >= 1), lafp = log(raw$AFP), alb = raw$Alb,
    lbili = log(raw[["Total Bilirubin"]]), inr = raw$INR, lcr = log(raw$cr), plt = raw$Plt, hgb = raw$hgb,
    childB = as.integer(raw[["Child-Pugh Class"]] == 2), size = raw[["Tumor size"]],
    multi = as.integer(raw[["Tumor number"]] == 2), varices = raw$Varices, ascites = raw$Ascites)
  d <- d[d$time > 0, ]; d$id <- seq_len(nrow(d)); rownames(d) <- NULL; d }

bin_vars <- c("daa", "dm", "htn", "smoking")
impute_train <- function(tr, seed = 11) {
  x <- tr[POOL]; if (!anyNA(x)) return(tr)
  for (v in intersect(bin_vars, names(x))) x[[v]] <- factor(x[[v]])
  x$status <- tr$status; x$H <- nelsonaalen(tr, time, status)
  m <- mice(x, m = 1, maxit = 20, printFlag = FALSE, seed = seed); cx <- complete(m)
  for (v in bin_vars) cx[[v]] <- as.integer(as.character(cx[[v]]))
  tr[POOL] <- cx[POOL]; tr }
# test-set imputation, one patient at a time: each incomplete test patient is imputed from the training rows plus that patient alone
# (predictor-only chained equations, training rows define the imputation models and donors; mice 'ignore' for the patient's row).
# Imputing all test patients together would let starting values and the random path of the chain depend on other test patients.
impute_test <- function(tr_raw, te, seed = 12) {
  inc <- which(!complete.cases(te[POOL])); if (!length(inc)) return(te)
  for (k in seq_along(inc)) { i <- inc[k]; one <- impute_test_batch(tr_raw, te[i, , drop = FALSE], seed = seed * 1000 + k); te[i, POOL] <- one[1, POOL] }
  te }
impute_test_batch <- function(tr_raw, te, seed = 12) {      # predictor-only model, estimated on training rows only
  if (!anyNA(te[POOL])) return(te)
  x <- rbind(tr_raw[POOL], te[POOL]); for (v in bin_vars) x[[v]] <- factor(x[[v]])
  ign <- c(rep(FALSE, nrow(tr_raw)), rep(TRUE, nrow(te)))
  m <- mice(x, m = 1, maxit = 20, printFlag = FALSE, seed = seed, ignore = ign); cx <- complete(m)[ign, ]
  for (v in bin_vars) cx[[v]] <- as.integer(as.character(cx[[v]]))
  te[POOL] <- cx[POOL]; te }

# ---- generalized gamma AFT (Prentice parametrisation; Q = 0 lognormal, Q = 1 Weibull) ----
gg_S <- function(w, Q) { if (abs(Q) < 1e-5) return(1 - pnorm(w)); g <- Q^-2; u <- g * exp(Q * w)
  if (Q > 0) pgamma(u, g, lower.tail = FALSE) else pgamma(u, g) }
gg_logf <- function(w, Q, s, lt) { if (abs(Q) < 1e-5) return(dnorm(w, log = TRUE) - log(s) - lt); g <- Q^-2
  log(abs(Q)) + g * log(g) - lgamma(g) + g * (Q * w - exp(Q * w)) - log(s) - lt }

# fit one AFT model; returns log-likelihood, number of parameters and a predictor of S(t) on the 1..48-month grid
fit_aft <- function(tr, vars, family) {
  f <- as.formula(paste("Surv(time, status) ~", paste(vars, collapse = " + ")))
  if (family != "gengamma") {
    m <- survreg(f, tr, dist = family)
    S <- function(te, grid = 1:48) { z <- outer(-predict(m, te, type = "lp"), log(grid), "+") / m$scale
      switch(family, weibull = exp(-exp(z)), lognormal = 1 - pnorm(z), loglogistic = 1 - plogis(z)) }
    return(list(family = family, vars = vars, loglik = m$loglik[2], k = length(coef(m)) + 1, coef = coef(m), scale = m$scale, Q = NA,
                lp = function(te) predict(m, te, type = "lp"), S = S, fit = m)) }
  mu <- colMeans(tr[vars]); sdv <- apply(tr[vars], 2, sd)
  X <- cbind(1, scale(as.matrix(tr[vars]), mu, sdv)); lt <- log(tr$time); st <- tr$status
  m0 <- survreg(Surv(tr$time, st) ~ X[, -1], dist = "lognormal")
  nll <- function(p) { b <- p[seq_len(ncol(X))]; s <- exp(p[ncol(X) + 1]); Q <- p[ncol(X) + 2]; w <- as.numeric((lt - X %*% b) / s)
    -sum(ifelse(st == 1, gg_logf(w, Q, s, lt), log(pmax(gg_S(w, Q), 1e-300)))) }
  best <- NULL
  for (q0 in c(0.5, -0.5, 1)) { o <- try(optim(c(coef(m0), log(m0$scale), q0), nll, method = "BFGS", control = list(maxit = 1000, reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o }
  bz <- best$par[seq_len(ncol(X))]; s <- exp(best$par[ncol(X) + 1]); Q <- best$par[ncol(X) + 2]
  b <- c(bz[1] - sum(bz[-1] * mu / sdv), bz[-1] / sdv); names(b) <- c("(Intercept)", vars)
  lp <- function(te) as.numeric(cbind(1, as.matrix(te[vars])) %*% b)
  list(family = family, vars = vars, loglik = -best$value, k = length(b) + 2, coef = b, scale = s, Q = Q, lp = lp,
       S = function(te, grid = 1:48) t(sapply(lp(te), function(l) gg_S((log(grid) - l) / s, Q))), fit = best) }
aic <- function(m) -2 * m$loglik + 2 * m$k

stepwise_aic <- function(tr, family, forced = FORCED, cand = CAND, trace = FALSE) {
  cur <- forced; cur_aic <- aic(fit_aft(tr, cur, family)); path <- data.frame(step = 0, move = "start", AIC = cur_aic)
  repeat {
    moves <- c(paste0("+", setdiff(cand, cur)), paste0("-", setdiff(cur, forced)))
    a <- sapply(moves, function(mv) { v <- substring(mv, 2); nv <- if (substr(mv, 1, 1) == "+") c(cur, v) else setdiff(cur, v)
      aic(fit_aft(tr, nv, family)) })
    if (min(a) >= cur_aic - 1e-8) break
    mv <- names(which.min(a)); v <- substring(mv, 2); cur <- if (substr(mv, 1, 1) == "+") c(cur, v) else setdiff(cur, v); cur_aic <- min(a)
    path <- rbind(path, data.frame(step = nrow(path), move = mv, AIC = cur_aic)); if (trace) print(tail(path, 1)) }
  list(vars = cur, AIC = cur_aic, path = path) }

# the complete procedure; 'tr' must already be imputed
build_model <- function(tr, families = FAMILIES) {
  fa <- sapply(families, function(f) aic(fit_aft(tr, FORCED, f)))
  fam <- names(which.min(fa)); sw <- stepwise_aic(tr, fam)
  list(family_aic = fa, family = fam, vars = sw$vars, path = sw$path, model = fit_aft(tr, sw$vars, fam)) }
