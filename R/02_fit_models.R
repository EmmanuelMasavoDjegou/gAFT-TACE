# 02_R_models.R : reference models, parametric and semiparametric AFT models
# Each model is fitted (a) in 5-fold CV inside the development cohort -> out-of-fold predictions,
# and (b) on the whole development cohort -> predictions for the validation cohort.
# Predictions are survival probabilities S(t) at t = 1..48 months.
suppressMessages({library(survival); library(splines); library(jsonlite); library(parallel); library(rms)})

d <- read.csv("data/analysis.csv"); sets <- fromJSON("data/sets.json")$sets
grid <- 1:48; contv <- c("age","lafp","alb","lbili","inr","lcr","plt","hgb","size")
dev <- d[d$period == "dev", ]; val <- d[d$period == "val", ]

run_model <- function(name, fitfun) {
  oof <- matrix(NA, nrow(dev), length(grid))
  for (k in 1:5) { pf <- fitfun(dev[dev$fold != k, ]); oof[dev$fold == k, ] <- pf(dev[dev$fold == k, ]) }
  pv <- fitfun(dev)(val)
  out <- rbind(data.frame(id = dev$id, set = "oof", oof), data.frame(id = val$id, set = "val", pv))
  names(out)[-(1:2)] <- paste0("S", grid)
  write.csv(out, file.path("results/preds", paste0(name, ".csv")), row.names = FALSE); name
}
std <- function(tr, vars) { cv <- intersect(vars, contv); m <- colMeans(tr[cv]); s <- sapply(tr[cv], sd)
  function(dd) { dd[cv] <- sweep(sweep(dd[cv], 2, m), 2, s, "/"); dd } }
km_resid <- function(e, st) { f <- survfit(Surv(e, st) ~ 1); stepfun(f$time, c(1, f$surv)) }

# ---- references ---------------------------------------------------------
breslow_offset <- function(tr) {
  et <- sort(unique(tr$time[tr$status == 1]))
  dH <- sapply(et, function(u) sum(tr$time == u & tr$status == 1) / sum(exp(tr$mhap3)[tr$time >= u]))
  H0 <- sapply(grid, function(t) sum(dH[et <= t]))
  function(te) exp(-outer(exp(te$mhap3), H0))
}
fit_cox <- function(vars) { force(vars); function(tr) {
  m <- coxph(as.formula(paste("Surv(time,status)~", paste(vars, collapse = "+"))), tr)
  function(te) t(summary(survfit(m, newdata = te), times = grid, extend = TRUE)$surv)
}}
# ---- parametric AFT via survreg -------------------------------------------
fit_sr <- function(vars, dist, spline = FALSE) { force(vars); force(dist); force(spline); function(tr) {
  rhs <- sapply(vars, function(v) if (spline && v %in% contv) sprintf("ns(%s, df = 3)", v) else v)
  m <- survreg(as.formula(paste("Surv(time,status)~", paste(rhs, collapse = "+"))), tr, dist = dist,
               control = survreg.control(maxiter = 100))
  function(te) {
    lp <- predict(m, te, type = "lp"); z <- outer(-lp, log(grid), "+") / m$scale
    switch(dist, exponential = , weibull = exp(-exp(z)), lognormal = 1 - pnorm(z), loglogistic = 1 - plogis(z))
  }
}}
# mHAP-III recalibrated with an AFT form (ranking unchanged, absolute risks re-estimated)
fit_m3_aft <- function(dist) { force(dist); fit_sr("mhap3", dist) }
# ---- generalized gamma AFT (Prentice parametrisation, as in flexsurv) ----
gg_S <- function(w, Q) { if (abs(Q) < 1e-5) return(1 - pnorm(w)); g <- Q^-2; u <- g * exp(Q * w)
  if (Q > 0) pgamma(u, g, lower.tail = FALSE) else pgamma(u, g) }
gg_logf <- function(w, Q, s, lt) { if (abs(Q) < 1e-5) return(dnorm(w, log = TRUE) - log(s) - lt); g <- Q^-2
  log(abs(Q)) + g * log(g) - lgamma(g) + g * (Q * w - exp(Q * w)) - log(s) - lt }
fit_gg <- function(vars) { force(vars); function(tr) {
  sd_ <- std(tr, vars); X <- cbind(1, as.matrix(sd_(tr)[vars])); lt <- log(tr$time); st <- tr$status
  w0 <- survreg(Surv(tr$time, st) ~ X[, -1], dist = "weibull")
  nll <- function(p) { b <- p[seq_len(ncol(X))]; s <- exp(p[ncol(X) + 1]); Q <- p[ncol(X) + 2]
    w <- (lt - X %*% b) / s
    -sum(ifelse(st == 1, gg_logf(w, Q, s, lt), log(pmax(gg_S(w, Q), 1e-300)))) }
  o <- optim(c(coef(w0), log(w0$scale), 1), nll, method = "BFGS", control = list(maxit = 500))
  b <- o$par[seq_len(ncol(X))]; s <- exp(o$par[ncol(X) + 1]); Q <- o$par[ncol(X) + 2]
  function(te) { lp <- cbind(1, as.matrix(sd_(te)[vars])) %*% b
    t(sapply(lp, function(l) gg_S((log(grid) - l) / s, Q))) }
}}
# ---- heteroscedastic lognormal: location on vars, log-scale on tumour burden ----
fit_het <- function(vars, svars = c("lafp","size","multi")) { force(vars); force(svars); function(tr) {
  sd_ <- std(tr, union(vars, svars)); trs <- sd_(tr)
  X <- cbind(1, as.matrix(trs[vars])); W <- cbind(1, as.matrix(trs[svars])); lt <- log(tr$time); st <- tr$status
  m0 <- survreg(Surv(tr$time, st) ~ X[, -1], dist = "lognormal")
  nll <- function(p) { b <- p[1:ncol(X)]; g <- p[-(1:ncol(X))]; s <- exp(W %*% g); z <- (lt - X %*% b) / s
    -sum(ifelse(st == 1, dnorm(z, log = TRUE) - log(s), pnorm(z, lower.tail = FALSE, log.p = TRUE))) }
  o <- optim(c(coef(m0), log(m0$scale), rep(0, length(svars))), nll, method = "BFGS", control = list(maxit = 500))
  b <- o$par[1:ncol(X)]; g <- o$par[-(1:ncol(X))]
  function(te) { tes <- sd_(te); lp <- cbind(1, as.matrix(tes[vars])) %*% b; s <- exp(cbind(1, as.matrix(tes[svars])) %*% g)
    1 - pnorm(outer(as.numeric(-lp), log(grid), "+") / as.numeric(s)) }
}}
# ---- semiparametric AFT: Buckley-James and smoothed Gehan rank estimator ----
fit_bj <- function(vars) { force(vars); function(tr) {
  m <- bj(as.formula(paste("Surv(time,status)~", paste(vars, collapse = "+"))), data = tr, link = "log", x = TRUE, y = TRUE,
          control = list(iter.max = 50))
  lp_tr <- as.numeric(cbind(1, as.matrix(tr[vars])) %*% coef(m)); Se <- km_resid(log(tr$time) - lp_tr, tr$status)
  function(te) { lp <- as.numeric(cbind(1, as.matrix(te[vars])) %*% coef(m)); t(sapply(lp, function(l) Se(log(grid) - l))) }
}}
fit_gehan <- function(vars) { force(vars); function(tr) {
  sd_ <- std(tr, vars); X <- as.matrix(sd_(tr)[vars]); y <- log(tr$time); st <- tr$status
  I <- which(st == 1); n <- nrow(X)
  pr <- expand.grid(i = I, j = 1:n); pr <- pr[pr$i != pr$j, ]
  dX <- X[pr$i, , drop = FALSE] - X[pr$j, , drop = FALSE]; dy <- y[pr$i] - y[pr$j]
  r <- sqrt(rowSums(dX^2) / n) + 1e-8          # induced-smoothing bandwidth (Brown & Wang 2007, identity covariance)
  loss <- function(b) { u <- (dy - dX %*% b) / r; sum(r * (-u * pnorm(-u) + dnorm(u))) / n^2 }  # smoothed sum of (e_i - e_j)^-
  grad <- function(b) { u <- as.numeric((dy - dX %*% b) / r); -colSums(dX * pnorm(-u)) / n^2 }
  b0 <- coef(survreg(Surv(tr$time, st) ~ X, dist = "lognormal"))[-1]
  b <- optim(b0, loss, grad, method = "BFGS", control = list(maxit = 300, reltol = 1e-12))$par
  lp_tr <- as.numeric(X %*% b); Se <- km_resid(y - lp_tr, st)
  function(te) { lp <- as.numeric(as.matrix(sd_(te)[vars]) %*% b); t(sapply(lp, function(l) Se(log(grid) - l))) }
}}

# ---- model list -----------------------------------------------------------
M <- list(
  REF_mHAP3_cox = breslow_offset,
  REF_mHAP3_aft_lognormal = fit_m3_aft("lognormal"),
  REF_mHAP3_aft_loglogistic = fit_m3_aft("loglogistic"),
  REF_cox_S7 = fit_cox(sets$S7), REF_cox_SX = fit_cox(sets$SX))
for (s in names(sets)) for (dist in c("exponential","weibull","lognormal","loglogistic"))
  M[[paste0("PAR_", dist, "_", s)]] <- fit_sr(sets[[s]], dist)
for (s in c("S5","S7","SX","SC")) M[[paste0("PAR_gengamma_", s)]] <- fit_gg(sets[[s]])
for (s in c("S7","SX")) for (dist in c("lognormal","loglogistic")) M[[paste0("PAR_", dist, "_spline_", s)]] <- fit_sr(sets[[s]], dist, TRUE)
for (s in c("S7","SX")) M[[paste0("PAR_hetlognormal_", s)]] <- fit_het(sets[[s]])
# mHAP-III-plus: the published mHAP-III score as one predictor, plus extra predictors, in a lognormal / log-logistic AFT
for (dist in c("lognormal","loglogistic")) {
  M[[paste0("PAR_", dist, "_mHAP3plus_VA")]] <- fit_sr(c("mhap3","varices","ascites"), dist)
  M[[paste0("PAR_", dist, "_mHAP3plus_X")]] <- fit_sr(c("mhap3","plt","varices","ascites","inr","ps1","daa"), dist) }
for (s in c("S7","SX","SALL")) { M[[paste0("SEMI_buckleyjames_", s)]] <- fit_bj(sets[[s]]); M[[paste0("SEMI_gehan_", s)]] <- fit_gehan(sets[[s]]) }

t0 <- Sys.time()
todo <- names(M); args <- commandArgs(TRUE); if (length(args)) todo <- grep(args[1], todo, value = TRUE)
done <- mclapply(todo, function(nm) tryCatch(run_model(nm, M[[nm]]), error = function(e) paste("FAILED", nm, conditionMessage(e))), mc.cores = 2)
print(unlist(done)); print(Sys.time() - t0)
