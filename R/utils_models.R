# utils_models.R : model fitters, fractional polynomials, splines and influence measures for the gAFT-TACE analysis
# All likelihoods are full likelihoods on the month scale, including the -sum(delta*log t) Jacobian term,
# so AIC values are comparable across exponential, Weibull, Gompertz, log-logistic, lognormal, gamma, generalized gamma,
# Royston-Parmar and piecewise exponential models. Cox partial likelihoods are never put on this scale.
suppressMessages({library(survival); library(numDeriv)})
source("R/utils_data.R")

CONT <- c("age", "afp", "alb", "bili", "inr", "cr", "plt", "hgb", "size")     # continuous candidates on the raw scale
BIN  <- c("male", "daa", "dm", "htn", "smoking", "ps1", "childB", "multi", "varices", "ascites")
BASEFORM <- c(age = "age", afp = "lafp", alb = "alb", bili = "lbili", inr = "inr", cr = "lcr", plt = "plt", hgb = "hgb", size = "size")
CANDS <- c(unname(BASEFORM), BIN)   # 19 candidates in their a priori form (log for the three right-skewed laboratory values)
LABEL <- c(age = "Age (years)", lafp = "log AFP", afp = "AFP", alb = "Albumin (g/dL)", lbili = "log bilirubin", bili = "Bilirubin",
  inr = "INR", lcr = "log creatinine", cr = "Creatinine", plt = "Platelets", hgb = "Hemoglobin (g/dL)", size = "Largest tumor (cm)",
  male = "Male sex", daa = "Prior DAA therapy", dm = "Diabetes", htn = "Hypertension", smoking = "Smoking", ps1 = "ECOG PS >= 1",
  childB = "Child-Pugh B", multi = "Multiple tumors", varices = "Varices", ascites = "Ascites")
add_raw <- function(d) { d$afp <- exp(d$lafp); d$bili <- exp(d$lbili); d$cr <- exp(d$lcr); d }

# ---------- fractional polynomials ----------
FPP <- c(-2, -1, -0.5, 0, 0.5, 1, 2, 3)
fp_scale <- function(x) 10^floor(log10(max(x)))      # FP selection is invariant to scaling; this only avoids overflow
fp_term <- function(x, p, s) { z <- x / s; if (p == 0) log(z) else z^p }
fp_basis <- function(x, pw, s) { if (length(pw) == 1) return(cbind(fp_term(x, pw, s)))
  if (pw[1] == pw[2]) return(cbind(fp_term(x, pw[1], s), fp_term(x, pw[1], s) * log(x / s)))
  cbind(fp_term(x, pw[1], s), fp_term(x, pw[2], s)) }

# ---------- generic full-likelihood fitter for parametric PH / PO / AFT-type models ----------
# logS(par, X, t) and logh(par, X, t) return per-patient vectors; returns estimates, covariance, loglik, AIC, BIC
fit_ml <- function(np, start, logS, logh, dd, X, names = NULL, nstart = 5, polish = TRUE, hess = TRUE, seed = 1) {
  ll_i <- function(p) dd$status * logh(p, X, dd$time) + logS(p, X, dd$time)
  nll <- function(p) { v <- -sum(ll_i(p)); if (!is.finite(v)) 1e10 else v }
  # several starting values (the supplied start plus seeded perturbations); every candidate optimum is kept and the best is
  # chosen at the end, so a later attempt can never replace a better earlier solution
  set.seed(seed); starts <- c(list(start), lapply(seq_len(nstart - 1), function(k) start + rnorm(length(start), 0, 0.1)))
  cands <- list()
  for (st in starts) {
    o <- try(optim(st, nll, method = "BFGS", control = list(maxit = 5000, reltol = 1e-12)), silent = TRUE)
    if (inherits(o, "try-error")) next; cands[[length(cands) + 1]] <- o
    if (polish) { o2 <- try(optim(o$par, nll, method = "Nelder-Mead", control = list(maxit = 20000, reltol = 1e-14)), silent = TRUE)
      if (!inherits(o2, "try-error")) { cands[[length(cands) + 1]] <- o2
        o3 <- try(optim(o2$par, nll, method = "BFGS", control = list(maxit = 5000, reltol = 1e-12)), silent = TRUE)
        if (!inherits(o3, "try-error")) cands[[length(cands) + 1]] <- o3 } } }
  vals <- sapply(cands, `[[`, "value"); best <- cands[[which.min(vals)]]
  ends <- vals[seq(if (polish) 3 else 1, length(vals), by = if (polish) 3 else 1)]      # final value reached from each start
  diag <- list(convergence = best$convergence, n_starts = length(starts), starts_within_1e3 = sum(ends - min(vals) < 1e-3),
               max_spread = max(ends) - min(vals))
  V <- matrix(NA, np, np)
  if (hess) {
    # Newton-Raphson polishing from the best optimum: quasi-Newton searches stop early on these poorly scaled likelihoods
    # (condition numbers ~1e6), so up to 25 damped Newton steps with numerical derivatives are taken; a step is accepted only
    # if it lowers the negative log-likelihood, so the solution can only improve
    par <- best$par; val <- best$value; diag$newton_steps <- 0
    for (it in 1:25) { g <- numDeriv::grad(nll, par); if (max(abs(g)) < 1e-5) break
      H <- numDeriv::hessian(nll, par); H <- (H + t(H)) / 2; ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
      if (min(ev) <= 0) H <- H + diag(abs(min(ev)) + 1e-3, np)
      step <- solve(H, g); a <- 1; acc <- FALSE
      while (a > 1e-6) { v2 <- nll(par - a * step); if (v2 < val) { par <- par - a * step; dv <- val - v2; val <- v2; acc <- TRUE; break }; a <- a / 2 }
      if (!acc) break; diag$newton_steps <- it; if (dv < 1e-12) break }
    diag$newton_gain <- best$value - val; best$par <- par; best$value <- val
    g <- numDeriv::grad(nll, best$par); H <- numDeriv::hessian(nll, best$par); H <- (H + t(H)) / 2
    ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
    diag$grad_max <- max(abs(g)); diag$hess_min_eig <- min(ev); diag$hess_cond <- max(ev) / min(ev)
    diag$hess_ok <- min(ev) > 1e-8 && diag$hess_cond < 1e12
    if (diag$hess_ok) V <- solve(H) }        # standard errors are reported only when the Hessian is positive definite
  names(best$par) <- names
  list(par = best$par, V = V, se = sqrt(pmax(diag(V), 0)), loglik = -best$value, k = np, AIC = 2 * best$value + 2 * np,
       BIC = 2 * best$value + np * log(nrow(dd)),                 # conventional BIC, n = number of patients
       BIC_d = 2 * best$value + np * log(sum(dd$status)),         # sensitivity: penalty on the number of deaths
       ll_i = ll_i, logS = logS, logh = logh, conv = best$convergence, diag = diag) }

# restricted cubic spline basis in y = log t and its derivative
rcs_basis <- function(y, knots, bk) { if (!length(knots)) return(matrix(0, length(y), 0))
  sapply(knots, function(k) { l <- (bk[2] - k) / (bk[2] - bk[1]); pmax(y - k, 0)^3 - l * pmax(y - bk[1], 0)^3 - (1 - l) * pmax(y - bk[2], 0)^3 }) }
rcs_dbasis <- function(y, knots, bk) { if (!length(knots)) return(matrix(0, length(y), 0))
  sapply(knots, function(k) { l <- (bk[2] - k) / (bk[2] - bk[1]); 3 * pmax(y - k, 0)^2 - 3 * l * pmax(y - bk[1], 0)^2 - 3 * (1 - l) * pmax(y - bk[2], 0)^2 }) }
# knots at equally spaced centiles of log uncensored times, boundary knots at the extreme event times
rp_knots <- function(dd, m) { y <- log(dd$time[dd$status == 1]); bk <- range(y)
  list(knots = if (m == 0) numeric(0) else unname(quantile(y, seq_len(m) / (m + 1))), bk = bk) }

# Royston-Parmar model: scale "hazard" -> log H(t) = eta + s(log t); scale "odds" -> log[(1-S)/S] = eta + s(log t)
# (the odds model is written on the odds of failure so that eta > 0 means worse prognosis)
fit_rp <- function(dd, vars, m, scale = c("hazard", "odds"), ...) {
  scale <- match.arg(scale); kn <- rp_knots(dd, m); X <- as.matrix(dd[vars]); p <- length(vars)
  B <- function(t) cbind(1, log(t), rcs_basis(log(t), kn$knots, kn$bk)); dB <- function(t) cbind(0, 1, rcs_dbasis(log(t), kn$knots, kn$bk))
  sfun <- function(par, X, t) { g <- par[seq_len(m + 2)]; b <- par[m + 2 + seq_len(p)]
    eta <- as.numeric(B(t) %*% g) + if (p) as.numeric(X %*% b) else 0; ds <- as.numeric(dB(t) %*% g); list(eta = eta, ds = ds) }
  if (scale == "hazard") { logS <- function(par, X, t) -exp(sfun(par, X, t)$eta)
    logh <- function(par, X, t) { s <- sfun(par, X, t); log(pmax(s$ds, 1e-12)) - log(t) + s$eta } }
  else { logS <- function(par, X, t) -log1p(exp(sfun(par, X, t)$eta))
    logh <- function(par, X, t) { s <- sfun(par, X, t); log(pmax(s$ds, 1e-12)) - log(t) + s$eta - log1p(exp(s$eta)) } }
  w0 <- survreg(Surv(time, status) ~ 1, dd, dist = if (scale == "hazard") "weibull" else "loglogistic")
  st <- c(-coef(w0) / w0$scale, 1 / w0$scale, rep(0, m), rep(0, p))
  f <- fit_ml(m + 2 + p, st, logS, logh, dd, X, c(paste0("g", 0:(m + 1)), vars), ...)
  f$S <- function(te, grid = 1:48) { Xt <- as.matrix(te[vars]); t(sapply(seq_len(nrow(te)), function(i) exp(logS(f$par, Xt[rep(i, length(grid)), , drop = FALSE], grid)))) }
  f$lp <- function(te) if (p) as.numeric(as.matrix(te[vars]) %*% f$par[m + 2 + seq_len(p)]) else rep(0, nrow(te))
  f$model <- paste0("RP-", scale, " (", m, " knot", ifelse(m == 1, "", "s"), ")"); f$vars <- vars; f$m <- m; f$scale <- scale; f$kn <- kn; f }

# Gompertz PH model: h(t) = exp(eta) * lambda * exp(theta t) 
fit_gompertz <- function(dd, vars, ...) { X <- as.matrix(dd[vars]); p <- length(vars)
  logh <- function(par, X, t) par[1] + par[2] * t + as.numeric(X %*% par[2 + seq_len(p)])
  logS <- function(par, X, t) { th <- par[2]; H0 <- if (abs(th) < 1e-8) exp(par[1]) * t else exp(par[1]) / th * (exp(th * t) - 1)
    -H0 * exp(as.numeric(X %*% par[2 + seq_len(p)])) }
  e0 <- survreg(Surv(time, status) ~ 1, dd, dist = "exponential")
  f <- fit_ml(p + 2, c(-coef(e0), 0, rep(0, p)), logS, logh, dd, X, c("loglambda", "theta", vars), ...)
  f$S <- function(te, grid = 1:48) { Xt <- as.matrix(te[vars]); t(sapply(seq_len(nrow(te)), function(i) exp(logS(f$par, Xt[rep(i, length(grid)), , drop = FALSE], grid)))) }
  f$lp <- function(te) as.numeric(as.matrix(te[vars]) %*% f$par[2 + seq_len(p)]); f$model <- "Gompertz PH"; f$vars <- vars; f }

# piecewise exponential PH model with cuts at quantiles of event times
fit_pwe <- function(dd, vars, J, ...) { X <- as.matrix(dd[vars]); p <- length(vars)
  cuts <- c(0, unname(quantile(dd$time[dd$status == 1], seq_len(J - 1) / J)), Inf)
  expo <- function(t) sapply(seq_len(J), function(j) pmax(0, pmin(t, cuts[j + 1]) - cuts[j]))
  idx <- function(t) findInterval(t, cuts, left.open = TRUE)
  logh <- function(par, X, t) par[idx(t)] + as.numeric(X %*% par[J + seq_len(p)])
  logS <- function(par, X, t) -as.numeric(expo(t) %*% exp(par[seq_len(J)])) * exp(as.numeric(X %*% par[J + seq_len(p)]))
  e0 <- survreg(Surv(time, status) ~ 1, dd, dist = "exponential")
  f <- fit_ml(J + p, c(rep(-coef(e0), J), rep(0, p)), logS, logh, dd, X, c(paste0("loglam", 1:J), vars), ...)
  f$model <- paste0("Piecewise exponential (", J, " intervals)"); f$vars <- vars; f$cuts <- cuts
  f$S <- function(te, grid = 1:48) { Xt <- as.matrix(te[vars]); t(sapply(seq_len(nrow(te)), function(i) exp(logS(f$par, Xt[rep(i, length(grid)), , drop = FALSE], grid)))) }
  f$lp <- function(te) as.numeric(as.matrix(te[vars]) %*% f$par[J + seq_len(p)]); f }

# generalized gamma AFT through the generic fitter (so it shares the likelihood convention and gives score residuals);
# fixQ = 1 Weibull, fixQ = 0 lognormal; gamma = constraint Q = sigma
fit_gg <- function(dd, vars, constraint = c("none", "gamma", "weibull", "lognormal"), start = NULL, ...) {
  constraint <- match.arg(constraint); X <- cbind(1, as.matrix(dd[vars])); p <- ncol(X)
  getQ <- function(par) switch(constraint, none = par[p + 2], gamma = exp(par[p + 1]), weibull = 1, lognormal = 0)
  w_of <- function(par, X, t) (log(t) - as.numeric(X %*% par[1:p])) / exp(par[p + 1])
  logS <- function(par, X, t) log(pmax(gg_S(w_of(par, X, t), getQ(par)), 1e-300))
  logh <- function(par, X, t) gg_logf(w_of(par, X, t), getQ(par), exp(par[p + 1]), log(t)) - logS(par, X, t)
  m0 <- survreg(Surv(dd$time, dd$status) ~ X[, -1], dist = if (constraint == "weibull") "weibull" else "lognormal")
  st <- c(coef(m0), log(m0$scale)); np <- p + 1
  if (constraint == "none") { st <- c(st, 0.5); np <- p + 2 }
  if (!is.null(start)) st <- start
  f <- fit_ml(np, st, logS, logh, dd, X, c("(Intercept)", vars, "logsigma", if (constraint == "none") "Q"), ...)
  f$Q <- getQ(f$par); f$sigma <- exp(f$par[p + 1])
  f$S <- function(te, grid = 1:48) { Xt <- cbind(1, as.matrix(te[vars])); lp <- as.numeric(Xt %*% f$par[1:p])
    t(sapply(lp, function(l) gg_S((log(grid) - l) / f$sigma, f$Q))) }
  f$lp <- function(te) as.numeric(cbind(1, as.matrix(te[vars])) %*% f$par[1:p])        # AFT scale: larger = longer survival
  f$Xfun <- function(te) cbind(1, as.matrix(te[vars]))
  f$model <- switch(constraint, none = "Generalized gamma AFT", gamma = "Gamma AFT", weibull = "Weibull AFT (GG, Q=1)", lognormal = "Lognormal AFT (GG, Q=0)")
  f$vars <- vars; f }

# survreg families wrapped on the same full-likelihood scale (survreg's loglik already includes the Jacobian; checked in script 32)
fit_sr <- function(dd, vars, dist) { f <- as.formula(paste("Surv(time, status) ~", if (length(vars)) paste(vars, collapse = " + ") else "1"))
  m <- survreg(f, dd, dist = dist); k <- length(coef(m)) + (dist != "exponential")
  S <- function(te, grid = 1:48) { lp <- predict(m, te, type = "lp"); z <- outer(-lp, log(grid), "+") / m$scale
    switch(dist, weibull = exp(-exp(z)), exponential = exp(-exp(z)), lognormal = 1 - pnorm(z), loglogistic = 1 - plogis(z)) }
  list(model = paste(tools::toTitleCase(dist), "AFT"), fit = m, loglik = m$loglik[2], k = k, AIC = -2 * m$loglik[2] + 2 * k,
       BIC = -2 * m$loglik[2] + k * log(nrow(dd)), BIC_d = -2 * m$loglik[2] + k * log(sum(dd$status)), S = S, lp = function(te) predict(m, te, type = "lp"), vars = vars, sigma = m$scale) }

# per-patient score residuals by numerical differentiation of the individual log-likelihood
score_resid <- function(f) numDeriv::jacobian(f$ll_i, f$par)
influence_ml <- function(f) { U <- score_resid(f); V <- f$V
  dbeta <- U %*% V; LD <- rowSums((U %*% V) * U); R <- crossprod(U); q <- ncol(U)
  hR <- rowSums((U %*% solve(R)) * U); hV <- LD
  list(U = U, dbeta = dbeta, LD = LD, F = hR / (q * (1 - hR)), C = hV / (1 - hV)^2) }

# Gonen-Heller concordance for a PH risk score
gonen_heller <- function(eta) { n <- length(eta); s <- 0; e <- eta
  for (i in 1:(n - 1)) { d <- e[(i + 1):n] - e[i]; a <- ifelse(d < 0, 1 / (1 + exp(d)), 1 / (1 + exp(-d)))
    s <- s + sum(ifelse(d == 0, 0, a)) }
  2 * s / (n * (n - 1)) }
# Royston-Sauerbrei D statistic and R2_D (var(eps) = pi^2/6 for Cox)
rs_D <- function(eta, dd) { r <- rank(eta, ties.method = "random"); z <- qnorm((r - 0.375) / (length(r) + 0.25)) / sqrt(8 / pi)
  f <- coxph(Surv(dd$time, dd$status) ~ z); D <- unname(coef(f)); c(D = D, se = sqrt(vcov(f)[1, 1]), R2D = (D^2 / (8 / pi)) / (D^2 / (8 / pi) + pi^2 / 6)) }
