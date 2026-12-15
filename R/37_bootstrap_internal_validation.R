# 37_bootstrap_internal_validation.R : internal validation of the complete model-development procedure (development cohort only).
# In each bootstrap resample of the (imputed) development cohort the whole procedure is repeated:
#   four-step likelihood-ratio selection at 15% -> non-linearity detection (fifths) and fractional polynomials ->
#   choice of the parametric family by AIC among exponential, Weibull, Gompertz, log-logistic, lognormal, gamma and generalized gamma.
# The chosen model is evaluated in the resample (apparent) and in the original development cohort (test); the mean difference is
# the optimism (Harrell 1996; Steyerberg 2019). Royston-Parmar and piecewise exponential models are not refitted in each resample
# (computational cost); imputation is not repeated within resamples. Both simplifications are reported in the paper.
suppressMessages({library(jsonlite); library(parallel)}); source("R/utils_models.R"); source("R/utils_metrics.R")
dev <- readRDS("data/_imputed_main.rds")$dev; B <- as.integer(Sys.getenv("NBOOT", "200")); ALPHA <- 0.15
cfit <- function(v, data) coxph(if (length(v)) as.formula(paste("Surv(time, status) ~", paste(v, collapse = " + "))) else Surv(time, status) ~ 1, data = data, ties = "breslow")
m2ll <- function(f) -2 * f$loglik[length(f$loglik)]
lrp <- function(big, small) 1 - pchisq(m2ll(small) - m2ll(big), length(coef(big)) - length(coef(small)))
select4 <- function(d) {
  null <- cfit(character(0), d); p1 <- sapply(CANDS, function(v) 1 - pchisq(m2ll(null) - m2ll(cfit(v, d)), 1)); cur <- CANDS[p1 < ALPHA]
  repeat { if (!length(cur)) break; f <- cfit(cur, d); ps <- sapply(cur, function(v) lrp(f, cfit(setdiff(cur, v), d))); w <- which.max(ps); if (ps[w] < ALPHA) break; cur <- cur[-w] }
  for (it in 1:30) { changed <- FALSE; f <- cfit(cur, d)
    if (length(cur)) { ps <- sapply(cur, function(v) lrp(f, cfit(setdiff(cur, v), d))); w <- which.max(ps)
      if (ps[w] >= ALPHA) { cur <- cur[-w]; changed <- TRUE; next } }
    out <- setdiff(CANDS, cur); pa <- sapply(out, function(v) lrp(cfit(c(cur, v), d), f)); w <- which.min(pa)
    if (length(pa) && pa[w] < ALPHA) { cur <- c(cur, out[w]); changed <- TRUE }
    if (!changed) break }
  cur }
inv <- setNames(names(BASEFORM), BASEFORM)
fp_choose <- function(d, SEL) { spec <- list()
  for (b in intersect(SEL, BASEFORM)) { v <- inv[[b]]; x <- d[[v]]; s <- fp_scale(x); others <- setdiff(SEL, b)
    g <- cut(x, unique(quantile(x, 0:5 / 5)), include.lowest = TRUE, labels = FALSE); dd <- d; dd$gnum <- g; dd$gfac <- factor(g)
    pg <- if (length(unique(g)) > 2) lrp(cfit(c(others, "gfac"), dd), cfit(c(others, "gnum"), dd)) else 1
    if (pg >= ALPHA) next
    fitp <- function(pw) { B <- fp_basis(x, pw, s); dd <- d; for (j in seq_len(ncol(B))) dd[[paste0("fp", j)]] <- B[, j]; m2ll(cfit(c(others, paste0("fp", seq_len(ncol(B)))), dd)) }
    base <- m2ll(cfit(SEL, d)); m1 <- sapply(FPP, fitp); cmb <- combn(FPP, 2); m2 <- apply(cmb, 2, fitp)
    choice <- "a_priori"; ref <- base
    if (ref - min(m1) > qchisq(1 - ALPHA, 1)) { choice <- "FP1"; ref <- min(m1) }
    if (ref - min(m2) > qchisq(1 - ALPHA, if (choice == "FP1") 1 else 2)) choice <- "FP2"
    if (choice != "a_priori") spec[[v]] <- list(base = b, powers = if (choice == "FP1") FPP[which.min(m1)] else cmb[, which.min(m2)], scale = s, form = choice) }
  spec }
design <- function(d, SEL, spec) { out <- list()
  for (b in SEL) { v <- if (b %in% BASEFORM) inv[[b]] else NA
    if (is.na(v) || is.null(spec[[v]])) { out[[b]] <- d[[b]]; next }
    B <- fp_basis(d[[v]], spec[[v]]$powers, spec[[v]]$scale); for (j in seq_len(ncol(B))) out[[paste0(v, "_fp", j)]] <- B[, j] }
  cbind(d[c("time", "status")], as.data.frame(out)) }
fit_family <- function(DD, terms) {
  fam <- list(exponential = fit_sr(DD, terms, "exponential"), weibull = fit_sr(DD, terms, "weibull"), loglogistic = fit_sr(DD, terms, "loglogistic"),
              lognormal = fit_sr(DD, terms, "lognormal"),
              gompertz = tryCatch(fit_gompertz(DD, terms, nstart = 2, polish = FALSE, hess = FALSE), error = function(e) NULL),
              gamma = tryCatch(fit_gg(DD, terms, "gamma", nstart = 2, polish = FALSE, hess = FALSE), error = function(e) NULL))
  if (!is.null(fam$gamma)) fam$gengamma <- tryCatch(fit_gg(DD, terms, "none", start = c(fam$gamma$par, Q = fam$gamma$sigma), nstart = 2, polish = FALSE, hess = FALSE), error = function(e) NULL)
  fam <- fam[!sapply(fam, is.null)]; a <- sapply(fam, `[[`, "AIC"); list(best = names(which.min(a)), model = fam[[which.min(a)]], aic = a) }
perf <- function(model, DDeval, deval) { S <- model$S(DDeval, 1:48)
  c(C = cindex(S, deval, 24), IBS = mean(ibs_contrib(S, deval)), slope = cal_slope(S, deval, 24)) }
procedure <- function(d) { SEL <- select4(d); spec <- fp_choose(d, SEL); DD <- design(d, SEL, spec); ff <- fit_family(DD, setdiff(names(DD), c("time", "status")))
  list(SEL = SEL, spec = spec, family = ff$best, model = ff$model, aic = ff$aic) }

# apparent performance of the final model (the procedure applied to the original development cohort)
orig <- procedure(dev); app0 <- perf(orig$model, design(dev, orig$SEL, orig$spec), dev)
set.seed(20261215); idx <- replicate(B, sample.int(nrow(dev), replace = TRUE), simplify = FALSE)
one <- function(b) { d <- dev[idx[[b]], ]; d$id <- seq_len(nrow(d))
  r <- tryCatch({ pr <- procedure(d); app <- perf(pr$model, design(d, pr$SEL, pr$spec), d); tst <- perf(pr$model, design(dev, pr$SEL, pr$spec), dev)
    list(SEL = pr$SEL, afp = if (is.null(pr$spec$afp)) "a_priori" else paste(pr$spec$afp$form, paste(pr$spec$afp$powers, collapse = ",")),
         nonlinear = names(pr$spec), family = pr$family, app = app, test = tst) }, error = function(e) list(error = conditionMessage(e)))
  r }
t0 <- Sys.time(); RES <- mclapply(seq_len(B), one, mc.cores = 2, mc.preschedule = FALSE)
ok <- RES[sapply(RES, function(r) is.null(r$error))]
opt <- t(sapply(ok, function(r) r$app - r$test)); app <- t(sapply(ok, `[[`, "app")); tst <- t(sapply(ok, `[[`, "test"))
incl <- sapply(CANDS, function(v) mean(sapply(ok, function(r) v %in% r$SEL)))
sel_sets <- table(sapply(ok, function(r) paste(sort(r$SEL), collapse = "+")))
out <- list(B = B, n_ok = length(ok), errors = unique(unlist(lapply(RES, `[[`, "error"))), minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
  original = list(SEL = orig$SEL, family = orig$family, nonlinear = names(orig$spec), apparent = as.list(app0)),
  optimism = as.list(colMeans(opt)), optimism_sd = as.list(apply(opt, 2, sd)),
  corrected = as.list(app0 - colMeans(opt)), mean_apparent_boot = as.list(colMeans(app)), mean_test = as.list(colMeans(tst)),
  inclusion = as.list(incl), n_distinct_sets = length(sel_sets), most_common_set = names(which.max(sel_sets)), most_common_freq = max(sel_sets) / length(ok),
  original_set_freq = mean(sapply(ok, function(r) setequal(r$SEL, orig$SEL))),
  family_freq = as.list(table(sapply(ok, `[[`, "family")) / length(ok)),
  afp_form_freq = as.list(table(sapply(ok, `[[`, "afp")) / length(ok)),
  nonlinear_freq = as.list(table(unlist(lapply(ok, `[[`, "nonlinear"))) / length(ok)))
write_json(out, "results/main/bootstrap.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
str(out[c("n_ok", "minutes", "original", "optimism", "corrected", "family_freq", "afp_form_freq", "original_set_freq", "n_distinct_sets")])
