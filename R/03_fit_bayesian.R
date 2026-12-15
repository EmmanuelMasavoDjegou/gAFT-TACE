# 03_bayes.R : Bayesian AFT models with brms / Stan
# lognormal AFT with weakly informative priors (S7), lognormal and Weibull AFT with a horseshoe prior on all 19 predictors.
suppressMessages({library(brms); library(survival); library(jsonlite)})
options(mc.cores = 2)
d <- read.csv("data/analysis.csv"); sets <- fromJSON("data/sets.json")$sets
grid <- 1:48; contv <- c("age","lafp","alb","lbili","inr","lcr","plt","hgb","size")
dev <- d[d$period == "dev", ]; val <- d[d$period == "val", ]
d$cens <- 1 - d$status; dev$cens <- 1 - dev$status; val$cens <- 1 - val$status
std <- function(tr, vars) { cv <- intersect(vars, contv); m <- colMeans(tr[cv]); s <- sapply(tr[cv], sd)
  function(dd) { dd[cv] <- sweep(sweep(dd[cv], 2, m), 2, s, "/"); dd } }
specs <- list(
  BAYES_lognormal_S7 = list(vars = sets$S7, family = lognormal(), prior = c(prior(normal(0, 1), class = "b"), prior(normal(0, 1), class = "sigma"))),
  BAYES_lognormal_SALL_horseshoe = list(vars = sets$SALL, family = lognormal(), prior = c(prior(horseshoe(1, par_ratio = 0.3), class = "b"), prior(normal(0, 1), class = "sigma"))),
  BAYES_weibull_SALL_horseshoe = list(vars = sets$SALL, family = weibull(), prior = c(prior(horseshoe(1, par_ratio = 0.3), class = "b"), prior(gamma(2, 1), class = "shape"))))
surv_from <- function(fit, te, family) {
  mu <- posterior_linpred(fit, newdata = te, ndraws = 1000)             # draws x patients
  dr <- as_draws_df(fit)
  if (family == "lognormal") { s <- dr$sigma[seq_len(nrow(mu))]
    t(sapply(seq_len(ncol(mu)), function(j) sapply(log(grid), function(lt) mean(pnorm((lt - mu[, j]) / s, lower.tail = FALSE)))))
  } else { k <- dr$shape[seq_len(nrow(mu))]                          # brms Weibull: log link on the mean
    t(sapply(seq_len(ncol(mu)), function(j) { lam <- exp(mu[, j]) / gamma(1 + 1 / k)
      sapply(grid, function(t) mean(exp(-(t / lam)^k))) })) }
}
for (nm in names(specs)) {
  sp <- specs[[nm]]; f <- as.formula(paste("time | cens(cens) ~", paste(sp$vars, collapse = " + ")))
  fam <- if (inherits(sp$family, "brmsfamily")) sp$family$family else "lognormal"
  base <- NULL; oof <- matrix(NA, nrow(dev), length(grid)); t0 <- Sys.time()
  fitit <- function(tr) { tr <- std(tr, sp$vars)(tr)
    if (is.null(base)) { base <<- brm(f, data = tr, family = sp$family, prior = sp$prior, chains = 2, iter = 1500, warmup = 750,
                                      refresh = 0, silent = 2, seed = 1, control = list(adapt_delta = 0.95)); base }
    else update(base, newdata = tr, recompile = FALSE, refresh = 0, silent = 2, seed = 1) }
  for (k in 1:5) { tr <- dev[dev$fold != k, ]; fit <- fitit(tr); oof[dev$fold == k, ] <- surv_from(fit, std(tr, sp$vars)(dev[dev$fold == k, ]), fam) }
  fit <- fitit(dev); pv <- surv_from(fit, std(dev, sp$vars)(val), fam)
  saveRDS(fit, file.path("results", paste0(nm, "_fit.rds")))
  out <- rbind(data.frame(id = dev$id, set = "oof", oof), data.frame(id = val$id, set = "val", pv)); names(out)[-(1:2)] <- paste0("S", grid)
  write.csv(out, file.path("results/preds", paste0(nm, ".csv")), row.names = FALSE)
  cat(nm, "done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min; max Rhat", round(max(rhat(fit), na.rm = TRUE), 3), "\n")
}
