# 31_cox_model.R : Cox modelling on the development cohort only.
# Cox model (Breslow ties, default; Efron as a check), four-step selection at the 15% level,
# lasso cross-check, fractional polynomials and grouping tests, explained variation,
# and Cox model checking: residuals, functional form, influence, proportional hazards.
suppressMessages({library(jsonlite); library(glmnet)}); source("R/utils_models.R"); set.seed(2024)
dev <- readRDS("data/_imputed_main.rds")$dev; R <- list()
y <- Surv(dev$time, dev$status)
cfit <- function(v, data = dev, ties = "breslow") coxph(if (length(v)) as.formula(paste("Surv(time, status) ~", paste(v, collapse = " + "))) else Surv(time, status) ~ 1,
  data = data, ties = ties, x = TRUE)
m2ll <- function(f) -2 * (if (is.null(f$loglik)) 0 else f$loglik[length(f$loglik)])
lrp <- function(big, small) { d <- m2ll(small) - m2ll(big); df <- length(coef(big)) - length(coef(small)); 1 - pchisq(d, df) }
null <- cfit(character(0)); ALPHA <- 0.15

# ---- Step 1: univariable models ----
uni <- t(sapply(CANDS, function(v) { f <- cfit(v); c(beta = unname(coef(f)), HR = exp(unname(coef(f))), se = sqrt(vcov(f)[1, 1]),
  m2ll = m2ll(f), p = 1 - pchisq(m2ll(null) - m2ll(f), 1)) }))
R$step1 <- data.frame(var = CANDS, uni, row.names = NULL); s1 <- CANDS[uni[, "p"] < ALPHA]
# ---- Step 2: fit together, drop non-significant terms one at a time (largest P first) ----
cur <- s1; trace2 <- list()
repeat { f <- cfit(cur); ps <- sapply(cur, function(v) lrp(f, cfit(setdiff(cur, v)))); w <- which.max(ps)
  if (ps[w] < ALPHA) break; trace2[[length(trace2) + 1]] <- c(var = cur[w], p = signif(ps[w], 4)); cur <- cur[-w] }
s2 <- cur
# ---- Step 3: add back excluded variables one at a time ----
trace3 <- list()
repeat { out <- setdiff(CANDS, cur); f <- cfit(cur); ps <- sapply(out, function(v) lrp(cfit(c(cur, v)), f)); w <- which.min(ps)
  if (!length(ps) || ps[w] >= ALPHA) break; trace3[[length(trace3) + 1]] <- c(var = out[w], p = signif(ps[w], 4)); cur <- c(cur, out[w]) }
# ---- Step 4: final check (no term removable, none addable) ----
trace4 <- list()
repeat { changed <- FALSE; f <- cfit(cur)
  ps <- sapply(cur, function(v) lrp(f, cfit(setdiff(cur, v)))); w <- which.max(ps)
  if (ps[w] >= ALPHA) { trace4[[length(trace4) + 1]] <- c(action = "drop", var = cur[w], p = signif(ps[w], 4)); cur <- cur[-w]; changed <- TRUE; next }
  out <- setdiff(CANDS, cur); pa <- sapply(out, function(v) lrp(cfit(c(cur, v)), f)); w <- which.min(pa)
  if (length(pa) && pa[w] < ALPHA) { trace4[[length(trace4) + 1]] <- c(action = "add", var = out[w], p = signif(pa[w], 4)); cur <- c(cur, out[w]); changed <- TRUE }
  if (!changed) break }
SEL <- cur; R$selection <- list(step1 = s1, step2_dropped = trace2, step2 = s2, step3_added = trace3, step4 = trace4, final = SEL)

# ---- the six-predictor score question: are age, bilirubin and INR justified? ----
six <- c("lafp", "alb", "size", "lbili", "age", "inr"); f6 <- cfit(six)
R$six_predictor <- list(coef = as.list(coef(f6)), p_wald = as.list(summary(f6)$coefficients[, "Pr(>|z|)"]),
  p_lr_each = as.list(sapply(c("age", "lbili", "inr"), function(v) lrp(f6, cfit(setdiff(six, v))))),
  p_lr_joint = lrp(f6, cfit(c("lafp", "alb", "size"))),
  p_lr_each_given_selected = as.list(sapply(c("age", "lbili", "inr"), function(v) if (v %in% SEL) lrp(cfit(SEL), cfit(setdiff(SEL, v))) else lrp(cfit(c(SEL, v)), cfit(SEL)))))
mh5 <- c("lafp", "alb", "lbili", "size", "multi")
R$mhap_inputs_given_selected <- as.list(sapply(mh5, function(v) if (v %in% SEL) lrp(cfit(SEL), cfit(setdiff(SEL, v))) else lrp(cfit(c(SEL, v)), cfit(SEL))))

# ---- lasso cross-check: standardized, lambda by 10-fold cross-validated partial likelihood ----
Xl <- as.matrix(dev[CANDS]); cvl <- cv.glmnet(Xl, y, family = "cox", alpha = 1, nfolds = 10, standardize = TRUE)
nz <- function(l) CANDS[as.numeric(coef(cvl, s = l)) != 0]
R$lasso <- list(min = nz("lambda.min"), se1 = nz("lambda.1se"), lambda = c(min = cvl$lambda.min, se1 = cvl$lambda.1se))

# ---- functional form of continuous variables ----
inv <- setNames(names(BASEFORM), BASEFORM)
contSel <- intersect(SEL, BASEFORM); FP <- list(); spec <- list()
for (b in contSel) { v <- inv[[b]]; x <- dev[[v]]; s <- fp_scale(x); others <- setdiff(SEL, b)
  fitp <- function(pw) { B <- fp_basis(x, pw, s); dd <- cbind(dev, B); nm <- paste0("fp", seq_len(ncol(B))); names(dd)[ncol(dev) + seq_len(ncol(B))] <- nm; cfit(c(others, nm), dd) }
  m1 <- sapply(FPP, function(p) m2ll(fitp(p))); cmb <- combn(FPP, 2)          # 3.8.3: 8 single powers, 28 distinct pairs
  m2 <- apply(cmb, 2, function(pw) m2ll(fitp(pw)))
  base <- m2ll(cfit(SEL)); lin <- m2ll(fitp(1)); excl <- m2ll(cfit(others))
  best1 <- FPP[which.min(m1)]; best2 <- cmb[, which.min(m2)]
  aic <- c(excluded = excl, a_priori = base + 2, linear = lin + 2, FP1 = min(m1) + 2, FP2 = min(m2) + 4)   # AIC with q = number of coefficients
  # rule: keep the pre-specified form unless a fractional polynomial reduces -2 log L significantly
  # at the 15% level used throughout (chi-squared, 1 d.f. per extra coefficient); FP2 must also improve on the chosen order-1 form
  # 3.8.1 detection first: five equal-size groups as a factor vs linear trend in group number (on the pre-specified scale);
  # fractional polynomials (3.8.2-3.8.3) are only considered for variables where this test shows non-linearity at the 15% level
  g <- cut(x, unique(quantile(x, 0:5 / 5)), include.lowest = TRUE, labels = FALSE); dd <- dev; dd$gnum <- g; dd$gfac <- factor(g)
  pg <- lrp(cfit(c(others, "gfac"), dd), cfit(c(others, "gnum"), dd))
  crit <- qchisq(1 - ALPHA, 1); choice <- "a_priori"; ref <- if (pg < ALPHA) base else -Inf
  if (ref - min(m1) > crit) { choice <- "FP1"; ref <- min(m1) }
  if (ref - min(m2) > qchisq(1 - ALPHA, if (choice == "FP1") 1 else 2)) choice <- "FP2"
  FP[[v]] <- list(apriori = b, fp1_power = best1, fp2_powers = best2, AIC = as.list(aic), choice = choice, p_group_vs_trend = pg, scale = s,
    m2ll_fp1_minus_linear = min(m1) - lin, m2ll_fp2_minus_fp1 = min(m2) - min(m1))
  spec[[v]] <- list(base = b, form = choice, powers = switch(choice, a_priori = NA, linear = 1, FP1 = best1, FP2 = best2), scale = s) }
R$fp <- FP
# build final Cox design: continuous terms take the form with the smallest AIC; binary terms unchanged
make_X <- function(df) { out <- list()
  for (b in SEL) { v <- if (b %in% BASEFORM) inv[[b]] else NA
    if (is.na(v)) { out[[b]] <- df[[b]]; next }
    sp <- spec[[v]]; if (sp$form == "a_priori") { out[[b]] <- df[[b]]; next }
    B <- fp_basis(df[[v]], sp$powers, sp$scale); for (j in seq_len(ncol(B))) out[[paste0(v, "_fp", j)]] <- B[, j] }
  as.data.frame(out) }
XD <- make_X(dev); TERMS <- names(XD); DD <- cbind(dev[c("time", "status")], XD)
fcox <- cfit(TERMS, DD); fefr <- cfit(TERMS, DD, ties = "efron")
R$cox_final <- list(terms = TERMS, coef = as.list(coef(fcox)), se = as.list(sqrt(diag(vcov(fcox)))), HR = as.list(exp(coef(fcox))),
  p = as.list(summary(fcox)$coefficients[, 5]), m2ll = m2ll(fcox), efron_coef = as.list(coef(fefr)),
  max_abs_diff_efron = max(abs(coef(fcox) - coef(fefr))))
# interactions among selected terms, screened at 1% (stricter level because of multiple testing)
pairs <- combn(SEL, 2); ip <- apply(pairs, 2, function(pr) { dd <- dev; dd$ix <- dd[[pr[1]]] * dd[[pr[2]]]; lrp(cfit(c(SEL, "ix"), dd), cfit(SEL)) })
R$interactions <- list(n_tested = ncol(pairs), n_p_lt_015 = sum(ip < .15), n_p_lt_001 = sum(ip < .01),
  smallest = data.frame(a = pairs[1, order(ip)[1:5]], b = pairs[2, order(ip)[1:5]], p = sort(ip)[1:5]))

# ---- explained variation and concordance, apparent, development ----
eta <- predict(fcox, type = "lp")
R$performance_apparent <- list(harrell = unname(concordance(fcox)$concordance), gonen_heller = gonen_heller(eta), rsD = as.list(rs_D(eta, dev)),
  R2P = var(eta) / (var(eta) + pi^2 / 6))

# ---- residuals ----
rM <- residuals(fcox, type = "martingale"); rD <- residuals(fcox, type = "deviance"); rC <- dev$status - rM
kmC <- survfit(Surv(rC, dev$status) ~ 1); R$coxsnell <- list(slope = unname(coef(lm(-log(kmC$surv[kmC$surv > 0.02]) ~ 0 + kmC$time[kmC$surv > 0.02]))))
# functional form: null-model martingale residuals against each continuous candidate
rM0 <- dev$status - predict(coxph(Surv(time, status) ~ 1, dev, ties = "breslow"), type = "expected")
# proportional hazards: scaled Schoenfeld residuals and Grambsch-Therneau tests, km and identity time scales
zk <- cox.zph(fcox, transform = "km", terms = FALSE); zi <- cox.zph(fcox, transform = "identity", terms = FALSE); zl <- cox.zph(fcox, transform = "log", terms = FALSE)
R$ph <- list(km = as.data.frame(zk$table), identity = as.data.frame(zi$table), log = as.data.frame(zl$table))
# time-dependent term x * log(t) for each term
R$tt <- sapply(TERMS, function(v) { f <- coxph(as.formula(paste("Surv(time, status) ~", paste(TERMS, collapse = " + "), "+ tt(", v, ")")), DD, ties = "breslow",
  tt = function(x, t, ...) x * log(t)); co <- summary(f)$coefficients; c(coef = co[nrow(co), 1], p = co[nrow(co), 5]) })
# influence: delta-betas, likelihood displacement (score residuals x variance), lmax
U <- residuals(fcox, type = "score"); V <- vcov(fcox); dfb <- U %*% V; LD <- rowSums((U %*% V) * U)
Bm <- U %*% V %*% t(U); lmax <- abs(eigen(Bm, symmetric = TRUE)$vectors[, 1])
top <- order(-LD)[1:5]
R$influence <- list(top_LD = data.frame(id = dev$id[top], LD = LD[top], time = dev$time[top], status = dev$status[top]),
  max_std_dfbeta = max(abs(sweep(dfb, 2, sqrt(diag(V)), "/"))),
  refit_without = lapply(top, function(i) { f <- cfit(TERMS, DD[-i, ]); round(exp(coef(f)) / exp(coef(fcox)), 3) }),
  refit_without_all5_maxHRratio = { f <- cfit(TERMS, DD[-top, ]); max(abs(log(exp(coef(f)) / exp(coef(fcox))))) })
R$influence$top_values <- dev[top, c("id", "time", "status", unique(c(intersect(names(BASEFORM), sapply(names(spec), identity)), BIN[BIN %in% SEL])))]
saveRDS(list(fcox = fcox, spec = spec, SEL = SEL, TERMS = TERMS, make_X = make_X, inv = inv), "results/main/cox_fit.rds")
write_json(R, "results/main/cox.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)

# ---- figures: Cox checking ----
pdf("results/main/fig/cox_checks.pdf", width = 10, height = 6.4); par(mfrow = c(2, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
plot(kmC$time, -log(kmC$surv), pch = 16, cex = .4, col = "#1f4e79", xlab = "Cox-Snell residual", ylab = "Cumulative hazard of residual"); abline(0, 1, lty = 2)
title("(a) Cox-Snell residuals", adj = 0, cex.main = 1)
plot(eta, rD, pch = 16, cex = .4, col = "#1f4e79", xlab = "Risk score", ylab = "Deviance residual"); lines(lowess(eta, rD), col = "#c0504d", lwd = 2); abline(h = 0, lty = 2)
title("(b) Deviance residuals vs risk score", adj = 0, cex.main = 1)
for (v in names(spec)[1:min(2, length(spec))]) { x <- dev[[v]]; plot(x, rM0, pch = 16, cex = .4, col = "grey45", log = "x", xlab = paste(LABEL[v], "(log axis)"), ylab = "Null-model martingale residual")
  lines(lowess(log(x), rM0)$x |> exp(), lowess(log(x), rM0)$y, col = "#c0504d", lwd = 2); title(sprintf("(%s) Functional form: %s", letters[2 + which(names(spec) == v)], LABEL[v]), adj = 0, cex.main = 1) }
k <- which.min(zk$table[-nrow(zk$table), "p"]); plot(zk[k], resid = TRUE, se = TRUE, col = "#c0504d", lwd = 2, xlab = "Time (KM scale)")
title(sprintf("(e) Scaled Schoenfeld: %s (P=%.3f)", TERMS[k], zk$table[k, "p"]), adj = 0, cex.main = 1)
plot(LD, pch = 16, cex = .45, col = "#1f4e79", xlab = "Patient index", ylab = "Likelihood displacement"); text(top, LD[top], dev$id[top], pos = 3, cex = .7)
title("(f) Influence on the whole set", adj = 0, cex.main = 1); dev.off()
pdf("results/main/fig/cox_functional_form.pdf", width = 10, height = 6.4); par(mfrow = c(3, 3), mar = c(4, 4, 1.8, 1), cex = .75)
for (v in names(BASEFORM)) { x <- dev[[v]]; lg <- v %in% c("afp", "bili", "cr"); xx <- if (lg) log(x) else x
  plot(xx, rM0, pch = 16, cex = .35, col = "grey50", xlab = if (lg) paste("log", LABEL[v]) else LABEL[v], ylab = "Martingale residual (null)")
  lo <- lowess(xx, rM0); lines(lo, col = "#c0504d", lwd = 2); abline(h = 0, lty = 3) }
dev.off()
cat("selected:", SEL, "\nterms:", TERMS, "\n"); print(round(summary(fcox)$coefficients, 4)); print(zk$table); str(R$fp); print(R$six_predictor$p_lr_each); print(R$lasso)
