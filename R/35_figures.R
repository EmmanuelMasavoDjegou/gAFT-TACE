# 35_figures.R : redraws the exploratory group plots (from saved fits, no refitting) and the AFP functional-form figure
suppressMessages(library(jsonlite)); source("R/utils_models.R")
PF <- readRDS("results/main/param_fits.rds"); gq <- PF$gq; PC <- readRDS("results/main/param_checks.rds"); ga <- PC$ga
CX <- readRDS("results/main/cox_fit.rds"); dev <- readRDS("data/_imputed_main.rds")$dev
pdf("results/main/fig/group_plots.pdf", width = 10, height = 3.5); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
cols <- c("#1f4e79", "#c0504d", "#4f8a3c", "#8064a2", "#f79646", "#4bacc6", "#7f7f7f"); nm <- c("Multiple tumors", "Varices", "Smoking", "Diabetes", "AFP > median", "Size > median", "Albumin < median")
rng <- range(unlist(lapply(gq, `[[`, "dPH"))); plot(NA, xlim = c(3, 48), ylim = rng, xlab = "Months since first TACE", ylab = "Difference in log cumulative hazard")
for (k in seq_along(gq)) lines(gq[[k]]$t, gq[[k]]$dPH, col = cols[k], lwd = 2); abline(h = 0, lty = 3); title("(a) PH: horizontal if proportional", adj = 0, cex.main = 1)
rng <- range(c(0, unlist(lapply(gq, function(z) c(z$q0, z$q1))))); plot(NA, xlim = rng, ylim = rng, xlab = "Percentile, reference group (months)", ylab = "Percentile, index group (months)")
for (k in seq_along(gq)) { points(gq[[k]]$q0, gq[[k]]$q1, col = cols[k], pch = 16, cex = .7); abline(0, gq[[k]]$qq_slope, col = cols[k], lty = 2) }
abline(0, 1, lty = 3); legend("topleft", nm, col = cols, pch = 16, bty = "n", cex = .72); title("(b) AFT: straight line through origin", adj = 0, cex.main = 1)
rng <- range(unlist(lapply(gq, `[[`, "dPO"))); plot(NA, xlim = c(3, 48), ylim = rng, xlab = "Months since first TACE", ylab = "Difference in log odds of survival")
for (k in seq_along(gq)) lines(gq[[k]]$t, gq[[k]]$dPO, col = cols[k], lwd = 2); abline(h = 0, lty = 3); title("(c) PO: horizontal if proportional odds", adj = 0, cex.main = 1); dev.off()
# AFP functional form in the gamma AFT model: log time ratio relative to the development median AFP, with pointwise 95% CI
sp <- CX$spec$afp; a <- seq(quantile(dev$afp, .01), quantile(dev$afp, .99), length.out = 300); a0 <- median(dev$afp)
B <- fp_basis(a, sp$powers, sp$scale); B0 <- fp_basis(a0, sp$powers, sp$scale); D <- sweep(B, 2, B0)
ix <- match(c("afp_fp1", "afp_fp2"), names(ga$par)); est <- D %*% ga$par[ix]; se <- sqrt(rowSums((D %*% ga$V[ix, ix]) * D))
lin <- coef(lm(est ~ log(a)))
pdf("results/main/fig/afp_form.pdf", width = 4.8, height = 3.6); par(mar = c(4, 4.2, 1, 1), cex = .85)
plot(a, exp(est), log = "xy", type = "l", lwd = 2, col = "#1f4e79", ylim = range(exp(c(est - 1.96 * se, est + 1.96 * se))), xlab = "AFP (ng/mL, log axis)", ylab = "Time ratio vs median AFP (log axis)")
polygon(c(a, rev(a)), exp(c(est - 1.96 * se, rev(est + 1.96 * se))), col = adjustcolor("#1f4e79", .15), border = NA); abline(h = 1, lty = 3); abline(v = a0, lty = 3, col = "grey50")
lines(a, exp(lin[1] + lin[2] * log(a)), lty = 2, col = "#c0504d"); legend("bottomleft", c("FP2 (powers -0.5, 0)", "Best straight line in log AFP"), col = c("#1f4e79", "#c0504d"), lty = 1:2, bty = "n", cex = .8); dev.off()
tr <- function(x) exp((fp_basis(x, sp$powers, sp$scale) - B0) %*% ga$par[ix])
write_json(list(afp_median = a0, TR_at = setNames(as.list(sapply(c(2, 10, 100, 1000, 10000), tr)), c("2", "10", "100", "1000", "10000"))), "results/main/afp_form.json", auto_unbox = TRUE, digits = 5)
cat("figures done\n"); print(sapply(c(2, 10, 100, 1000, 10000), tr)); print(a0)
