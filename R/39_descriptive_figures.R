# 39_descriptive_figures.R : descriptive figures of the analysis cohort (no model fitting)
#   fig/cohort.pdf     : (a) patients by year of first TACE, (b) case mix by year, (c) number of TACE sessions by cohort
#   fig/predictors.pdf : (a) AFP distribution, (b) Spearman correlations of continuous candidates, (c) missing values,
#                        (d-f) Kaplan-Meier overall survival by quartiles of AFP, tumor size and albumin (development cohort)
#   descriptive.json   : every number shown in the figures or quoted in the text
suppressMessages({library(survival); library(jsonlite); library(readxl)}); source("R/utils_data.R")
dir.create("results/main/fig", showWarnings = FALSE, recursive = TRUE)
d <- raw_analysis()
raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
MO <- 30.4375; tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
keep <- as.numeric(endd - tace) / MO > 0; raw <- raw[keep, ]; stopifnot(nrow(raw) == nrow(d))
d$bclcB <- as.integer(raw[["BCLC (2022)"]] == 2); d$albi23 <- as.integer(raw$ALBI >= 2)
d$sessions <- suppressWarnings(as.numeric(raw[["number of Tace sessions"]]))
d$afp <- exp(d$lafp); d$bili <- exp(d$lbili); d$cr <- exp(d$lcr)
BL <- "#1f4e79"; RD <- "#c0504d"; GR <- "#4f8a3c"; OR <- "#d08c1f"; GY <- "grey35"
J <- list()

# ---------------- Figure: cohort over calendar time ----------------
yrs <- sort(unique(d$year)); ny <- table(factor(d$year, levels = yrs))
J$year_counts <- as.list(setNames(as.integer(ny), yrs))
big <- yrs[ny >= 30]                                  # years with at least 30 patients for proportions
mix <- sapply(big, function(y) { s <- d[d$year == y, ]; 100 * c(BCLC_B = mean(s$bclcB), ALBI_2_3 = mean(s$albi23),
  DAA = mean(s$daa, na.rm = TRUE), Diabetes = mean(s$dm, na.rm = TRUE), Ascites = mean(s$ascites)) })
colnames(mix) <- big; J$case_mix_pct <- lapply(as.data.frame(t(mix)), function(v) as.list(setNames(round(v, 1), big)))
J$case_mix_years_excluded <- as.list(setNames(as.integer(ny[ny < 30]), yrs[ny < 30]))
J$case_mix_by_cohort <- lapply(split(d, d$period), function(s) round(100 * c(BCLC_B = mean(s$bclcB), ALBI_2_3 = mean(s$albi23),
  DAA = mean(s$daa, na.rm = TRUE), Diabetes = mean(s$dm, na.rm = TRUE), Ascites = mean(s$ascites)), 1))
sl <- c(1:4, 5); lab <- c("1", "2", "3", "4", "≥5")
sp <- sapply(c("dev", "val"), function(p) { s <- d$sessions[d$period == p & !is.na(d$sessions)]
  100 * c(mean(s == 1), mean(s == 2), mean(s == 3), mean(s == 4), mean(s >= 5)) }); rownames(sp) <- lab
J$sessions_pct <- lapply(as.data.frame(sp), function(v) as.list(setNames(round(v, 1), lab)))
J$sessions_median <- as.list(tapply(d$sessions, d$period, median, na.rm = TRUE))
J$sessions_wilcox_p <- wilcox.test(sessions ~ period, data = d)$p.value

cairo_pdf("results/main/fig/cohort.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
bp <- barplot(as.numeric(ny), names.arg = yrs, col = ifelse(yrs < 2021, BL, RD), border = NA, ylim = c(0, max(ny) * 1.15),
  ylab = "Patients", xlab = "Year of first TACE", las = 2, cex.names = .85)
text(bp, as.numeric(ny), as.numeric(ny), pos = 3, cex = .75, xpd = TRUE)
legend("topleft", c("Development", "Validation"), fill = c(BL, RD), border = NA, bty = "n", cex = .85)
title("(a) Patients by year of first TACE", adj = 0, cex.main = 1)
cl <- c(BL, RD, GR, OR, GY); pc <- c(16, 15, 17, 18, 1)
matplot(big, t(mix), type = "o", lty = 1, lwd = 1.8, pch = pc, col = cl, ylim = c(0, 125), yaxt = "n", xlab = "Year of first TACE",
  ylab = "Patients (%)", xaxt = "n"); axis(1, at = big, labels = big, cex.axis = .85, las = 2); axis(2, at = seq(0, 100, 20))
abline(v = 2020.5, lty = 3, col = "grey50"); text(2020.55, 102, "validation", adj = 0, cex = .7, col = "grey40")
legend("topleft", c("BCLC B", "ALBI grade 2-3", "Prior DAA", "Diabetes", "Ascites"), col = cl, pch = pc, lty = 1, bty = "n", cex = .72, ncol = 3, x.intersp = .6)
title("(b) Case mix by year", adj = 0, cex.main = 1)
barplot(t(sp), beside = TRUE, col = c(BL, RD), border = NA, names.arg = lab, ylim = c(0, max(sp) * 1.15),
  xlab = "Number of TACE sessions", ylab = "Patients (%)", legend.text = c("Development", "Validation"),
  args.legend = list(bty = "n", border = NA, cex = .85))
title("(c) TACE sessions", adj = 0, cex.main = 1); dev.off()

# ---------------- Figure: predictors ----------------
cont <- c(Age = "age", AFP = "afp", Albumin = "alb", Bilirubin = "bili", INR = "inr", Creatinine = "cr",
  Platelets = "plt", Hemoglobin = "hgb", `Tumor size` = "size")
R <- cor(d[cont], method = "spearman", use = "pairwise.complete.obs"); dimnames(R) <- list(names(cont), names(cont))
J$spearman <- round(R, 3); off <- R; off[upper.tri(off, diag = TRUE)] <- NA
J$spearman_max_abs <- max(abs(off), na.rm = TRUE); w <- which(abs(off) == J$spearman_max_abs, arr.ind = TRUE)[1, ]
J$spearman_max_pair <- c(rownames(R)[w[1]], colnames(R)[w[2]])
J$afp <- list(median = median(d$afp), min = min(d$afp), max = max(d$afp), q = quantile(d$afp, c(.25, .75)),
  skew_raw = mean((d$afp - mean(d$afp))^3) / sd(d$afp)^3, skew_log = mean((d$lafp - mean(d$lafp))^3) / sd(d$lafp)^3)
mv <- c(Platelets = "plt", Hemoglobin = "hgb", Hypertension = "htn", Smoking = "smoking", Diabetes = "dm", `Prior DAA` = "daa")
miss <- sapply(c("dev", "val"), function(p) sapply(mv, function(v) 100 * mean(is.na(d[d$period == p, v]))))
J$missing_pct <- lapply(as.data.frame(miss), function(v) as.list(setNames(round(v, 1), names(mv))))
J$n_complete_case <- as.list(tapply(complete.cases(d[POOL]), d$period, sum))

dv <- d[d$period == "dev", ]
kmq <- function(x, nm, rev = FALSE) {
  q <- quantile(x, c(.25, .5, .75)); g <- cut(x, c(-Inf, q, Inf), labels = paste0("Q", 1:4))
  f <- survfit(Surv(time, status) ~ g, data = dv); md <- summary(f)$table[, "median"]
  tr <- survdiff(Surv(time, status) ~ g, data = dv)
  sc <- coxph(Surv(time, status) ~ as.numeric(g), data = dv)          # test for trend across ordered quartiles
  list(f = f, cuts = q, median = setNames(as.numeric(md), paste0("Q", 1:4)), n = as.integer(table(g)),
    p_logrank = 1 - pchisq(tr$chisq, 3), p_trend = summary(sc)$sctest[["pvalue"]]) }
K <- list(AFP = kmq(dv$afp), `Tumor size` = kmq(dv$size), Albumin = kmq(dv$alb))
J$km_quartiles <- lapply(K, function(k) list(cuts = round(k$cuts, 2), n = k$n, median_months = round(k$median, 1),
  p_logrank = k$p_logrank, p_trend = k$p_trend))

cairo_pdf("results/main/fig/predictors.pdf", width = 10, height = 6.6)
layout(matrix(1:6, 2, byrow = TRUE)); par(mar = c(4, 4.4, 2.2, 1), cex = .8)
h <- hist(log10(d$afp), breaks = 40, plot = FALSE)
plot(h, col = BL, border = "white", main = "", xaxt = "n", xlab = "AFP (ng/mL, log axis)", ylab = "Patients")
axis(1, at = 0:5, labels = c("1", "10", "100", "1,000", "10,000", "100,000"), cex.axis = .85)
abline(v = log10(median(d$afp)), lty = 2, col = RD); legend("topright", sprintf("Median %.0f ng/mL", median(d$afp)), lty = 2, col = RD, bty = "n", cex = .8)
title("(a) AFP spans five orders of magnitude", adj = 0, cex.main = 1)
pal <- colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(41); k <- nrow(R)
par(mar = c(5.2, 5.6, 2.2, 1))
Rp <- R; diag(Rp) <- NA; image(1:k, 1:k, t(Rp[k:1, ]), col = pal, zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "")
axis(1, 1:k, colnames(R), las = 2, cex.axis = .72, tick = FALSE); axis(2, 1:k, rev(rownames(R)), las = 1, cex.axis = .72, tick = FALSE)
for (i in 1:k) for (j in 1:k) if (i != j) text(j, k - i + 1, sprintf("%.2f", R[i, j]), cex = .55, col = ifelse(abs(R[i, j]) > .5, "white", "black"))
title("(b) Spearman correlations", adj = 0, cex.main = 1)
par(mar = c(4, 6.4, 2.2, 1))
barplot(t(miss[nrow(miss):1, ]), beside = TRUE, horiz = TRUE, col = c(BL, RD), border = NA, las = 1, cex.names = .8,
  xlab = "Missing values (%)", xlim = c(0, max(miss) * 1.2), legend.text = c("Development", "Validation"),
  args.legend = list(x = "bottomright", bty = "n", border = NA, cex = .8))
title("(c) Missing values", adj = 0, cex.main = 1)
par(mar = c(4, 4.4, 2.2, 1)); qc <- c(BL, "#6a9bc3", OR, RD)
unit <- c(AFP = "ng/mL", `Tumor size` = "cm", Albumin = "g/dL"); fmt <- c(AFP = "%.0f", `Tumor size` = "%.1f", Albumin = "%.1f")
for (nm in names(K)) { k1 <- K[[nm]]; cu <- sprintf(fmt[nm], k1$cuts)
  lg <- c(paste0("≤", cu[1]), paste0(cu[1], "–", cu[2]), paste0(cu[2], "–", cu[3]), paste0(">", cu[3]))
  plot(k1$f, col = qc, lwd = 1.8, conf.int = FALSE, xlim = c(0, 60), xlab = "Months since first TACE", ylab = "Overall survival", mark.time = FALSE)
  legend("topright", paste0(lg, " (", k1$n, ")"), col = qc, lwd = 2, bty = "n", cex = .75, title = paste0(nm, " (", unit[nm], ")"))
  mtext(sprintf("Trend P %s", ifelse(k1$p_trend < .001, "< 0.001", sprintf("= %.3f", k1$p_trend))), side = 1, line = -1.3, adj = .04, cex = .6)
  title(sprintf("(%s) %s quartiles, development", letters[3 + match(nm, names(K))], nm), adj = 0, cex.main = 1) }
dev.off()
write_json(J, "results/main/descriptive.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("descriptive figures done\n"); str(J[c("year_counts", "case_mix_by_cohort", "sessions_median", "sessions_wilcox_p", "spearman_max_abs", "spearman_max_pair", "km_quartiles", "n_complete_case")])
