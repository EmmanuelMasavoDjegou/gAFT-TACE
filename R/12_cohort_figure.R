# 12_cohort_figure.R : descriptive overview of the analytic cohort (n = 1,006), adapted from the exploratory data analysis
#   fig0_cohort_overview.pdf : (A) first TACE by year and cohort; (B) case mix by year; (C) overall survival by cohort;
#                              (D) AFP distribution; (E) correlations among baseline measurements; (F) missing values
suppressMessages({library(readxl); library(survival); library(jsonlite)})
FD <- "results/figures"; BLUE <- "#2e6f9e"; RED <- "#d1495b"; GREY <- "#6b6b6b"; GOLD <- "#e9a23b"
raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
d <- read.csv("data/analysis.csv")
MO <- 30.4375; tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
keep <- as.numeric(endd - tace) / MO > 0; r <- raw[keep, ]; stopifnot(nrow(r) == nrow(d))
d$year <- as.integer(format(tace[keep], "%Y"))
par0 <- function(...) par(las = 1, bty = "l", mgp = c(2.3, 0.6, 0), tcl = -0.3, cex.axis = 0.85, cex.lab = 0.95, cex.main = 1, font.main = 1, ...)
panel <- function(lab) mtext(lab, side = 3, line = 0.4, adj = -0.2, font = 2, cex = 1)
S <- list()

pdf(file.path(FD, "fig0_cohort_overview.pdf"), 7.4, 9.2); par(mfrow = c(3, 2)); par0(mar = c(3.9, 4.3, 2.3, 1))
# (A) first TACE by year, coloured by cohort
tab <- table(factor(d$year, 2014:2023)); cols <- ifelse(as.integer(names(tab)) < 2021, BLUE, RED)
bp <- barplot(tab, col = cols, border = NA, ylim = c(0, max(tab) * 1.18), xlab = "Year of first TACE", ylab = "Patients", main = "Patients by year of first TACE", cex.names = 0.8)
text(bp, tab, tab, pos = 3, cex = 0.75, xpd = TRUE)
legend("topleft", c("Development (2014-2020)", "Validation (2021-2023)"), fill = c(BLUE, RED), border = NA, bty = "n", cex = 0.8); panel("A")
S$per_year <- as.list(tab)
# (B) case mix by year (2023, n = 7, pooled with 2022)
yy <- pmin(d$year, 2022); yrs <- 2014:2022
pb <- sapply(yrs, function(y) 100 * mean(r[["BCLC (2022)"]][yy == y] == 2))
pa <- sapply(yrs, function(y) 100 * mean(r$ALBI[yy == y] >= 2))
pm <- sapply(yrs, function(y) 100 * mean(d$multi[yy == y] == 1))
plot(yrs, pa, type = "o", pch = 15, col = BLUE, lwd = 2, ylim = c(0, 100), xlab = "Year of first TACE", ylab = "Patients (%)", main = "Case mix by year", xaxt = "n")
axis(1, yrs, c(2014:2021, "2022-23"), cex.axis = 0.75)
lines(yrs, pm, type = "o", pch = 17, col = GOLD, lwd = 2); lines(yrs, pb, type = "o", pch = 19, col = RED, lwd = 2)
abline(v = 2020.5, lty = 3, col = GREY)
legend("bottomleft", c("ALBI grade 2 or 3", "Multiple tumors", "BCLC stage B"), col = c(BLUE, GOLD, RED), pch = c(15, 17, 19), lwd = 2, bty = "n", cex = 0.78, ncol = 2); panel("B")
S$albi2 <- round(pa, 3); S$multi <- round(pm, 3); S$bclcB <- round(pb, 3)
# (C) overall survival by cohort
km <- survfit(Surv(time, status) ~ period, d)
plot(km, col = c(BLUE, RED), lwd = 2, conf.int = FALSE, xlim = c(0, 72), xaxt = "n", xlab = "Months since first TACE", ylab = "Overall survival", main = "Overall survival by cohort")
axis(1, seq(0, 72, 12)); med <- summary(km)$table[, "median"]
legend("topright", sprintf("%s: median %.1f months", c("Development", "Validation"), med), col = c(BLUE, RED), lwd = 2, bty = "n", cex = 0.8); panel("C")
S$median_os <- as.list(setNames(round(med, 1), c("dev", "val"))); S$logrank_p <- 1 - pchisq(survdiff(Surv(time, status) ~ period, d)$chisq, 1)
# (D) AFP on a log scale
afp <- exp(d$lafp); br <- seq(floor(log10(min(afp))), ceiling(log10(max(afp))), by = 0.25)
h <- hist(log10(afp), breaks = br, plot = FALSE)
plot(h, col = adjustcolor(BLUE, 0.75), border = "white", main = "Alpha-fetoprotein (AFP)", xlab = "AFP, ng/mL (log scale)", ylab = "Patients", xaxt = "n")
axis(1, -1:6, c("0.1", "1", "10", "100", "1,000", "10^4", "10^5", "10^6"), cex.axis = 0.8)
abline(v = log10(median(afp)), lty = 2, col = RED, lwd = 1.5)
legend("topright", sprintf("Median %.0f ng/mL\nRange %.1f to %s", median(afp), min(afp), format(round(max(afp)), big.mark = ",")), lty = 2, col = RED, bty = "n", cex = 0.8); panel("D")
S$afp <- c(median = median(afp), min = min(afp), max = max(afp))
# (E) Spearman correlations among baseline measurements (available cases)
vars <- c(Age = "Age", AFP = "AFP", `Tumor size` = "Tumor size", Albumin = "Alb", Bilirubin = "Total Bilirubin", INR = "INR", Platelets = "Plt", Hemoglobin = "hgb", Creatinine = "cr")
M <- cor(sapply(vars, function(v) r[[v]]), method = "spearman", use = "pairwise.complete.obs"); k <- ncol(M)
pal <- colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(41); par(mar = c(5.2, 6.2, 2.3, 1))
image(1:k, 1:k, M[, k:1], col = pal, zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "", main = "Correlations among baseline measurements")
for (i in 1:k) for (j in 1:k) if (i != (k - j + 1)) text(i, j, sprintf("%.2f", M[i, k - j + 1]), cex = 0.6, col = ifelse(abs(M[i, k - j + 1]) > 0.3, "white", "black"))
axis(1, 1:k, names(vars), las = 2, cex.axis = 0.75, tick = FALSE); axis(2, 1:k, rev(names(vars)), las = 1, cex.axis = 0.75, tick = FALSE); panel("E")
S$cor <- list(bili_plt = M["Bilirubin", "Platelets"], bili_alb = M["Bilirubin", "Albumin"], inr_plt = M["INR", "Platelets"], size_plt = M["Tumor size", "Platelets"], max_abs_offdiag = max(abs(M[upper.tri(M)])))
# (F) missing values among baseline fields
par0(mar = c(3.9, 8.2, 2.3, 2.5))
fields <- c(GGT = "GGT", `Alkaline phosphatase` = "Alkaline Phosphatase", AST = "AST", ALT = "ALT", Obesity = "Obesity", `Number of lesions` = "No of lesions",
            Hemoglobin = "hgb", Platelets = "Plt", Diabetes = "DM", `Prior DAA` = "DAA", AFP = "AFP", Albumin = "Alb", Bilirubin = "Total Bilirubin", `Tumor size` = "Tumor size", Varices = "Varices", Ascites = "Ascites")
miss <- sapply(fields, function(f) 100 * mean(is.na(r[[f]]))); miss <- rev(miss)
aftvars <- c("AFP", "Albumin", "Bilirubin", "Tumor size", "Varices", "Ascites")
mc <- ifelse(names(miss) %in% aftvars, RED, ifelse(miss > 50, GREY, BLUE))
b <- barplot(miss, horiz = TRUE, col = mc, border = NA, xlim = c(0, 105), las = 1, cex.names = 0.75, xlab = "Patients with missing values (%)", main = "Missing values in baseline fields")
text(miss, b, sprintf("%.0f%%", miss), pos = 4, cex = 0.7, xpd = TRUE)
legend("bottomright", c("pAFT-TACE predictor", "Imputed or used elsewhere", "Not used (mostly missing)"), fill = c(RED, BLUE, GREY), border = NA, bty = "n", cex = 0.75); panel("F")
S$missing <- as.list(round(rev(miss), 1))
dev.off()
write_json(S, "results/tables/cohort_overview.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
str(S)
