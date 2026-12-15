# 06_figure.R : forest plot of the validation IBS difference vs published mHAP-III (all models)
a <- read.csv("results/all_models.csv"); a <- a[a$model != "REF_mHAP3_cox", ]
a <- a[order(a$dIBS), ]; fam <- sub("_.*", "", a$model)
col <- c(REF = "#666666", PAR = "#257de0", SEMI = "#00a37a", BAYES = "#8a5cd1", ML = "#c9a227", DEEP = "#e0573a", ENS = "#111111")[fam]
for (dev in c("pdf", "png")) {
  if (dev == "pdf") pdf("results/figures/forest_IBS.pdf", 8, 11) else png("results/figures/forest_IBS.png", 8, 11, units = "in", res = 130)
  par(mar = c(5, 15, 2, 2), las = 1)
  n <- nrow(a); plot(a$dIBS, 1:n, xlim = range(c(a$dIBS_lo, a$dIBS_hi)), yaxt = "n", pch = 16, col = col, ylab = "",
       xlab = "Change in integrated Brier score vs published mHAP-III\n(3-36 months; negative = better; 2021-2023 patients)")
  segments(a$dIBS_lo, 1:n, a$dIBS_hi, 1:n, col = col); abline(v = 0, lty = 2)
  axis(2, 1:n, gsub("_", " ", a$model), cex.axis = .62, tick = FALSE)
  legend("bottomright", names(c(REF=1,PAR=1,SEMI=1,BAYES=1,ML=1,DEEP=1,ENS=1)), col = c("#666666","#257de0","#00a37a","#8a5cd1","#c9a227","#e0573a","#111111"), pch = 16, cex = .75, bty = "n",
         title = "Family")
  dev.off() }
