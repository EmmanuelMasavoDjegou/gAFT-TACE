# 20_paper_tables_v3.R : LaTeX table bodies for the revised manuscript (development-only pAFT-TACE)
suppressMessages(library(jsonlite)); TD <- "../latex/tables"; L <- function(f) file.path("results/leakfree", f)
f1 <- function(x) formatC(x, format = "f", digits = 1); f2 <- function(x) formatC(x, format = "f", digits = 2); f3 <- function(x) formatC(x, format = "f", digits = 3)
mn <- function(s) gsub("-", "$-$", s, fixed = TRUE)
k1 <- function(x) mn(f1(1000 * x))
V <- read.csv(L("validation_leakage_free.csv")); NR <- fromJSON(L("nested_rolling.json")); PO <- fromJSON(L("primary_outputs.json"))
W <- read.csv(L("rolling_reselected.csv"))

# ---- Table 3: replication; pAFT-TACE row and the validation-cohort pALBI value replaced by leakage-free versions ----
rep <- readLines(file.path(TD, "p_replication.tex"))
i <- grep("^pALBI", rep); x <- strsplit(rep[i], " & ")[[1]]; x[7] <- f1(PO$pALBI_val_leakfree[1]); x[8] <- f3(PO$pALBI_val_leakfree[2]); rep[i] <- paste(x, collapse = " & ")
i <- grep("pAFT-TACE", rep); nc <- NR$nested_cv; v <- V[V$model == "pAFT-TACE (development-only)", ]
rep[i] <- sprintf("\\textbf{pAFT-TACE}$^{d}$ & -- & %s & %s & %s & -- & %s & %s & -- \\\\", f1(nc[1, 1]), formatC(round(nc[1, 2]), format = "d"), f3(nc[1, 3]), f1(v$LRT), f3(v$C12))
writeLines(rep, file.path(TD, "p_replication_v3.tex"))

# ---- Table 5: validation (development-only model, sensitivity specifications, exploratory model) ----
lab <- c(`mHAP-III, published predictions` = "mHAP-III, published", `mHAP-III, local Cox baseline` = "mHAP-III, local Cox baseline",
  `pAFT-TACE (development-only)` = "\\textbf{pAFT-TACE}", `Sensitivity: BIC selection` = "\\quad BIC selection$^{e}$",
  `Sensitivity: lognormal imposed` = "\\quad Lognormal imposed$^{e}$", `Exploratory 7-predictor lognormal` = "Exploratory 7-predictor model$^{f}$")
ci <- function(e, lo, hi) if (is.na(e)) "ref." else sprintf("%s (%s, %s)", k1(e), k1(lo), k1(hi))
rows <- sapply(seq_len(nrow(V)), function(j) { z <- V[j, ]
  sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\", lab[z$model], f3(z$C12), f3(z$Brier12), ci(z$d12, z$d12_lo, z$d12_hi), f3(z$Brier36), ci(z$d36, z$d36_lo, z$d36_hi),
          f2(z$OE12), f2(z$slope12), f2(z$OE36), f2(z$slope36)) })
rows <- append(rows, "\\midrule", after = 5)
writeLines(rows, file.path(TD, "p_primary_v3.tex"))

# ---- Table 6: rolling validation with the whole procedure repeated in each window ----
abbr <- c(hgb = "Hb", varices = "Var", lcr = "Cr", daa = "DAA", dm = "DM", smoking = "Smk", plt = "Plt", htn = "HTN", inr = "INR", ascites = "Asc", childB = "CP-B", age = "Age", male = "Male", ps1 = "PS")
sel <- sapply(strsplit(W$vars, "+", fixed = TRUE), function(v) paste(abbr[sort(v)], collapse = ", "))
se1 <- function(e, s) sprintf("%s (%s)", k1(e), f1(1000 * s))
rr <- sprintf("%s & %d & %d (%d) & %s & %s & %s & %s & %s & %s \\\\", W$window, W$n_dev, W$n_val, W$deaths_val, sel, f3(W$IBS_sel), f3(W$IBS_mhap),
  se1(W$d_sel_local, W$se_sel_local), se1(W$d_sel_recal, W$se_sel_recal), paste(k1(W$d_pub12), "/", k1(W$d_pub36)))
pl <- function(x) sprintf("%s (%s, %s)", k1(x[1]), k1(x[2]), k1(x[3]))
db <- NR$rolling_dependence_bootstrap
rr <- c(rr, "\\midrule",
  sprintf("Pooled (RE)$^{g}$ & & & & & & %s & %s & %s / %s \\\\", pl(NR$rolling_sel_local), pl(NR$rolling_sel_recal), k1(NR$rolling_sel_pub12[1]), k1(NR$rolling_sel_pub36[1])),
  sprintf("Pooled (bootstrap)$^{h}$ & & & & & & %s & & \\\\", pl(c(db$point$sel, db$sel[1], db$sel[2]))))
rr <- gsub("\\(\\$-", "(\\$-", rr); writeLines(rr, file.path(TD, "rolling_v3.tex"))

# ---- Table 7: additions suggested by ITA.LI.CA, pAFT-TACE column from the development-only specification ----
ad <- readLines(file.path(TD, "additions.tex"))
ad[1] <- sub("LRT 0.002, \\$p=0.97\\$", sprintf("LRT %s, $p=%s$", f2(PO$add_age_to_paft[1]), f2(PO$add_age_to_paft[2])), ad[1])
ad <- sub("LRT 44.4, \\$p<0.001\\$", sprintf("LRT %s, $p<0.001$", f1(PO$add_response_to_paft[2])), ad)
writeLines(ad, file.path(TD, "additions_v3.tex"))
cat(readLines(file.path(TD, "p_replication_v3.tex")), sep = "\n"); cat(rows, sep = "\n"); cat(rr, sep = "\n"); cat(ad, sep = "\n")
