# 09_paper_tables.R : LaTeX table bodies (rows only) for the manuscript, written to ../latex/tables
suppressMessages({library(survival); library(jsonlite)})
TD <- "../latex/tables"; dir.create(TD, showWarnings = FALSE, recursive = TRUE)
W <- function(x, f) writeLines(x, file.path(TD, f))
f2 <- function(x, k = 2) sub("^-", "$-$", formatC(x, format = "f", digits = k)); f3 <- function(x) f2(x, 3)
pf <- function(p) ifelse(p < 0.001, "$<$0.001", f3(p))
d <- read.csv("data/analysis.csv"); d$afp <- exp(d$lafp); d$bili <- exp(d$lbili)
S <- fromJSON("results/aft_tace/summary.json")

# ---- Table 1: baseline characteristics ----
mq <- function(x) sprintf("%s (%s--%s)", f2(median(x), 1), f2(quantile(x, .25), 1), f2(quantile(x, .75), 1))
mqa <- function(x) sprintf("%s (%s--%s)", format(round(median(x)), big.mark = ","), format(round(quantile(x, .25)), big.mark = ","), format(round(quantile(x, .75)), big.mark = ","))
np <- function(x) sprintf("%d (%s)", sum(x), f2(100 * mean(x), 1))
fu <- function(x) { k <- summary(survfit(Surv(time, 1 - status) ~ 1, x))$table; f2(k["median"], 1) }
ms <- function(x) { k <- summary(survfit(Surv(time, status) ~ 1, x))$table; sprintf("%s (%s--%s)", f2(k["median"], 1), f2(k["0.95LCL"], 1), f2(k["0.95UCL"], 1)) }
G <- list(d, d[d$period == "dev", ], d[d$period == "val", ])
row <- function(lab, fun) paste(lab, "&", paste(sapply(G, fun), collapse = " & "), "\\\\")
W(c(row("Patients, $n$", function(x) format(nrow(x), big.mark = ",")),
    row("Age, years", function(x) mq(x$age)), row("Male sex", function(x) np(x$male == 1)),
    row("ECOG PS $\\geq$1", function(x) np(x$ps1 == 1)), row("Child--Pugh class B", function(x) np(x$childB == 1)),
    "\\multicolumn{4}{@{}l}{\\textit{pAFT-TACE predictors}}\\\\",
    row("\\quad AFP, ng/mL", function(x) mqa(x$afp)), row("\\quad Albumin, g/dL", function(x) mq(x$alb)),
    row("\\quad Total bilirubin, mg/dL", function(x) mq(x$bili)), row("\\quad Largest tumor diameter, cm", function(x) mq(x$size)),
    row("\\quad Multiple tumors", function(x) np(x$multi == 1)), row("\\quad Varices", function(x) np(x$varices == 1)),
    row("\\quad Ascites", function(x) np(x$ascites == 1)),
    "\\midrule",
    row("Deaths", function(x) np(x$status == 1)), row("Median survival, months (95\\% CI)", ms),
    row("Median follow-up, months$^{a}$", fu)), "table1.tex")

# ---- Table 2: error distribution ----
dt <- read.csv("results/aft_tace/distribution_choice.csv")
dt$lab <- c(exponential = "Exponential", weibull = "Weibull", lognormal = "Lognormal", loglogistic = "Log-logistic", `generalized gamma` = "Generalized gamma")[dt$distribution]
dt <- dt[order(dt$AIC), ]
W(sprintf("%s & %d & %s & %s & %s \\\\", dt$lab, dt$k, f2(dt$loglik, 1), f2(dt$AIC, 1),
          ifelse(is.na(dt$p_vs_gg), "--", ifelse(dt$p_vs_gg < 0.001, "$<$0.001", f3(dt$p_vs_gg)))), "distribution.tex")

# ---- Table 3: time ratios ----
tr <- read.csv("results/aft_tace/time_ratios.csv")
a <- tr[tr$fit == "development", ]; b <- tr[tr$fit == "all", ]
W(sprintf("%s & %s (%s--%s) & %s & %s (%s--%s) \\\\", a$predictor, f2(a$TR), f2(a$lo), f2(a$hi), pf(a$p), f2(b$TR), f2(b$lo), f2(b$hi)), "time_ratios.tex")

# ---- Table 4: temporal validation against mHAP-III ----
v <- read.csv("results/aft_tace/validation.csv"); au <- read.csv("results/aft_tace/validation_auc.csv")
auc24 <- au[au$times == 24, ]; v$AUC24 <- auc24$AUC[match(v$model, auc24$model)]
lab <- c(`mHAP-III (published, Cox)` = "mHAP-III (published)", `mHAP-III, AFT-recalibrated` = "mHAP-III, AFT-recalibrated$^{b}$",
         `Cox, 7 variables` = "Cox, same 7 predictors", `AFT-TACE` = "\\textbf{pAFT-TACE}", `Super learner (Stage 1 primary)` = "Super learner (Stage 1 primary)$^{c}$",
         `Sensitivity: log-logistic errors` = "\\quad \\aft, log-logistic errors", `Sensitivity: generalized gamma errors` = "\\quad \\aft, gen.\\ gamma errors",
         `Sensitivity: without varices` = "\\quad \\aft{} without varices")
v <- rbind(v[1:5, ], v[6:8, ]); hdr <- "\\multicolumn{8}{@{}l}{\\textit{Sensitivity analyses of \\aft}}\\\\"
rows_v <- sprintf("%s & %s (%s--%s) & %s & %s & %s & %s & %s & %s \\\\", lab[v$model], f3(v$C), f3(v$C_lo), f3(v$C_hi), f3(v$AUC24), f3(v$Brier24), f3(v$IBS),
          ifelse(v$model == v$model[1], "ref.", sprintf("%s (%s, %s)", f2(1000 * v$dIBS, 1), f2(1000 * v$dIBS_lo, 1), f2(1000 * v$dIBS_hi, 1))),
          f2(v$OE24), f2(v$slope24))
W(c(rows_v[1:5], "\\midrule", hdr, rows_v[6:8]), "validation.tex")

# ---- Table 5: Stage 1 benchmark, best model per family and family counts ----
am <- read.csv("results/all_models.csv")
fam_lab <- c(REF = "Reference models", PAR = "Parametric AFT", SEMI = "Semiparametric AFT", BAYES = "Bayesian AFT", ML = "Machine learning", DEEP = "Deep AFT", ENS = "Ensembles")
nice <- function(m) { m <- sub("^(REF|PAR|SEMI|BAYES|ML|DEEP|ENS)_", "", m); m <- gsub("_", " ", m)
  m <- sub("mHAP3", "mHAP-III", m); m <- sub("SALL", "(all 19)", m); m <- sub(" S7", " (7)", m); m <- sub(" SX", " (11)", m); m <- sub(" S5", " (5)", m); m <- sub(" SC", " (screened)", m)
  m <- sub("loglogistic", "log-logistic", m); m <- sub("^cox", "Cox", m); m <- sub("superlearner", "super learner", m); m <- sub("top3", "top-3 average", m); m <- sub("buckleyjames", "Buckley--James", m); m <- sub("gehan", "Gehan", m)
  m <- sub("gengamma", "generalized gamma", m); m <- sub("hetlognormal", "heteroscedastic lognormal", m); m <- sub("xgbAFT", "XGBoost AFT", m); m <- sub("rsf", "random survival forest", m)
  m <- sub("deepAFT", "deep AFT", m); m <- sub("mHAP-IIIplus VA", "mHAP-III + varices + ascites", m); m <- sub("mHAP-IIIplus X", "mHAP-III + 6 extra", m)
  m <- sub("mHAP-III cox", "mHAP-III (published)", m); m <- sub("mHAP-III aft", "mHAP-III AFT-recalibrated,", m); m <- sub("horseshoe", "horseshoe", m); m }
rows <- c()
for (f in names(fam_lab)) { x <- am[am$family == f, ]; if (f == "REF") x <- x[x$model != "REF_mHAP3_cox", ]
  bst <- x[which.min(x$IBS_cv), ]
  rows <- c(rows, sprintf("%s & %d & %s & %s & %s & %s & %s (%s, %s) \\\\", fam_lab[f], nrow(x), nice(bst$model), f3(bst$IBS_cv), f3(bst$C), f3(bst$IBS),
                          f2(1000 * bst$dIBS, 1), f2(1000 * bst$dIBS_lo, 1), f2(1000 * bst$dIBS_hi, 1))) }
W(rows, "benchmark.tex")

# ---- Table 6: points chart; Table 7: points to survival ----
pt <- read.csv("results/aft_tace/points_chart.csv")
pl <- c(afp = "AFP, ng/mL", alb = "Albumin, g/dL", bili = "Bilirubin, mg/dL", size = "Largest tumor, cm", multi = "Multiple tumors", varices = "Varices", ascites = "Ascites")
cat_tex <- function(x) { x <- gsub(">= ", "$\\\\geq$", x); gsub("< ", "$<$", gsub("-", "--", x)) }
rows <- c(); for (v in unique(pt$predictor)) { x <- pt[pt$predictor == v, ]
  rows <- c(rows, sprintf("%s & %s & %d \\\\", c(pl[v], rep("", nrow(x) - 1)), cat_tex(x$category), x$points)) }
W(rows, "points.tex")
ps <- read.csv("results/aft_tace/points_survival.csv"); ps <- ps[ps$n_all > 0 | ps$points <= max(ps$points[ps$n_all > 0]), ]
ps <- ps[ps$points <= max(ps$points[ps$n_all > 0]), ]
gc <- S$group_cut_all
grp <- ifelse(ps$points < gc[1], "Low", ifelse(ps$points < gc[2], "Intermediate", "High"))
W(sprintf("%d & %s & %s & %s & %s & %s \\\\", ps$points, f2(ps$median, 1), f2(100 * ps$surv12, 0), f2(100 * ps$surv24, 0), f2(100 * ps$surv36, 0), grp), "points_survival.tex")
gv <- read.csv("results/aft_tace/risk_groups_validation.csv")
W(sprintf("%s & %d & %d & %s & %s & %s & %s \\\\", gv$group, gv$n, gv$deaths, f2(100 * gv$s12, 1), f2(100 * gv$s24, 1), f2(100 * gv$s36, 1), f2(gv$median, 1)), "risk_groups.tex")

# ---- Table 8: prospective precision ----
pp <- read.csv("results/tables/prospective_precision.csv")
W(sprintf("%d months & %d & %s--%s & %s--%s & %s to %s & %s \\\\", c(6, 12, 18), round(pp$deaths12_median), f2(pp$OE12_lo), f2(pp$OE12_hi),
          f2(pp$slope12_lo), f2(pp$slope12_hi), f2(1000 * pp$dBrier12_lo, 1), f2(1000 * pp$dBrier12_hi, 1), paste0(round(100 * pp$power_dBrier12), "\\%")), "prospective.tex")

# ---- Supplementary table: every model ----
am <- am[order(match(am$family, names(fam_lab)), am$IBS_cv), ]
fshort <- c(REF = "Reference", PAR = "Parametric", SEMI = "Semipar.", BAYES = "Bayesian", ML = "Machine learn.", DEEP = "Deep", ENS = "Ensemble")
W(sprintf("%s & %s & %s & %s & %s & %s & %s (%s, %s) & %s & %s & %s \\\\", fshort[am$family], nice(am$model), f3(am$C_cv), f3(am$IBS_cv), f3(am$C), f3(am$IBS),
          ifelse(am$model == "REF_mHAP3_cox", "ref.", f2(1000 * am$dIBS, 1)), ifelse(am$model == "REF_mHAP3_cox", "", f2(1000 * am$dIBS_lo, 1)),
          ifelse(am$model == "REF_mHAP3_cox", "", f2(1000 * am$dIBS_hi, 1)), ifelse(is.na(am$p_IBS_holm), "--", f2(am$p_IBS_holm)), f2(am$OE24), f2(am$slope24)) |>
  sub(pattern = "ref\\. \\(, \\)", replacement = "ref."), "all_models.tex")
cat("tables written to", TD, "\n")

# ======================= tables for the comparison with Campani et al. (script 10) =======================
CS <- fromJSON("results/campani/summary.json"); co <- CS$cohort
f1 <- function(x) f2(x, 1); f0 <- function(x) f2(x, 0)
# cohort comparison (ITA.LI.CA values from Campani et al. 2021, Table 1 [patients] and Table 2 [procedures, for BCLC])
W(c(sprintf("Patients & %s & 1,058 \\\\", format(co$n, big.mark = ",")),
    sprintf("Period of first TACE & 2014--2023 & 2008--2016 \\\\"),
    sprintf("Age, median, years & %s$^{a}$ & 71 \\\\", f0(co$age)), sprintf("Male sex, \\%% & %s & 76 \\\\", f1(co$male)),
    sprintf("HCV / HBV / alcohol, \\%% & %s / %s / %s & 61.9 / 11.6 / 29.4 \\\\", f1(co$HCV), f1(co$HBV), f1(co$alcohol)),
    sprintf("Bilirubin, median, mg/dL & %s & 1.1 \\\\", f2(co$bili)), sprintf("Albumin, median, g/dL & %s & 3.58 \\\\", f2(co$alb)),
    sprintf("Platelets, median, $\\times10^9$/L & %s & 113 \\\\", f0(co$plt)), sprintf("AFP, median, ng/mL & %s & 62.8 \\\\", f0(co$afp)),
    sprintf("Largest tumor, median, mm & %s & 32.4 \\\\", f0(co$size_mm)), sprintf("Single tumor, \\%% & %s & 42.0 \\\\", f1(co$single)),
    sprintf("Portal vein thrombosis, \\%% & %s & 5.3 \\\\", f1(co$pvt)), sprintf("Extrahepatic spread, \\%% & %s & 1.9 \\\\", f1(co$ehs)),
    sprintf("ECOG PS 0 / 1 / $\\geq$2, \\%% & %s / %s / %s$^{b}$ & 81.1 / 16.3 / 2.6 \\\\", f1(co$ps0), f1(co$ps1), f1(co$ps2)),
    sprintf("Child--Pugh A, \\%% & %s & 91.2 \\\\", f1(co$ctpA)), sprintf("MELD, median & %s & 9 \\\\", f1(co$meld)),
    sprintf("BCLC 0--A / B / C, \\%% & %s / %s / %s & 46.4 / 44.5 / 9.1$^{c}$ \\\\", f1(co$bclc0A), f1(co$bclcB), f1(co$bclcC)),
    sprintf("Single TACE session, \\%% & %s & 66.0 \\\\", f1(co$one_tace)),
    sprintf("Median overall survival, months & %s & 41 \\\\", f1(co$median_os))), "cohorts.tex")
# replication of the benchmark (full cohort)
A <- read.csv("results/campani/benchmark_full_cohort.csv")
labs <- c(mHAP3 = "mHAP-III", mHAP2 = "mHAP-II", HAP = "HAP", BCLC = "BCLC", MELD = "MELD", pALBI = "pALBI", ALBI = "ALBI", CTP = "Child--Pugh", AFT = "\\textbf{pAFT-TACE}$^{d}$")
A8 <- A[A$system != "AFT", ]; A8$rank <- rank(-A8$LRT)
rowsA <- sprintf("%s & %d & %s & %s & %s & %s & %d & %s & %d \\\\", labs[A8$system], A8$df, f1(A8$LRT), f0(A8$AIC), f3(A8$C), pf(A8$PH_p), A8$rank, f2(A8$campani_LRT), A8$rank_campani)
aa <- A[A$system == "AFT", ]
W(c(rowsA, "\\midrule", sprintf("%s & %d & %s & %s & %s & %s & -- & -- & -- \\\\", labs["AFT"], aa$df, f1(aa$LRT), f0(aa$AIC), f3(aa$C), pf(aa$PH_p))), "campani_full.tex")
# benchmark in the validation cohort
D <- read.csv("results/campani/benchmark_validation_cohort.csv"); labs["AFT"] <- "\\textbf{pAFT-TACE}$^{e}$"
W(sprintf("%s & %d & %s & %s & %s & %s \\\\", labs[D$system], D$df, f1(D$LRT), f0(D$AIC), f3(D$C), pf(D$PH_p)), "campani_val.tex")
# primary comparison against the published mHAP-III predictions
G <- read.csv("results/campani/primary_comparison.csv")
gl <- c(`mHAP-III, published predictions` = "mHAP-III, published", `mHAP-III, Cox baseline re-estimated` = "mHAP-III, local Cox baseline",
        `mHAP-III, AFT-recalibrated` = "mHAP-III, local AFT recal.", `Cox, same 7 predictors` = "Cox, \\aft{} predictors", `AFT-TACE` = "\\textbf{pAFT-TACE}")
dd <- function(e, l, h, ref) ifelse(ref, "ref.", sprintf("%s (%s, %s)", f2(1000 * e, 1), f2(1000 * l, 1), f2(1000 * h, 1)))
ref <- seq_len(nrow(G)) == 1
W(sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\", gl[G$model], f1(G$LRT), f3(G$C12), f3(G$Brier12), dd(G$d12, G$d12_lo, G$d12_hi, ref),
          f3(G$Brier36), dd(G$d36, G$d36_lo, G$d36_hi, ref), f2(G$OE12), f2(G$slope12), f2(G$OE36), f2(G$slope36)), "primary.tex")
# rolling internal-external validation
Wd <- read.csv("results/campani/rolling_validation.csv"); pe <- CS$rolling_pooled_dIBS; pr <- CS$rolling_pooled_vs_recal; pcc <- CS$rolling_pooled_dC
WPd <- read.csv("results/campani/rolling_vs_published.csv")
pubtxt <- sapply(c(2019, 2020, 2021, 2022), function(w) { x <- WPd[WPd$window == w, ]; paste(sprintf("%s", f2(1000 * x$d, 1)), collapse = " / ") })
W(c(sprintf("%s & %d & %d (%d) & %s & %s & %s (%s) & %s (%s) & %s \\\\", Wd$window, Wd$n_dev, Wd$n_val, Wd$deaths_val, f3(Wd$IBS_aft), f3(Wd$IBS_mhap),
            f2(1000 * Wd$dIBS, 1), f2(1000 * Wd$se_dIBS, 1), f2(1000 * Wd$dIBS_vs_recal, 1), f2(1000 * Wd$se_vs_recal, 1), pubtxt),
    "\\midrule",
    sprintf("Pooled$^{g}$ & & & & & %s (%s, %s) & %s (%s, %s) & %s / %s \\\\", f2(1000 * pe[1], 1), f2(1000 * pe[2], 1), f2(1000 * pe[3], 1),
            f2(1000 * pr[1], 1), f2(1000 * pr[2], 1), f2(1000 * pr[3], 1),
            f2(1000 * CS$rolling_vs_published_12[1], 1), f2(1000 * CS$rolling_vs_published_36[1], 1))), "rolling.tex")
# additions proposed by Campani et al.
hr <- CS$add_response
W(c(sprintf("Age (per year) & HR 1.02 (1.01--1.03) & HR %s; LRT %s, $p=%s$ & LRT %s, $p=%s$ \\\\", f2(CS$add_age[3]), f2(CS$add_age[1]), f2(CS$add_age[2]),
            f2(CS$add_age_to_aft[1], 3), f2(CS$add_age_to_aft[2])),
    "Alcoholic etiology & HR 1.26 (1.02--1.57) & not estimable (no patient) & -- \\\\",
    sprintf("Response: partial vs complete & HR 1.87 (1.45--2.41) & HR %s (%s--%s) & \\multirow{3}{3.1cm}{LRT %s, $p%s$} \\\\", f2(hr$HR$responsePR), f2(hr$HR_lo$responsePR), f2(hr$HR_hi$responsePR), f1(CS$add_response_to_aft[1]), "<0.001"),
    sprintf("Response: stable vs complete & HR 1.99 (1.29--3.07) & HR %s (%s--%s) & \\\\", f2(hr$HR$responseSD), f2(hr$HR_lo$responseSD), f2(hr$HR_hi$responseSD)),
    sprintf("Response: progression vs complete & HR 2.81 (2.09--3.78) & HR %s (%s--%s); LRT %s, $p<0.001$ & \\\\", f2(hr$HR$responsePD), f2(hr$HR_lo$responsePD), f2(hr$HR_hi$responsePD), f1(hr$LRT)),
    "Curative treatment after TACE & HR 0.44 (0.33--0.59) & not recorded & -- \\\\"), "additions.tex")
cat("campani tables written\n")

# ======================= merged tables for the single-column paper =======================
suppressMessages(library(readxl))
raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
tace <- as.Date(raw[["Date of first TACE"]]); dd_ <- raw$dead == 1
endd <- as.Date(ifelse(dd_, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
rr <- raw[as.numeric(endd - tace) / 30.4375 > 0, ]; stopifnot(nrow(rr) == nrow(d))
d$HCV <- rr$HCV; d$HBV <- rr$HBV; d$alc <- rr$Alcohol; d$bclc <- rr[["BCLC (2022)"]]; d$ctp <- rr[["Child-Pugh Class"]]
G3 <- list(d, d[d$period == "dev", ], d[d$period == "val", ])
r4 <- function(lab, fun, ita) paste(lab, "&", paste(sapply(G3, fun), collapse = " & "), "&", ita, "\\\\")
W(c(r4("Patients, $n$", function(x) format(nrow(x), big.mark = ","), "1,058"),
    r4("Years of first TACE", function(x) "", "2008--2016") |> sub(pattern = "&  &  & ", replacement = "& 2014--2023 & 2014--2020 & ") |> sub(pattern = "^(Years of first TACE & 2014--2023 & 2014--2020 & )", replacement = "\\12021--2023 "),
    r4("Age, years$^{a}$", function(x) mq(x$age), "71"),
    r4("Male sex", function(x) np(x$male == 1), "76.5\\%"),
    r4("HCV infection", function(x) np(x$HCV == 1), "61.9\\%"),
    r4("HBV infection", function(x) np(x$HBV == 1), "11.6\\%"),
    r4("Alcohol-related liver disease", function(x) np(x$alc == 1), "29.4\\%"),
    r4("Child--Pugh class A", function(x) np(x$ctp == 1), "91.2\\%"),
    r4("BCLC stage 0 or A", function(x) np(x$bclc <= 1), "46.4\\%$^{b}$"),
    r4("AFP, ng/mL", function(x) mqa(x$afp), "62.8"),
    r4("Albumin, g/dL", function(x) mq(x$alb), "3.58"),
    r4("Total bilirubin, mg/dL", function(x) mq(x$bili), "1.1"),
    r4("Largest tumor diameter, cm", function(x) mq(x$size), "3.2"),
    r4("Multiple tumors", function(x) np(x$multi == 1), "58.0\\%"),
    r4("Varices", function(x) np(x$varices == 1), "--"),
    r4("Ascites", function(x) np(x$ascites == 1), "--"),
    "\\midrule",
    r4("Deaths during follow-up", function(x) np(x$status == 1), "--"),
    r4("Median survival, months (95\\% CI)", ms, "41"),
    r4("Median follow-up, months$^{c}$", fu, "--")), "p_cohort.tex")
# replication table: full cohort, validation cohort and ITA.LI.CA in one
A <- read.csv("results/campani/benchmark_full_cohort.csv"); D <- read.csv("results/campani/benchmark_validation_cohort.csv")
nm <- c(mHAP3 = "mHAP-III", mHAP2 = "mHAP-II", HAP = "HAP", BCLC = "BCLC", MELD = "MELD", pALBI = "pALBI", ALBI = "ALBI", CTP = "Child--Pugh")
A8 <- A[A$system != "AFT", ]; A8 <- A8[order(-A8$LRT), ]; A8$rank <- seq_len(nrow(A8))
rows <- sapply(seq_len(nrow(A8)), function(i) { s <- A8$system[i]; v <- D[D$system == s, ]
  sprintf("%s & %d & %s & %s & %s & %s & %s & %s & %s (%d) \\\\", nm[s], A8$rank[i], f1(A8$LRT[i]), f0(A8$AIC[i]), f3(A8$C[i]), pf(A8$PH_p[i]),
          f1(v$LRT), f3(v$C), f2(A8$campani_LRT[i]), A8$rank_campani[i]) })
aa <- A[A$system == "AFT", ]; va <- D[D$system == "AFT", ]
W(c(rows, "\\midrule", sprintf("\\textbf{pAFT-TACE}$^{d}$ & -- & %s & %s & %s & -- & \\textbf{%s} & \\textbf{%s} & -- \\\\", f1(aa$LRT), f0(aa$AIC), f3(aa$C), f1(va$LRT), f3(va$C))), "p_replication.tex")
cat("single-column tables written\n")
# primary comparison without the LR/C columns (those are in the replication table)
G <- read.csv("results/campani/primary_comparison.csv"); ref <- seq_len(nrow(G)) == 1
W(sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s \\\\", gl[G$model], f3(G$Brier12), dd(G$d12, G$d12_lo, G$d12_hi, ref),
          f3(G$Brier36), dd(G$d36, G$d36_lo, G$d36_hi, ref), f2(G$OE12), f2(G$slope12), f2(G$OE36), f2(G$slope36)), "p_primary.tex")
# points chart in two side-by-side halves (AFP, albumin, bilirubin | tumor size, number, varices, ascites)
pt <- read.csv("results/aft_tace/points_chart.csv")
half <- function(vars) unlist(lapply(vars, function(v) { x <- pt[pt$predictor == v, ]
  sprintf("%s & %s & %d", c(pl[v], rep("", nrow(x) - 1)), cat_tex(x$category), x$points) }))
L <- half(c("afp", "alb", "bili")); Rr <- half(c("size", "multi", "varices", "ascites"))
n <- max(length(L), length(Rr)); L <- c(L, rep("& &", n - length(L))); Rr <- c(Rr, rep("& &", n - length(Rr)))
W(paste(L, "&", Rr, "\\\\"), "p_points2.tex")
