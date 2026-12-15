# 01_prep.R : analysis data, predictor sets, CV folds
suppressMessages({library(readxl); library(survival); library(mice); library(jsonlite)})
set.seed(2026)
raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
MO <- 30.4375
tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
d <- data.frame(id = raw[["serial number"]], time = as.numeric(endd - tace) / MO, status = as.integer(dead),
  period = ifelse(tace < as.Date("2021-01-01"), "dev", "val"),
  mhap3 = log(-log(raw[["mHAP3 (1st year)"]] / 100)),
  age = raw$Age, male = as.integer(raw$Gender == 1), daa = raw$DAA, dm = raw$DM, htn = raw$HTN,
  smoking = raw$Smoking, ps1 = as.integer(raw$PS >= 1), lafp = log(raw$AFP), alb = raw$Alb,
  lbili = log(raw[["Total Bilirubin"]]), inr = raw$INR, lcr = log(raw$cr), plt = raw$Plt, hgb = raw$hgb,
  childB = as.integer(raw[["Child-Pugh Class"]] == 2), size = raw[["Tumor size"]],
  multi = as.integer(raw[["Tumor number"]] == 2), varices = raw$Varices, ascites = raw$Ascites)
d <- d[d$time > 0, ]
d$serial <- d$id; d$id <- seq_len(nrow(d))   # row identifier (two records have no serial number)
pool <- c("age","male","daa","dm","htn","smoking","ps1","lafp","alb","lbili","inr","lcr","plt","hgb","childB","size","multi","varices","ascites")
# single imputation (platelets, hemoglobin, a few comorbidities); imputation model uses dev+val predictors and outcome
imp <- mice(cbind(d[pool], status = d$status, H = nelsonaalen(d, time, status)), m = 1, maxit = 20, printFlag = FALSE, seed = 7)
d[pool] <- complete(imp)[pool]
dev <- d$period == "dev"
# correlation clusters (development data only): average linkage on 1-|Spearman rho|, cut at |rho| = 0.3
rho <- cor(d[dev, pool], method = "spearman")
hc <- hclust(as.dist(1 - abs(rho)), method = "average"); cl <- cutree(hc, h = 0.7)
uni <- sapply(pool, function(v) { f <- coxph(as.formula(paste("Surv(time,status)~", v)), d[dev, ]); (coef(f) / sqrt(vcov(f)))^2 })
names(uni) <- pool
SC <- unname(sapply(split(pool, cl), function(g) g[which.max(uni[g])]))
SC <- SC[uni[SC] > qchisq(0.95, 1)]   # keep cluster representatives with univariable p < 0.05
sets <- list(S5 = c("alb","lbili","lafp","size","multi"),
             S7 = c("alb","lbili","lafp","size","multi","varices","ascites"),
             SX = c("alb","lbili","lafp","size","multi","plt","varices","ascites","inr","ps1","daa"),
             SC = SC, SALL = pool)
# 5-fold CV folds within development, stratified by status
d$fold <- NA; for (s in 0:1) { i <- which(dev & d$status == s); d$fold[i] <- sample(rep(1:5, length.out = length(i))) }
write.csv(d, "data/analysis.csv", row.names = FALSE)
write_json(list(sets = sets, clusters = split(pool, cl), univariable_chisq = round(uni, 1), grid = 1:48), "data/sets.json", pretty = TRUE, auto_unbox = FALSE)
cat("n =", nrow(d), " dev =", sum(dev), "(", sum(d$status[dev]), "deaths )  val =", sum(!dev), "(", sum(d$status[!dev]), "deaths )\n")
print(split(pool, cl)); print(sets$SC)
