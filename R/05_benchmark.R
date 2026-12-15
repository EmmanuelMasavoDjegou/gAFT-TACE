# 04_score.R : score every model against published mHAP-III
# Selection uses development cross-validation only; the validation cohort is scored once.
suppressMessages({library(survival); library(riskRegression); library(jsonlite)})
set.seed(99)
d <- read.csv("data/analysis.csv"); dev <- d[d$period == "dev", ]; val <- d[d$period == "val", ]
grid <- 1:48; ibs_t <- 3:36; REF <- "REF_mHAP3_cox"
files <- list.files("results/preds", "\\.csv$"); models <- sub("\\.csv$", "", files)
load_pred <- function(m) { p <- read.csv(file.path("results/preds", paste0(m, ".csv")))
  list(oof = as.matrix(p[p$set == "oof", -(1:2)])[match(dev$id, p$id[p$set == "oof"]), ],
       val = as.matrix(p[p$set == "val", -(1:2)])[match(val$id, p$id[p$set == "val"]), ]) }
P <- setNames(lapply(models, load_pred), models)
P <- P[sapply(P, function(p) all(is.finite(p$oof)) && all(is.finite(p$val)))]
for (m in names(P)) { P[[m]]$oof <- pmin(pmax(P[[m]]$oof, 1e-6), 1 - 1e-6); P[[m]]$val <- pmin(pmax(P[[m]]$val, 1e-6), 1 - 1e-6) }

# IPCW Brier contributions per subject and time (censoring distribution: reverse KM in the scored cohort)
brier_contrib <- function(S, dd, times) {
  G <- survfit(Surv(dd$time, 1 - dd$status) ~ 1); Gf <- stepfun(G$time, c(1, G$surv))
  sapply(times, function(t) { ev <- dd$time <= t & dd$status == 1; at <- dd$time > t
    w <- ifelse(ev, 1 / pmax(Gf(dd$time - 1e-8), 0.05), ifelse(at, 1 / Gf(t), 0))
    w * ((!ev) - S[, t])^2 }) }
ibs_contrib <- function(S, dd) { B <- brier_contrib(S, dd, ibs_t)
  as.numeric(B[, -1] %*% rep(1, length(ibs_t) - 1) + B[, -ncol(B)] %*% rep(1, length(ibs_t) - 1)) / 2 / diff(range(ibs_t)) }
cidx <- function(S, dd) concordancefit(Surv(dd$time, dd$status), 1 - S[, 24], reverse = TRUE)$concordance

# ---- development cross-validation (used for selection) ----------------------
DEV <- data.frame(model = names(P),
  C_cv = sapply(P, function(p) cidx(p$oof, dev)),
  IBS_cv = sapply(P, function(p) mean(ibs_contrib(p$oof, dev))),
  Brier24_cv = sapply(P, function(p) mean(brier_contrib(p$oof, dev, 24))))
cand <- DEV[!grepl("^REF_", DEV$model), ]
top3 <- head(cand$model[order(cand$IBS_cv)], 3)
P$ENS_top3 <- list(oof = Reduce(`+`, lapply(P[top3], `[[`, "oof")) / 3, val = Reduce(`+`, lapply(P[top3], `[[`, "val")) / 3)
DEV <- rbind(DEV, data.frame(model = "ENS_top3", C_cv = cidx(P$ENS_top3$oof, dev),
  IBS_cv = mean(ibs_contrib(P$ENS_top3$oof, dev)), Brier24_cv = mean(brier_contrib(P$ENS_top3$oof, dev, 24))))
# super learner: non-negative weights (summing to 1) over the 10 best single models, chosen to minimise development-CV IBS
top10 <- head(cand$model[order(cand$IBS_cv)], 10)
sl_obj <- function(a) { w <- exp(a) / sum(exp(a)); mean(ibs_contrib(Reduce(`+`, Map(function(m, wi) wi * P[[m]]$oof, top10, w)), dev)) }
wsl <- optim(rep(0, 10), sl_obj, method = "BFGS", control = list(maxit = 200))$par; wsl <- exp(wsl) / sum(exp(wsl)); names(wsl) <- top10
P$ENS_superlearner <- list(oof = Reduce(`+`, Map(function(m, wi) wi * P[[m]]$oof, top10, wsl)), val = Reduce(`+`, Map(function(m, wi) wi * P[[m]]$val, top10, wsl)))
DEV <- rbind(DEV, data.frame(model = "ENS_superlearner", C_cv = cidx(P$ENS_superlearner$oof, dev),
  IBS_cv = mean(ibs_contrib(P$ENS_superlearner$oof, dev)), Brier24_cv = mean(brier_contrib(P$ENS_superlearner$oof, dev, 24))))
cand <- DEV[!grepl("^REF_", DEV$model), ]
primary <- cand$model[which.min(cand$IBS_cv)]

# ---- validation (scored once) ----------------------------------------------
B <- 1000; bi <- replicate(B, sample(nrow(val), replace = TRUE))
saveRDS(bi, "results/boot_idx.rds")   # the same bootstrap samples are reused in Stage 2
ibs_v <- sapply(P, function(p) ibs_contrib(p$val, val)); b24_v <- sapply(P, function(p) as.numeric(brier_contrib(p$val, val, 24)))
km <- summary(survfit(Surv(time, status) ~ 1, val), times = c(12, 24, 36))$surv
y <- Surv(val$time, val$status)
VAL <- data.frame(model = names(P),
  C = sapply(P, function(p) cidx(p$val, val)),
  IBS = colMeans(ibs_v), Brier24 = colMeans(b24_v),
  OE24 = sapply(P, function(p) (1 - km[2]) / mean(1 - p$val[, 24])),
  slope24 = sapply(P, function(p) { x <- log(-log(p$val[, 24])); coef(coxph(Surv(pmin(val$time, 24), ifelse(val$time > 24, 0, val$status)) ~ x)) }))   # calibration slope at 24 months
boot_diff <- function(v) { dd <- apply(bi, 2, function(i) mean(v[i])); c(mean(v), quantile(dd, c(.025, .975)), 2 * min(mean(dd >= 0), mean(dd <= 0))) }
dI <- t(sapply(names(P), function(m) boot_diff(ibs_v[, m] - ibs_v[, REF])))
d24 <- t(sapply(names(P), function(m) boot_diff(b24_v[, m] - b24_v[, REF])))
VAL$dIBS <- dI[, 1]; VAL$dIBS_lo <- dI[, 2]; VAL$dIBS_hi <- dI[, 3]; VAL$p_IBS <- pmax(dI[, 4], 1 / B)
VAL$dBrier24 <- d24[, 1]; VAL$p_Brier24 <- pmax(d24[, 4], 1 / B)
# paired bootstrap for the C-index difference (fewer replicates: slower)
cb <- bi[, 1:300]; cref <- apply(cb, 2, function(i) concordancefit(y[i], 1 - P[[REF]]$val[i, 24], reverse = TRUE)$concordance)
VAL$dC <- VAL$C - VAL$C[VAL$model == REF]
VAL$dC_lo <- VAL$dC_hi <- NA
for (m in c(primary, top3, "ENS_top3")) { cm <- apply(cb, 2, function(i) concordancefit(y[i], 1 - P[[m]]$val[i, 24], reverse = TRUE)$concordance) - cref
  VAL$dC_lo[VAL$model == m] <- quantile(cm, .025); VAL$dC_hi[VAL$model == m] <- quantile(cm, .975) }
nonref <- !grepl("^REF_mHAP3_cox$", VAL$model)
VAL$p_IBS_holm <- NA; VAL$p_IBS_holm[nonref] <- p.adjust(VAL$p_IBS[nonref], "holm")
# time-dependent AUC and Brier with riskRegression, for the primary model and key comparators
keep <- unique(c(REF, "REF_mHAP3_aft_lognormal", primary, top3, "ENS_top3"))
sc <- Score(lapply(P[keep], function(p) 1 - p$val[, c(12, 24, 36)]), Surv(time, status) ~ 1, data = val[, c("time", "status")],
            times = c(12, 24, 36), metrics = c("auc", "brier"), null.model = FALSE)
AUC <- as.data.frame(sc$AUC$score); AUCc <- as.data.frame(sc$AUC$contrasts); AUCc <- AUCc[AUCc$reference == REF, ]
BRc <- as.data.frame(sc$Brier$contrasts); BRc <- BRc[BRc$reference == REF, ]
ALL <- merge(DEV, VAL, by = "model"); ALL$family <- sub("_.*", "", ALL$model)
ALL <- ALL[order(ALL$IBS_cv), ]
write.csv(ALL, "results/all_models.csv", row.names = FALSE)
write.csv(AUC, "results/auc_key.csv", row.names = FALSE); write.csv(AUCc, "results/auc_contrasts.csv", row.names = FALSE); write.csv(BRc, "results/brier_contrasts.csv", row.names = FALSE)
saveRDS(list(P = P, primary = primary, top3 = top3, wsl = wsl), "results/preds.rds")
write_json(list(primary = primary, top3 = top3, superlearner_weights = as.list(round(wsl, 3)), n_models = nrow(ALL)), "results/selection.json", auto_unbox = TRUE, pretty = TRUE)
options(width = 200)
cat("Primary (best development-CV IBS):", primary, "\nTop 3:", top3, "\n\n")
print(format(ALL[, c("model","C_cv","IBS_cv","C","IBS","dIBS","dIBS_lo","dIBS_hi","p_IBS","p_IBS_holm","Brier24","OE24","slope24")], digits = 3), row.names = FALSE)
cat("\nAUC contrasts vs mHAP-III\n"); print(AUCc[, c("model","times","delta.AUC","lower","upper","p")], digits = 3)
cat("\nBrier contrasts vs mHAP-III\n"); print(BRc[, c("model","times","delta.Brier","lower","upper","p")], digits = 3)
