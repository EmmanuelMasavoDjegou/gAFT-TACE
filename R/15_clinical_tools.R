# 15_clinical_tools.R : clinical tools built ONLY from the development-cohort model (the model whose performance was validated)
#   - integer points chart (1 point = 10% shorter predicted survival time), its points-to-survival table and risk groups
#   - nomogram drawn in the SAME direction as the points chart: more points = higher risk (shorter survival)
#   - validation of the risk groups: observed vs predicted 24-month survival with 95% CI
suppressMessages({library(survival); library(jsonlite)})
FD <- "results/figures"; TD <- "../latex/tables"; RED <- "#d1495b"; GREY <- "#6b6b6b"
d <- read.csv("data/analysis.csv"); dev <- d[d$period == "dev", ]; val <- d[d$period == "val", ]
f7 <- Surv(time, status) ~ lafp + alb + lbili + size + multi + varices + ascites
fit <- survreg(f7, dev, dist = "lognormal"); b <- coef(fit); s <- fit$scale
pt <- read.csv("results/aft_tace/points_chart_development.csv")
br <- list(afp = c(-Inf, 20, 200, 1000, Inf), alb = c(-Inf, 3, 3.5, 4, Inf), bili = c(-Inf, 1, 2, Inf), size = c(-Inf, 3, 5, 7, 10, Inf))
score <- function(x) { sc <- 0; rv <- list(afp = exp(x$lafp), alb = x$alb, bili = exp(x$lbili), size = x$size)
  for (v in names(br)) sc <- sc + pt$points[pt$predictor == v][as.integer(cut(rv[[v]], br[[v]], right = FALSE))]
  for (v in c("multi", "varices", "ascites")) sc <- sc + pt$points[pt$predictor == v][x[[v]] + 1]; sc }
dev$pts <- score(dev); val$pts <- score(val)
fp <- survreg(Surv(time, status) ~ pts, dev, dist = "lognormal")
T <- list(time_ratio_per_point = unname(exp(coef(fp)[2])), max_points = sum(tapply(pt$points, pt$predictor, max)))
# points-to-survival table (development model), for totals observed in the development cohort
P <- 0:max(dev$pts); lp <- coef(fp)[1] + coef(fp)[2] * P
st <- data.frame(points = P, median = exp(lp), surv12 = 1 - pnorm((log(12) - lp) / fp$scale), surv24 = 1 - pnorm((log(24) - lp) / fp$scale),
                 surv36 = 1 - pnorm((log(36) - lp) / fp$scale), n_dev = as.integer(table(factor(dev$pts, P))))
cut_lo <- min(P[st$median < 30]); cut_hi <- min(P[st$median < 15]); T$cuts <- c(cut_lo, cut_hi)
st$group <- ifelse(P < cut_lo, "Low", ifelse(P < cut_hi, "Intermediate", "High"))
stopifnot(all(st$median[st$group == "High"] < 15), all(st$median[st$group == "Low"] >= 30))
write.csv(st, "results/aft_tace/points_survival_development.csv", row.names = FALSE)
# risk groups in the validation cohort: observed (KM, 95% CI) vs predicted 24-month survival
val$grp <- factor(ifelse(val$pts < cut_lo, "Low", ifelse(val$pts < cut_hi, "Intermediate", "High")), c("Low", "Intermediate", "High"))
pv24 <- 1 - pnorm((log(24) - predict(fp, val, type = "lp")) / fp$scale)
GV <- do.call(rbind, lapply(levels(val$grp), function(g) { x <- val[val$grp == g, ]; k <- summary(survfit(Surv(time, status) ~ 1, x), times = 24, extend = TRUE)
  data.frame(group = g, points = c(Low = sprintf("0--%d", cut_lo - 1), Intermediate = sprintf("%d--%d", cut_lo, cut_hi - 1), High = sprintf("$\\geq$%d", cut_hi))[g],
             n = nrow(x), deaths = sum(x$status), pred24 = mean(pv24[val$grp == g]), obs24 = k$surv, lo24 = k$lower, hi24 = k$upper,
             median = unname(summary(survfit(Surv(time, status) ~ 1, x))$table["median"]), row.names = NULL) }))
T$groups <- GV; T$logrank_p <- 1 - pchisq(survdiff(Surv(time, status) ~ grp, val)$chisq, 2)
write.csv(GV, "results/aft_tace/risk_groups_validation_with_ci.csv", row.names = FALSE)
# ---- LaTeX tables
f2 <- function(x, k = 2) formatC(x, format = "f", digits = k); pc <- function(x) f2(100 * x, 0)
pl <- c(afp = "AFP, ng/mL", alb = "Albumin, g/dL", bili = "Bilirubin, mg/dL", size = "Largest tumor, cm", multi = "Multiple tumors", varices = "Varices", ascites = "Ascites")
cat_tex <- function(x) { x <- gsub(">= ", "$\\\\geq$", x); gsub("< ", "$<$", gsub("-", "--", x)) }
half <- function(vars) unlist(lapply(vars, function(v) { x <- pt[pt$predictor == v, ]; sprintf("%s & %s & %d", c(pl[v], rep("", nrow(x) - 1)), cat_tex(x$category), x$points) }))
L <- half(c("afp", "alb", "bili")); Rr <- half(c("size", "multi", "varices", "ascites")); n <- max(length(L), length(Rr))
L <- c(L, rep("& &", n - length(L))); Rr <- c(Rr, rep("& &", n - length(Rr)))
writeLines(paste(L, "&", Rr, "\\\\"), file.path(TD, "p_points_dev.tex"))
sx <- st[st$n_dev > 0 | st$points <= max(st$points[st$n_dev > 0]), ]
writeLines(sprintf("%d & %s & %s & %s & %s & %s \\\\", sx$points, f2(sx$median, 1), pc(sx$surv12), pc(sx$surv24), pc(sx$surv36), sx$group), file.path(TD, "p_points_survival_dev.tex"))
writeLines(sprintf("%s & %s & %d & %d & %s & %s (%s--%s) & %s \\\\", GV$group, GV$points, GV$n, GV$deaths, pc(GV$pred24), pc(GV$obs24), pc(GV$lo24), pc(GV$hi24), f2(GV$median, 1)),
           file.path(TD, "p_groups_val.tex"))

# ---- nomogram, risk direction (more points = shorter predicted survival), development model
ax <- list(lafp = list(lab = "AFP (ng/mL)", at = log(c(2, 10, 50, 200, 1000, 5000, 20000)), tick = c("2", "10", "50", "200", "1,000", "5,000", "20,000")),
           alb = list(lab = "Albumin (g/dL)", at = seq(2.5, 5, 0.5), tick = format(seq(2.5, 5, 0.5))),
           lbili = list(lab = "Total bilirubin (mg/dL)", at = log(c(0.4, 0.7, 1, 1.5, 2, 3)), tick = c("0.4", "0.7", "1", "1.5", "2", "3")),
           size = list(lab = "Largest tumor (cm)", at = c(1, 3, 5, 7, 10, 14), tick = c("1", "3", "5", "7", "10", "14")),
           multi = list(lab = "Tumor number", at = 0:1, tick = c("Single", "Multiple")),
           varices = list(lab = "Varices", at = 0:1, tick = c("No", "Yes")),
           ascites = list(lab = "Ascites", at = 0:1, tick = c("No", "Yes")))
risk <- function(v, x) -b[v] * x                                        # contribution to -log(time): larger = worse
rng <- sapply(names(ax), function(v) diff(range(risk(v, range(ax[[v]]$at)))))
U <- max(rng) / 100                                                    # risk units per point
pts_of <- function(v, x) (risk(v, x) - min(risk(v, range(ax[[v]]$at)))) / U
maxtot <- sum(sapply(names(ax), function(v) max(pts_of(v, range(ax[[v]]$at)))))
base_lp <- b[1] + sum(sapply(names(ax), function(v) -min(risk(v, range(ax[[v]]$at)))))   # log-time when all predictors at their best
surv_at <- function(Ptot, t) 1 - pnorm((log(t) - (base_lp - Ptot * U)) / s)
med_at <- function(Ptot) exp(base_lp - Ptot * U)
tot_for <- function(target, f) uniroot(function(P) f(P) - target, c(-50, maxtot + 50))$root
pdf(file.path(FD, "fig_nomogram_dev.pdf"), 7.4, 5.6); par(mar = c(0.5, 0.5, 0.5, 0.5))
rows <- c("Points", sapply(ax, `[[`, "lab"), "Total points", "1-year survival", "2-year survival", "3-year survival", "Median survival (months)")
ny <- length(rows); y <- rev(seq_len(ny)); x0 <- 0.27; x1 <- 0.97; tx <- function(p) x0 + (x1 - x0) * p / 100
TOT <- ceiling(maxtot / 20) * 20; ttx <- function(P) x0 + (x1 - x0) * P / TOT
plot(NA, xlim = c(0, 1), ylim = c(0.4, ny + 0.6), axes = FALSE, xlab = "", ylab = "")
text(0.01, y, rows, adj = 0, cex = 0.8)
abline(v = tx(seq(0, 100, 10)), col = "grey92")
hline <- function(yy, xs, labs, cex = 0.62) { segments(min(xs), yy, max(xs), yy); segments(xs, yy, xs, yy + 0.12); text(xs, yy - 0.18, labs, cex = cex) }
hline(y[1], tx(seq(0, 100, 10)), seq(0, 100, 10))
for (k in seq_along(ax)) { v <- names(ax)[k]; hline(y[k + 1], tx(pts_of(v, ax[[v]]$at)), ax[[v]]$tick) }
hline(y[length(ax) + 2], ttx(seq(0, TOT, 20)), seq(0, TOT, 20))
sv <- list(c(.95, .9, .8, .7, .6, .5, .4, .3), c(.8, .7, .6, .5, .4, .3, .2, .1), c(.7, .6, .5, .4, .3, .2, .1, .05))
for (k in 1:3) { t <- c(12, 24, 36)[k]; P <- sapply(sv[[k]], function(q) tot_for(q, function(P) surv_at(P, t))); ok <- P >= 0 & P <= TOT
  hline(y[length(ax) + 2 + k], ttx(P[ok]), sv[[k]][ok]) }
mv <- c(80, 60, 48, 36, 24, 18, 12, 6); Pm <- sapply(mv, function(m) tot_for(m, med_at)); ok <- Pm >= 0 & Pm <= TOT
hline(y[ny], ttx(Pm[ok]), mv[ok])
dev.off()
T$nomogram <- list(points_unit_log_time = U, max_total = maxtot)
write_json(T, "results/tables/clinical_tools.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
str(T[c("time_ratio_per_point", "max_points", "cuts", "logrank_p")]); print(GV, digits = 3)
