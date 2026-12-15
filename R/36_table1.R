# 36_table1.R : baseline characteristics by cohort (observed values, before imputation)
suppressMessages(library(jsonlite)); source("R/utils_models.R"); d <- add_raw(raw_analysis())
raw <- as.data.frame(readxl::read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
mq <- function(x) sprintf("%.1f (%.1f-%.1f)", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
pc <- function(x) sprintf("%d (%.1f)", sum(x == 1, na.rm = TRUE), 100 * mean(x == 1, na.rm = TRUE))
T1 <- lapply(c(dev = "dev", val = "val"), function(p) { x <- d[d$period == p, ]
  c(n = nrow(x), years = paste(range(x$year), collapse = "-"), age = mq(x$age), male = pc(x$male), afp = mq(x$afp), alb = mq(x$alb), bili = mq(x$bili),
    inr = mq(x$inr), cr = mq(x$cr), plt = mq(x$plt), hgb = mq(x$hgb), size = mq(x$size), multi = pc(x$multi), childB = pc(x$childB), varices = pc(x$varices),
    ascites = pc(x$ascites), ps1 = pc(x$ps1), dm = pc(x$dm), htn = pc(x$htn), smoking = pc(x$smoking), daa = pc(x$daa), mhap_S1 = mq(100 * x$m3_1y)) })
pv <- sapply(c("age", "afp", "alb", "bili", "inr", "cr", "plt", "hgb", "size"), function(v) wilcox.test(d[[v]] ~ d$period)$p.value)
pb <- sapply(c("male", "multi", "childB", "varices", "ascites", "ps1", "dm", "htn", "smoking", "daa"), function(v) chisq.test(table(d[[v]], d$period))$p.value)
write_json(list(T1 = T1, p = as.list(c(pv, pb))), "results/main/table1.json", auto_unbox = TRUE, pretty = TRUE, digits = 4)
print(do.call(cbind, T1)); print(round(c(pv, pb), 4))
