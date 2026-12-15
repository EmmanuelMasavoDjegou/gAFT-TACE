# 24_tables_v4.R : missing-data table for the revised manuscript
suppressMessages(library(jsonlite)); A <- fromJSON("results/leakfree/missing_samplesize_plausibility.json")
lab <- c(hgb = "Hemoglobin", plt = "Platelet count", htn = "Hypertension", smoking = "Smoking", dm = "Diabetes", daa = "Prior direct-acting antiviral therapy")
f <- function(n, p) sprintf("%d (%.1f)", as.integer(n), p)
rows <- sapply(names(lab), function(v) { x <- A$missing[[v]]; sprintf("%s & %s & %s & %s \\\\", lab[v], f(x[1], x[2]), f(x[3], x[4]), f(x[5], x[6])) })
writeLines(rows, "../latex/tables/missing_v4.tex"); cat(rows, sep = "\n")
