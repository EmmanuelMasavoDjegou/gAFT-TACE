# export_design.R : writes the development design matrix (time, status, final model terms) to data/_verify_design.csv
# for the independent Python check (checks/verify_gamma_gg.py). The file is patient-level and must never be shared.
source("R/utils_models.R")
I <- readRDS("data/_imputed_main.rds"); CX <- readRDS("results/main/cox_fit.rds"); list2env(CX[c("SEL", "spec", "inv")], globalenv())
mk <- CX$make_X; environment(mk) <- globalenv()
write.csv(cbind(I$dev[c("time", "status")], mk(I$dev)), "data/_verify_design.csv", row.names = FALSE)
