#!/usr/bin/env bash
# Reproduces every result of the paper. Requires data/hcc_workbook.xlsx (not distributed).
# About 45-60 minutes on 2 cores, mostly the bootstrap (NBOOT=20 bash run_all.sh for a quick test).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p results/main/fig logs
Rscript -e 'for (p in c("flexsurv","survival","mice","readxl","glmnet","numDeriv","riskRegression","jsonlite")) if (!requireNamespace(p, quietly = TRUE)) stop("Please install package: ", p)'
for s in 30_data_eda 31_cox_model 32_parametric_flexible 33_parametric_checks 35_figures 34_temporal_validation 36_table1 37_bootstrap_internal_validation 38_sensitivity 39_descriptive_figures; do
  echo "== $s"; LC_ALL=C.UTF-8 Rscript "R/$s.R" > "logs/$s.log" 2>&1 || { echo "FAILED: $s (see logs/$s.log)"; exit 1; }
done
# optional independent check of the gamma-family fits (Python 3 with numpy, pandas, scipy, lifelines)
if command -v python3 >/dev/null 2>&1; then
  Rscript checks/export_design.R && python3 checks/verify_gamma_gg.py data/_verify_design.csv results/main/verify_gamma_gg.json > logs/verify.log 2>&1 || echo "Python check skipped (optional)"
fi
