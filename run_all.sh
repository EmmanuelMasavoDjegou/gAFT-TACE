#!/usr/bin/env bash
# Reproduces every result of the paper. Requires data/hcc_workbook.xlsx (not distributed). About 45 minutes on 2 cores.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p results/main/fig
for s in 30_data_eda 31_cox_model 32_parametric_flexible 33_parametric_checks 35_figures 34_temporal_validation 36_table1 37_bootstrap_internal_validation 38_sensitivity; do
  echo "== $s"; Rscript "R/$s.R"
done
# independent check of the gamma / generalized gamma fits (Python 3 with numpy, pandas, scipy, lifelines)
Rscript checks/export_design.R
python3 checks/verify_gamma_gg.py data/_verify_design.csv results/main/verify_gamma_gg.json
