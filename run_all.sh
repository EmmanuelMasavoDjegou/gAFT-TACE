#!/usr/bin/env bash
# Reproduces every result of the paper. Requires data/hcc_workbook.xlsx (not distributed).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p results/main/fig
for s in 30_data_eda 31_cox_model 32_parametric_flexible 33_parametric_checks 34_temporal_validation 35_figures 36_table1; do
  echo "== $s"; Rscript "R/$s.R"
done
