#!/usr/bin/env bash
# Reproduce every result in the paper. Run from this folder, with the workbook saved as data/hcc_workbook.xlsx.
set -euo pipefail
Rscript R/01_prepare_data.R            # analysis data, predictor sets, correlation clusters, CV folds
Rscript R/02_fit_models.R              # reference, parametric and semiparametric models   (<1 min)
Rscript R/03_fit_bayesian.R            # Bayesian AFT models, brms/Stan                    (~8 min)
python3 python/04_fit_ml_deep.py       # XGBoost AFT, random survival forest, deep AFT      (~2 min)
Rscript R/05_benchmark.R               # Stage 1: development-CV selection, validation      (~5 min)
Rscript R/05b_forest_plot.R
Rscript R/06_aft_tace_model.R          # Stage 2: AFT-TACE model, diagnostics, nomogram, points chart, frozen model
Rscript R/07_prospective_precision.R   # Stage 3: expected precision of the 100-patient prospective validation
Rscript R/08_prospective_validation.R prospective/MOCK_prospective_cohort.csv results/prospective_MOCK   # dry run on mock data
Rscript R/10_campani_benchmark.R       # head-to-head with Campani et al. 2021: replication, calibration, rolling validation
Rscript R/09_paper_tables.R            # LaTeX tables for the manuscript
Rscript R/11_paper_figures.R           # manuscript figures 2-6
Rscript R/12_cohort_figure.R           # manuscript figure 1: cohort overview
Rscript R/13_residual_diagnostics.R    # figures 3-4: Schoenfeld, Cox-Snell, martingale and deviance residuals
Rscript R/14_audit.R                   # audit analyses: development-only selection evidence, imputation, varices profile, Uno C
Rscript R/15_clinical_tools.R          # points chart, risk groups and nomogram from the development model (figure 6, tables 8-9)
Rscript R/16_leakage_free_validation.R   # development-only imputation, distribution choice and selection; frozen model validated in 2021-2023
SKIP_BOOT=0 Rscript R/17_nested_cv_rolling.R         # whole procedure repeated in 10 CV folds and in each rolling window; dependence-aware bootstrap (about 40 min)
Rscript R/18_imputation_varices_audit.R  # pALBI under complete-case and outcome-free imputation; varices coding, correlates and stability
Rscript R/19_primary_model_outputs.R     # diagnostics, descriptive all-patient refit, nomogram and equation of the development-only model
Rscript R/20_paper_tables_v3.R           # table bodies for the revised manuscript
python3 checks/audit_points_chart.py     # independent (Python) reproduction of the earlier points chart
Rscript R/21_bootstrap_stability.R       # whole procedure in 100 bootstrap samples: selection stability and optimism (about 40 min)
Rscript R/22_gengamma_verification.R     # mathematical and numerical verification of the generalized gamma model
python3 checks/verify_gengamma.py        # independent refit with lifelines
Rscript R/23_missing_samplesize_plausibility.R  # missingness, imputation leakage test, complete-case and multiple imputation, Riley criteria, plausibility
Rscript R/24_tables_v4.R                 # missing-data table
Rscript R/25_extended_verification_metrics.R   # derived-quantity verification, time-dependent AUC, 24-month calibration, CIs for O/E and slopes
python3 checks/check_manuscript_numbers.py   # re-derive every number quoted in the paper
