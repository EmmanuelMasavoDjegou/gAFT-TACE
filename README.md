# pAFT-TACE

**pAFT-TACE**: parametric accelerated failure time model for transarterial chemoembolization.

Code for **"An Accelerated Failure Time Model as an Alternative to mHAP-III for Predicting Overall Survival in Patients with Hepatocellular Carcinoma Undergoing Transarterial Chemoembolization"** (Djegou & Shiha).
Repository: https://github.com/emmanueldjegou/pAFT-TACE · License: MIT · Cite: `CITATION.cff`

All results, tables and figures in the manuscript are produced by the scripts below. Patient data are not included.

## Setup
* Put the center's workbook in `data/hcc_workbook.xlsx` (sheet layout as in the original `updated_HCC_sheet_copy.xlsx`).
* R >= 4.3 with: survival, rms, mice, riskRegression, prodlim, brms + rstan (and a C++ toolchain), jsonlite, readxl.
* Python >= 3.10 with: numpy, pandas, scipy, torch, xgboost, scikit-survival.
* Run everything from this folder: `bash run_all.sh` (about 20 minutes on 2 cores).

## Pipeline
| Step | Script | What it does |
|---|---|---|
| 1 | `R/01_prepare_data.R` | outcome from first TACE, imputation, predictor sets, correlation clusters, development-CV folds |
| 2 | `R/02_fit_models.R` | references (mHAP-III, Cox), parametric AFT (5 distributions, splines, heteroscedastic), semiparametric AFT (Buckley-James, Gehan) |
| 3 | `R/03_fit_bayesian.R` | Bayesian AFT models (brms/Stan): lognormal with weakly informative priors, lognormal and Weibull with horseshoe priors |
| 4 | `python/04_fit_ml_deep.py` | XGBoost AFT, random survival forest, deep lognormal AFT, deep Gehan AFT |
| 5 | `R/05_benchmark.R`, `R/05b_forest_plot.R` | Stage 1: selection by development CV, one-shot temporal validation of all 62 models |
| 6 | `R/06_aft_tace_model.R` | Stage 2: pAFT-TACE model - distribution choice, diagnostics, time ratios, validation vs mHAP-III, nomogram, points chart, frozen model |
| 7 | `R/07_prospective_precision.R` | Stage 3a: expected precision and power of the 100-patient prospective study; writes a synthetic MOCK cohort |
| 8 | `R/08_prospective_validation.R` | Stage 3b: prespecified validation of the frozen model in the prospective cohort (dry run on MOCK data) |
| 10 | `R/10_campani_benchmark.R` | head-to-head with Campani et al. 2021: replication of their LRT/AIC benchmark, calibration of published mHAP-III, their proposed additions, rolling internal-external validation |
| 9 | `R/09_paper_tables.R` | LaTeX tables for the manuscript (run after step 10) |
| 11 | `R/11_paper_figures.R` | manuscript figures 2-6 |
| 13 | `R/13_residual_diagnostics.R` | Schoenfeld, Cox-Snell, martingale and deviance residuals; figures 3 and 4 |
| 14 | `R/14_audit.R` | audit analyses for the revision: development-only evidence for varices and ascites, imputation counts, development vs final points chart, varices profile and time-split hazard ratios, Uno C |
| 15 | `R/15_clinical_tools.R` | clinical tools from the development model (the validated model): points chart, points-to-survival table, risk groups with 95% CI, nomogram oriented so that more points mean shorter survival |
| 16 | `R/16_leakage_free_validation.R` | **primary analysis of the revised paper**: the model-building procedure in `R/utils_selection.R` (imputation, distribution choice by AIC, bidirectional stepwise AIC with the five mHAP-III predictors kept) applied to development data only; frozen model validated in 2021-2023 against mHAP-III; sensitivity with BIC and with lognormal imposed; the earlier exploratory 7-predictor model evaluated alongside |
| 17 | `R/17_nested_cv_rolling.R` | the whole procedure repeated in 10 cross-validation folds (all-patient comparison) and in each rolling window; bootstrap of the whole rolling analysis to reflect overlapping training sets |
| 18 | `R/18_imputation_varices_audit.R` | pALBI under complete-case and outcome-free multiple imputation; varices source coding, correlates, adjusted/stratified/period time ratios, model with and without varices |
| 19 | `R/19_primary_model_outputs.R` | residual diagnostics, descriptive refit to all patients, model equation and nomogram of the development-only model, validation figure, ITA.LI.CA additions |
| 20 | `R/20_paper_tables_v3.R` | LaTeX table bodies for the revised manuscript |
| 12 | `R/12_cohort_figure.R` | manuscript figure 1: cohort overview (calendar years, case mix, survival by cohort, AFP, correlations, missing values) |

`R/utils_metrics.R` holds the performance measures (IPCW Brier score, integrated Brier score, C-index, O/E, calibration slope, net benefit).

## Using the model
* `frozen_model/AFT-TACE_frozen_model.json` - coefficients, scale, units, development ranges (model v1.0).
* `frozen_model/AFT-TACE_points_chart.csv` and `AFT-TACE_points_to_survival.csv` - integer points chart.
* `results/figures/nomogram.pdf` - nomogram of the final model (more points = longer survival; superseded in the paper).
* `results/aft_tace/points_chart_development.csv`, `points_survival_development.csv` and `results/figures/fig_nomogram_dev.pdf` - the clinical tools shown in the revised paper. They come from the development model, which is the model whose performance was validated; the frozen chart above comes from the model refitted to all patients and differs in five cells (see `results/tables/audit.json`).

Predicted survival t months after the first TACE:
`mu = intercept + b1*log(AFP) + b2*albumin + b3*log(bilirubin) + b4*size + b5*multiple + b6*varices + b7*ascites`,
`S(t) = 1 - Phi((log(t) - mu) / scale)`, median survival `exp(mu)`.

## Prospective validation
Fill `prospective/TEMPLATE_prospective_cohort.csv` and run
`Rscript R/08_prospective_validation.R prospective/<file>.csv results/prospective`. See `prospective/PROTOCOL.md`.
The file `prospective/MOCK_prospective_cohort.csv` is synthetic and only tests the pipeline.

## Checks
`python3 checks/check_manuscript_numbers.py` re-reads the result files and confirms every number quoted in the
manuscript text (77 checks).

## Not included
Patient-level data and anything derived from it at patient level (`data/`, `results/preds/`, fitted Bayesian model
objects) are excluded for confidentiality; `run_all.sh` regenerates them from the workbook.

## Revision note (development-only model)

The model reported in the revised manuscript as pAFT-TACE is the one built by `R/utils_selection.R` on development data only (generalized gamma; the five mHAP-III predictors plus varices, smoking, hemoglobin, hypertension and log creatinine). The earlier 7-predictor lognormal model (`frozen_model/AFT-TACE_*`, scripts 06 and 15) was chosen while validation performance was being examined; it is kept for transparency and is labelled exploratory in the paper. Scripts 16-20 write to `results/leakfree/`; `leakfree_fit.rds` there contains patient-level data and is not distributed.

## Revision 4

* Test patients are imputed one at a time from the training data (`impute_test` in `R/utils_selection.R`); the earlier batch version (`impute_test_batch`) let imputations depend on other test patients. Script 23 contains the leakage test.
* Scripts 21-24 add bootstrap selection stability and optimism, verification of the generalized gamma model (with an independent `lifelines` refit in `checks/verify_gengamma.py`), missing-data sensitivity analyses, sample-size criteria and plausibility checks.
* `R/17_nested_cv_rolling.R` with `SKIP_BOOT=1` reuses the saved dependence-aware rolling bootstrap, which used batch test imputation.

## Revision 5

* `R/25_extended_verification_metrics.R`: verification of every quantity derived from the frozen model (linear predictor, survival, CDF, hazard, median, time-ratio table, nomogram) and additional metrics (time-dependent AUC, 24-month calibration, bootstrap CIs for O/E and calibration slopes, IPCW weights).
* Software used for the reported results: R 4.3.3 (survival 3.5.8, mice 3.16.0, riskRegression 2023.12.21, readxl, jsonlite); Python 3 with lifelines 0.30.3, numpy 2.5.3, pandas 2.3.3, scipy 1.18.1. Seeds are fixed in each script.
* Patient-level data (`data/`) are not distributed. Without them the scripts cannot be run; the aggregated outputs in `results/` and the number check document what was computed.
