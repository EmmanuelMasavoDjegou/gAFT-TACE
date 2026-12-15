<p align="center">
  <img src="images/banner.png" alt="gAFT-TACE: survival after transarterial chemoembolization; proportional hazards fail and a gamma accelerated failure time model fits best" width="100%">
</p>

## gAFT-TACE: Survival after Transarterial Chemoembolization

Code for the paper **"Proportional Hazards Do Not Hold for Survival after Transarterial
Chemoembolization: A Gamma Accelerated Failure Time Model Compared with mHAP-III"**
(Djegou & Shiha).
Repository: <https://github.com/EmmanuelMasavoDjegou/gAFT-TACE> · License: MIT · Cite: `CITATION.cff`

**gAFT-TACE** is the final model: a **g**amma **a**ccelerated **f**ailure **t**ime model for patients treated with **TACE**.

The study models **overall survival from the first TACE session** in patients with
hepatocellular carcinoma (HCC). It asks five questions:

- **RQ1. Predictors.** Which baseline factors independently predict survival? Do age, bilirubin and INR add information?
- **RQ2. Assumptions.** Do the proportional-hazards and linearity assumptions of the Cox model hold?
- **RQ3. Model structure.** Which structure fits best: proportional hazards (PH), accelerated failure time (AFT), proportional odds (PO), or flexible splines?
- **RQ4. Performance against mHAP-III.** How does the model compare on discrimination, overall accuracy, calibration, reclassification and clinical utility, not only the c-index?
- **RQ5. Transportability over time.** How does a model built on earlier patients perform in later ones?

> **Patient data are not included.** The data come from a single Egyptian TACE center and
> cannot be shared publicly. To run, the scripts need the center's workbook (`data/hcc_workbook.xlsx`).
> The JSON files in `results/main/` contain aggregate results only.

## Files

| File | What it does |
|---|---|
| `R/30_data_eda.R` | Sets the time origin at the first TACE, splits development and validation cohorts, imputes missing values, and runs the exploratory analysis |
| `R/31_cox_model.R` | Cox model: variable selection, functional form, interactions, residuals, influence, proportional-hazards tests |
| `R/32_parametric_flexible.R` | Parametric and flexible parametric models; one full-likelihood AIC/BIC table |
| `R/33_parametric_checks.R` | Residual and influence diagnostics for the parametric finalists; fits the final model (gAFT-TACE) |
| `R/34_temporal_validation.R` | Temporal validation against mHAP-III |
| `R/35_figures.R` | Group plots (PH / AFT / PO checks) and the AFP functional-form figure |
| `R/36_table1.R` | Baseline characteristics by cohort |
| `R/utils_models.R` | Model fitters (Gompertz, gamma, generalized gamma, Royston–Parmar, piecewise exponential), fractional polynomials, influence measures |
| `R/utils_selection.R` | Data reading, imputation, generalized gamma functions |
| `R/utils_metrics.R` | Brier score, c-index, observed/expected ratio, calibration slope, net benefit |
| `run_all.sh` | Runs scripts 30–36 in order |
| `images/banner.png` | Header image for this README (figures from the paper) |

## How to run

1. Place the center's workbook in `data/hcc_workbook.xlsx` (not distributed).
2. Open a terminal in this folder, or set it as the working directory in RStudio.
3. Run all scripts at once (about 10 minutes on 2 cores):

```bash
bash run_all.sh
```

or, from R, one script at a time:

```r
source("R/30_data_eda.R")  # then 31, 32, 33, 34, 35, 36 in that order
```

**Requirements:** R 4.3 or later.
Packages: `survival`, `mice`, `readxl`, `glmnet`, `numDeriv`, `riskRegression`, `jsonlite`.
Tested with R 4.3.3.

## What the scripts do

| Step | Content |
|---|---|
| 1 | **Time origin = first TACE.** Development cohort: first TACE 2014–2020 (621 patients, 552 deaths). Validation cohort: 2021–2023 (385 patients, 266 deaths). Missing values are imputed by chained equations; each validation patient is imputed separately, from development rows only |
| 2 | Exploratory analysis: Kaplan–Meier survival, life-table hazard, log-rank, Peto–Peto and trend tests, and straight-line plots checking the Weibull, log-logistic and lognormal distributions |
| 3 | **Cox model:** four-step likelihood-ratio selection at the 15% level (Breslow ties); lasso cross-check; test for non-linearity by grouping into fifths, then fractional polynomials; interaction screen |
| 4 | **Cox checking:** Cox–Snell, martingale, deviance and Schoenfeld residuals; delta-betas and likelihood displacement; Grambsch–Therneau and `X·log t` tests of proportional hazards |
| 5 | **Parametric models:** exponential, Weibull, Gompertz, log-logistic, lognormal, gamma and generalized gamma; likelihood-ratio tests within the generalized gamma family |
| 6 | **Flexible models:** Royston–Parmar PH and PO splines (0–5 knots) and piecewise exponential models, all fitted on one full likelihood so that AIC and BIC are comparable across models |
| 7 | **Parametric checking:** standardized, Cox–Snell, deviance and score residuals; influence measures (delta-betas, likelihood displacement, F and C statistics) with refits; observed vs fitted survival in risk fifths; Weibull common-shape tests |
| 8 | **Validation against mHAP-III:** c-index, Uno's c, time-dependent AUC, Brier score and integrated Brier score (IBS), observed/expected (O/E) ratio, calibration slope, Royston's D, net reclassification, decision curves |

## Main results

**Model choice (development cohort).** All models use the same eleven predictor terms.

| Model | ΔAIC | ΔBIC |
|---|---|---|
| **Gamma AFT (gAFT-TACE)** | **0.0** | **0.0** |
| Generalized gamma AFT | 2.0 | 6.3 |
| Royston–Parmar PO, 3 knots | 4.0 | 16.9 |
| Royston–Parmar PH, 1 knot | 5.9 | 10.2 |
| Weibull (PH and AFT) | 8.0 | 8.0 |
| Log-logistic | 16.6 | 16.6 |
| Piecewise exponential, 6 intervals | 29.3 | 46.6 |
| Lognormal | 40.2 | 40.2 |

**Temporal validation (385 patients treated in 2021–2023).**

| Model | c-index | AUC, 24 mo | IBS | O/E, 24 mo | Calibration slope, 24 mo |
|---|---|---|---|---|---|
| **gAFT-TACE (gamma AFT)** | 0.663 | 0.730 | 0.165 | 1.22 | **1.05** |
| mHAP-III (development baseline) | 0.671 | 0.740 | 0.167 | 1.21 | 1.44 |
| Cox, same predictors | 0.660 | 0.726 | 0.165 | 1.19 | 1.11 |
| Royston–Parmar PO, 3 knots | 0.667 | 0.733 | 0.163 | 1.21 | 0.97 |

- **Predictors (RQ1):** ten were retained: log AFP (as a fractional polynomial), albumin, log bilirubin,
  log creatinine, hemoglobin, tumor size, multiple tumors, varices, smoking and diabetes.
  - **Age and INR were not retained** (P = 0.66 and 0.21 given the selected model).
  - **Bilirubin was retained** (P = 0.017).
  - All five mHAP-III inputs were selected.
- **Assumptions (RQ2):** proportional hazards were rejected (global P = 0.008). The effects of AFP,
  tumor size and varices weaken over time. Only AFP has a non-linear effect.
- **Structure (RQ3):** the generalized gamma family includes the Weibull, lognormal and gamma as special cases. Its shape parameter was Q = 0.67 (95% CI 0.45–0.89). Within that family:
  - the Weibull form is rejected (P = 0.004);
  - the lognormal form is rejected (P < 0.001);
  - the gamma form is not (P = 0.83).
- **Against mHAP-III (RQ4):** discrimination is similar (difference in c −0.008, 95% CI −0.029 to 0.015),
  and so is overall accuracy. gAFT-TACE is better calibrated in spread (slopes 0.96–1.05 vs 1.21–1.55).
- **Over time (RQ5):** both models under-predict mortality in later patients, whose median survival was 27.5 months, against
  31.3 months in the development cohort. The baseline needs recalibration before clinical use.
- **TACE sessions:** mean 2.03 per patient; 41.6% had a single session.

## Notes

- **One likelihood for all models.** AIC values from different R functions are comparable only if they use
  the same likelihood, either with or without the constant −Σδ log t. All parametric and spline models
  here are fitted on the full likelihood, with time in months. The Cox partial likelihood is never put in the same AIC table.
- **Order of investigation is not the final structure.** Fitting a Cox model first is a way to
  learn about the data, not a commitment to proportional hazards.
- **Time ratios.** gAFT-TACE coefficients are time ratios. For example, each extra centimeter of tumor shortens
  predicted survival time by about 7% (time ratio 0.927).
- **No leakage.** Every modeling choice uses the development cohort only. Each validation patient is imputed
  separately, from development rows only, so neither validation outcomes nor other validation patients
  affect any prediction.
- **Never share** the patient-level files the scripts write (`data/_imputed_main.rds`, `results/main/*.rds`).

## References

- Cappelli, A. et al. (2016). Refining prognosis after trans-arterial chemo-embolization for
  hepatocellular carcinoma. *Liver International*, 36(5), 729–736.
- Campani, C. et al. (2021). Time-varying mHAP-III is the most accurate predictor of survival in patients
  with hepatocellular carcinoma undergoing transarterial chemoembolization. *Liver Cancer*, 10(2), 126–136.
- Royston, P. & Parmar, M. K. B. (2002). Flexible parametric proportional-hazards and proportional-odds
  models for censored survival data, with application to prognostic modelling and estimation of treatment
  effects. *Statistics in Medicine*, 21(15), 2175–2197.
- Royston, P. & Altman, D. G. (1994). Regression using fractional polynomials of continuous covariates:
  parsimonious parametric modelling. *Applied Statistics*, 43(3), 429–467.
- Prentice, R. L. (1974). A log gamma model and its maximum likelihood estimation. *Biometrika*, 61(3), 539–544.
- Grambsch, P. M. & Therneau, T. M. (1994). Proportional hazards tests and diagnostics based on
  weighted residuals. *Biometrika*, 81(3), 515–526.
- Uno, H., Cai, T., Pencina, M. J., D'Agostino, R. B. & Wei, L. J. (2011). On the C-statistics for evaluating
  overall adequacy of risk prediction procedures with censored survival data. *Statistics in Medicine*, 30(10), 1105–1117.
- Pencina, M. J., D'Agostino, R. B. & Steyerberg, E. W. (2011). Extensions of net reclassification improvement
  calculations to measure usefulness of new biomarkers. *Statistics in Medicine*, 30(1), 11–21.

## Authors

Emmanuel Djegou, Ph.D., Department of Mathematics & Statistics, Missouri S&T (emdwmt@mst.edu)
Ahmed Shiha, Ph.D., California State University, Northridge (Ahmedgshiha@gmail.com)

License: MIT · Cite: `CITATION.cff`
