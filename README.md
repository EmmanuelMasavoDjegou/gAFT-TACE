<p align="center">
  <img src="images/banner.png" alt="gAFT-TACE: development of an accelerated failure time model for survival after transarterial chemoembolization and temporal validation against mHAP-III" width="100%">
</p>

## gAFT-TACE: Survival after Transarterial Chemoembolization

Code for the paper **"Development of an Accelerated Failure Time Model for Overall Survival after Transarterial Chemoembolization and Temporal Validation against mHAP-III"** (Djegou & Shiha).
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

## Key terms

Plain-language definitions for readers less familiar with the statistical or the clinical vocabulary (the same definitions appear in Table 1 of the paper).

**Clinical terms**

- **AFP.** Alpha-fetoprotein, a blood tumor marker; higher values usually indicate more aggressive HCC.
- **Esophageal varices.** Dilated veins in the esophagus caused by raised pressure in the portal vein (portal hypertension), a feature of advanced chronic liver disease.
- **DAA therapy, ECOG.** Direct-acting antiviral treatment for hepatitis C; Eastern Cooperative Oncology Group performance status, a measure of daily functioning (0 = fully active).
- **cTACE.** Conventional transarterial chemoembolization: an anticancer drug mixed with an oily contrast agent (Lipiodol) is injected into the arteries feeding the tumor, which are then blocked.
- **LI-RADS, mRECIST.** Standard imaging criteria used to diagnose HCC (LI-RADS) and to grade its response to treatment by the viable, contrast-enhancing tumor (mRECIST).
- **Child–Pugh, ALBI.** Grades of liver function; Child–Pugh class C (severe dysfunction) was an exclusion criterion, and the ALBI grade is based on albumin and bilirubin.
- **BCLC stage.** Barcelona Clinic Liver Cancer staging system, which links tumor extent, liver function and performance status to treatment.
- **mHAP-III.** A published prognostic score for patients treated with TACE, based on tumor number and size, AFP, albumin and bilirubin.

**Statistical terms**

- **Hazard ratio (HR).** How many times higher the instantaneous risk of death is for one patient group than another, assumed constant over follow-up (proportional hazards).
- **Accelerated failure time (AFT) model.** A model in which each characteristic stretches or shrinks the whole survival time, rather than changing the risk of death by a constant factor.
- **Time ratio.** The factor by which a characteristic multiplies survival time; 0.8 means 20% shorter survival time, 1.2 means 20% longer.
- **Linear predictor (η).** The weighted sum of a patient's characteristics given by the model; in gAFT-TACE a higher value means longer expected survival.
- **Discrimination (c-index, AUC).** How well a model ranks patients: the probability that, of two patients, the one who dies first had the worse prediction (0.5 = chance, 1 = perfect).
- **Calibration (O/E, slope).** Agreement between predicted and observed risks. O/E is observed over expected deaths (ideal 1); the calibration slope is ideally 1, below 1 meaning predictions too extreme.
- **Brier score, IBS.** The average squared difference between predicted probability and actual outcome (lower is better); the integrated Brier score (IBS) averages it over follow-up.
- **Net benefit, decision curve.** Benefit of using a model to make a decision, counting true positives and penalizing false positives at a chosen risk threshold, plotted across thresholds.
- **Net reclassification improvement.** How far a new model moves patients' predicted risks in the correct direction compared with an existing one.
- **Bootstrap optimism.** Over-estimation of performance when a model is tested on the data used to build it, estimated by repeating the whole analysis in resamples of the data.
- **Temporal validation.** Testing a model, unchanged, on later patients from the same center; it checks stability over time, not applicability to other centers.
- **Residuals, influence.** Patient-level checks of how well the model fits (residuals) and of how much single patients change the results (delta-betas, likelihood displacement).

## Files

| File | What it does |
|---|---|
| `R/30_data_eda.R` | Sets the time origin at the first TACE, splits development and validation cohorts, imputes missing values, and runs the exploratory analysis |
| `R/31_cox_model.R` | Cox model: four-step selection, functional form, interactions, residuals, influence, proportional-hazards tests |
| `R/32_parametric_flexible.R` | Parametric and flexible parametric models; one full-likelihood AIC/BIC table; nested generalized gamma tests; optimizer diagnostics |
| `R/33_parametric_checks.R` | Residual and influence diagnostics for the parametric finalists; final model (gAFT-TACE) coefficients |
| `R/34_temporal_validation.R` | Temporal validation against mHAP-III (published predictions as the primary comparator); writes `session_info.txt` |
| `R/35_figures.R` | Group plots (PH / AFT / PO checks) and the AFP functional-form figure |
| `R/36_table1.R` | Baseline characteristics by cohort |
| `R/37_bootstrap_internal_validation.R` | Bootstrap of the whole development procedure: optimism and selection stability |
| `R/38_sensitivity.R` | Reproducibility of the imputation and complete-case sensitivity analysis |
| `R/39_descriptive_figures.R` | Descriptive figures: cohort by calendar year, case mix, TACE sessions, AFP distribution, correlations, missing values and Kaplan–Meier curves by predictor quartile |
| `R/calculator_gAFT.R` | Stand-alone calculator (base R only): survival at any time and median survival for one patient from the published formula |
| `R/utils_flexsurv.R` | Parametric fitters: gamma, generalized gamma, Weibull, lognormal and Gompertz with `flexsurvreg`; Royston–Parmar with `flexsurvspline`; piecewise exponential as a Poisson GLM |
| `R/utils_models.R` | Fractional polynomials, `survreg` wrappers, influence measures |
| `R/utils_data.R` | Data reading, imputation, generalized gamma density and survival functions |
| `R/utils_metrics.R` | Brier score, c-index, observed/expected ratio, calibration slope, net benefit |
| `checks/export_design.R`, `checks/verify_gamma_gg.py` | Independent Python refit of the gamma, generalized gamma, Weibull and lognormal models |
| `run_all.sh` | Runs everything in order |
| `images/banner.png` | Header image for this README (figures from the paper) |

## Using the model for one patient

`R/calculator_gAFT.R` needs no data and no packages. Values come from the pre-procedural assessment before the first TACE.

```r
source("R/calculator_gAFT.R")
gaft_predict(afp = 25, albumin = 3.5, bilirubin = 1.1, creatinine = 0.9, hemoglobin = 12.5,
             size = 5, smoking = 0, multiple = 1, varices = 0, diabetes = 1)
# eta = 3.454; survival 83% (1 y), 56% (2 y), 34% (3 y); median 26.7 months
```

Units: AFP ng/mL, albumin and hemoglobin g/dL, bilirubin and creatinine mg/dL, size cm, binary inputs 0/1. The calculator reproduces the fitted model to within 1e-7. See the Recommendations section of the paper before clinical use.

## How to run

1. Place the center's workbook in `data/hcc_workbook.xlsx` (not distributed).
2. Open a terminal in this folder, or set it as the working directory in RStudio.
3. Run everything (about 45 minutes on 2 cores, most of it the bootstrap):

```bash
bash run_all.sh
```

or, from R, one script at a time, in the order used by `run_all.sh`:

```r
source("R/30_data_eda.R")  # then 31, 32, 33, 35, 34, 36, 37, 38
```

**Requirements:** R 4.3.3 with `flexsurv` 2.4.0, `survival` 3.5-8, `mice` 3.16.0, `readxl` 1.4.3, `glmnet` 4.1-8, `numDeriv` 2016.8-1.1,
`riskRegression` 2023.12.21, `jsonlite` 1.8.8. Python 3 with `numpy`, `pandas`, `scipy` 1.18.1 and `lifelines` 0.30.3
(for the independent check only). The full session information is in `results/main/session_info.txt`.

## What the scripts do

| Step | Content |
|---|---|
| 1 | **Time origin = first TACE.** Development cohort: first TACE 2014–2020 (621 patients, 552 deaths). Validation cohort: 2021–2023 (385 patients, 266 deaths). Missing values imputed once by chained equations (seeded); each validation patient imputed separately, from development rows only |
| 2 | Exploratory analysis: Kaplan–Meier survival, life-table hazard, log-rank, Peto–Peto and trend tests, and plots checking the Weibull, log-logistic and lognormal distributions |
| 3 | **Cox model:** four-step likelihood-ratio selection at the 15% level (Breslow ties); lasso cross-check; non-linearity test by grouping into fifths, then fractional polynomials; interaction screen |
| 4 | **Cox checking:** Cox–Snell, martingale, deviance and Schoenfeld residuals; delta-betas and likelihood displacement; Grambsch–Therneau and `X·log t` tests of proportional hazards |
| 5 | **Parametric models:** exponential, Weibull, log-logistic and lognormal (`survival`); Gompertz, gamma and generalized gamma (`flexsurv`); likelihood-ratio tests within the generalized gamma family |
| 6 | **Flexible models:** Royston–Parmar PH and PO splines with `flexsurvspline` (0–5 knots) and piecewise exponential models (Poisson GLM), all on one full likelihood so AIC and BIC (BIC penalty: log of the number of patients) are comparable |
| 7 | **Parametric checking:** standardized, Cox–Snell, deviance and score residuals; influence (delta-betas, likelihood displacement, F and C) with refits; observed vs fitted survival in risk fifths; Weibull common-shape tests |
| 8 | **Validation against mHAP-III:** published predictions (12 and 36 months) as the primary comparator and a reconstructed version with a development baseline as secondary; c-index, Uno's c, time-dependent AUC, Brier score and IBS, calibration-in-the-large, calibration slope, Royston's D, net reclassification, decision curves |
| 9 | **Internal validation:** 200 bootstrap resamples repeating predictor selection, functional form and family choice; optimism-corrected c-index, IBS and calibration slope |
| 10 | **Sensitivity and verification:** imputation reproducibility, complete-case refit, and an independent Python refit of the gamma-family models |

## Main results

**Model choice (development cohort).** All models use the same eleven predictor terms.

| Model | ΔAIC | ΔBIC |
|---|---|---|
| **Gamma AFT (gAFT-TACE)** | **0.0** | **0.0** |
| Generalized gamma AFT | 2.0 | 6.4 |
| Royston–Parmar PO, 3 knots | 4.0 | 17.3 |
| Royston–Parmar PH, 1 knot | 5.9 | 10.3 |
| Weibull (PH and AFT) | 8.0 | 8.0 |
| Log-logistic | 16.7 | 16.7 |
| Piecewise exponential, 6 intervals | 29.3 | 47.1 |
| Lognormal | 40.2 | 40.2 |

**Temporal validation (385 patients treated in 2021–2023), 12 months.**

| Model | c-index | AUC | Brier | O/E | Calibration slope |
|---|---|---|---|---|---|
| **gAFT-TACE (gamma AFT)** | 0.663 | 0.716 | 0.137 | 1.25 | **0.96** |
| mHAP-III, published predictions (primary) | 0.671 | 0.722 | 0.137 | **0.90** | 1.55 |
| mHAP-III, development baseline | 0.671 | 0.722 | 0.140 | 1.24 | 1.55 |
| Cox, same predictors | 0.660 | 0.713 | 0.137 | 1.21 | 1.10 |

- **Predictors (RQ1):** ten were retained: log AFP (as a fractional polynomial), albumin, log bilirubin,
  log creatinine, hemoglobin, tumor size, multiple tumors, varices, smoking and diabetes.
  - **Age** was not retained (P = 0.66 given the selected model) and was rarely selected in the bootstrap (17%).
  - **INR** was not retained (P = 0.21) but was selected in 53% of bootstrap resamples, so the evidence is equivocal.
  - **Bilirubin** was retained (P = 0.017; selected in 77% of resamples).
- **Assumptions (RQ2):** proportional hazards were rejected (global P = 0.008). The effects of AFP,
  tumor size and varices weaken over time. Only AFP has a non-linear effect.
- **Structure (RQ3):** within the generalized gamma family (Q = 0.67, 95% CI 0.45–0.89):
  - the Weibull form is rejected (P = 0.005);
  - the lognormal form is rejected (P < 0.001);
  - the gamma form is not (P = 0.83).

  An independent Python refit reproduced the log-likelihoods to within 5×10⁻⁷.
  In the bootstrap, the gamma family was chosen in 73% of resamples and the Weibull in 18%.
- **Internal validation:** optimism-corrected c-index 0.625, IBS 0.164 and calibration slope 0.81.
- **Against mHAP-III (RQ4):** discrimination is similar to the published predictions (difference in c −0.008, 95% CI −0.030 to 0.014),
  and Brier scores are similar. gAFT-TACE has calibration slopes near 1, whereas mHAP-III's predictions are too compressed (slopes 1.21–1.55).
- **Over time (RQ5):** gAFT-TACE under-predicts mortality in later patients (O/E 1.25 at 12 months). The published mHAP-III predictions are closer in
  the large. Survival was shorter in the later cohort (median 27.5 vs 31.3 months), so the baseline needs recalibration before any use.
- **TACE sessions:** mean 2.03 per patient; 41.6% had a single session.

## Notes

- **One likelihood for all models.** AIC values from different R functions are comparable only if they use
  the same likelihood, either with or without the constant −Σδ log t. All parametric and spline models
  here are fitted on the full likelihood, with time in months. The Cox partial likelihood is never put in the same table.
- **Established packages, checked fits.** All parametric models are fitted with `flexsurv` or `survival`. The AFP fractional-polynomial term is badly
  scaled, so `utils_flexsurv.R` centres and scales the covariates and refits from its own solution until the likelihood stops improving.
  It then transforms the estimates and covariance back exactly. The stored `$fit` objects therefore refer to standardized covariates;
  use the wrappers' `$S()` and `$lp()` for predictions. Since flexsurv 2.3, `psurvspline()` ignores `offset`, so covariate effects are added
  to the first spline coefficient. Convergence and the Hessian are recorded for every fit.
- **Order of investigation is not the final structure.** Fitting a Cox model first is a way to
  learn about the data, not a commitment to proportional hazards. Rejecting proportional hazards does not by itself make an AFT model correct.
- **Time ratios.** gAFT-TACE coefficients are time ratios. For example, each extra centimeter of tumor shortens
  predicted survival time by about 7% (time ratio 0.928).
- **No leakage.** Every modeling choice uses the development cohort only. Each validation patient is imputed
  separately, from development rows only.
- **Never share** the patient-level files the scripts write (`data/_imputed_main.rds`, `data/_verify_design.csv`, `results/main/*.rds`).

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

## Related papers

- TACE failure with death as a competing event is analyzed in: Djegou E, Shiha A. *A Competing-Risks Accelerated Failure Time Model for Predicting Treatment Failure in Patients With Hepatocellular Carcinoma Following Initial Transarterial Chemoembolization* (crAFT-TACE). **[Journal, volume, pages, DOI and link to be added upon publication]**

## Authors

Emmanuel Djegou, Ph.D., Department of Mathematics & Statistics, Missouri S&T (emmanueldjegou5@gmail.com)
Ahmed Shiha, Ph.D., California State University, Northridge (Ahmedgshiha@gmail.com)

License: MIT · Cite: `CITATION.cff`
