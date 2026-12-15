# Prespecified prospective validation of AFT-TACE

Frozen model: `frozen_model/AFT-TACE_frozen_model.json` (version 1.0). Record its MD5 checksum when you share this
protocol with the team, and do not refit or recalibrate the model before running the analysis below.

**Population.** Consecutive adults with HCC treated with a first TACE at the center after the model was frozen
(target n = 100), with the 7 predictors measured before the first TACE.

**Outcome.** Death from any cause; time from the first TACE to death or last follow-up (months = days / 30.4375).

**Analysis** (run `Rscript R/08_prospective_validation.R <cohort.csv> <output_dir>`):
* Primary: calibration of AFT-TACE at 12 months: observed/expected ratio (95% bootstrap CI) and calibration slope (95% CI).
* Secondary: 12-month Brier score difference, AFT-TACE minus mHAP-III (95% bootstrap CI); C-index of both models and their
  difference; the same at 6 and 24 months if at least 25 patients remain under follow-up.
* Pooled: the 12-month Brier difference combined with the temporal-validation estimate (fixed-effect inverse variance).

**Interpretation, fixed in advance.** Calibration is judged adequate if the O/E interval includes 1 and the slope interval
includes 1. With about 100 patients the comparison with mHAP-III is underpowered (see `results/tables/prospective_precision.csv`),
so it is reported as an estimate with its interval, not as a pass/fail test; the pooled estimate is the main comparative result.

**Missing data.** Complete-case analysis; the number excluded and the reasons are reported.
