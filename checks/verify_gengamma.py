"""Independent refit of the frozen pAFT-TACE generalized gamma model with lifelines (GeneralizedGammaRegressionFitter),
with mu depending on the ten predictors and sigma and lambda (= Q) constant. Compares the log-likelihood, Q, sigma,
coefficients and the predicted 12- and 36-month survival of the validation patients with the R implementation.
Reads patient-level files written by R/22 into data/ (not distributed). Run from code/."""
import json, numpy as np, pandas as pd, warnings
from lifelines import GeneralizedGammaRegressionFitter
warnings.filterwarnings("ignore")
R = json.load(open("results/leakfree/summary.json")); vars_ = R["vars"]
dev = pd.read_csv("data/_dev_imputed_for_check.csv"); val = pd.read_csv("data/_val_pred_for_check.csv")
formula = " + ".join(vars_)
best = None
for pen in [0.0]:
    for init_q in [0.3, 0.6, 1.0]:
        m = GeneralizedGammaRegressionFitter(penalizer=pen)
        init = {("lambda_", "Intercept"): init_q}
        try:
            m.fit(dev, "time", "status", regressors={"mu_": formula, "sigma_": "1", "lambda_": "1"}, show_progress=False)
        except Exception as e:
            continue
        if best is None or m.log_likelihood_ > best.log_likelihood_:
            best = m
m = best
p = m.params_
mu = p.loc["mu_"]; Q = float(p.loc["lambda_"]["Intercept"]); sigma = float(np.exp(p.loc["sigma_"]["Intercept"]))
coef_r = R["coef"]
coef_diff = max(abs(float(mu[k if k != "(Intercept)" else "Intercept"]) - v) for k, v in coef_r.items())
Spy = m.predict_survival_function(val[vars_], times=[12, 36]).T.values
out = {"lifelines_loglik": float(m.log_likelihood_), "R_loglik": None, "loglik_diff": None,
       "Q_lifelines": Q, "Q_R": R["Q"], "sigma_lifelines": sigma, "sigma_R": R["scale"],
       "max_abs_coef_diff": float(coef_diff),
       "max_abs_diff_S12": float(np.max(np.abs(Spy[:, 0] - val.S12))), "max_abs_diff_S36": float(np.max(np.abs(Spy[:, 1] - val.S36)))}
G = json.load(open("results/leakfree/gengamma_verification.json")); out["R_loglik"] = G["loglik"]; out["loglik_diff"] = out["lifelines_loglik"] - G["loglik"]
print(json.dumps(out, indent=1)); json.dump(out, open("results/leakfree/gengamma_lifelines_check.json", "w"), indent=1)
