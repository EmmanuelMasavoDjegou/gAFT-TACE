"""verify_gamma_gg.py : independent re-implementation of the gamma, generalized gamma, Weibull and lognormal AFT likelihoods
used for gAFT-TACE, written from the distributions in scipy.stats rather than from the R code.

  Prentice generalized gamma: log T = eta + sigma * w, Q > 0, lambda = Q^-2, u = lambda * exp(Q w) ~ Gamma(lambda, 1)
  => T = exp(eta) * (u / lambda)^(sigma / Q), i.e. scipy gengamma(a = lambda, c = Q / sigma, scale = exp(eta) * lambda^(-sigma/Q))
  gamma special case Q = sigma: T ~ Gamma(shape = 1/sigma^2, scale = sigma^2 * exp(eta))
  Weibull special case Q = 1; lognormal limit Q -> 0.
The generalized gamma is also refitted with lifelines' GeneralizedGammaRegressionFitter (a third implementation).
Input: a design-matrix file exported from the development cohort (patient-level; kept outside the distributed package).
Output: results/main/verify_gamma_gg.json with log-likelihoods, estimates and likelihood-ratio tests.
"""
import json, sys, warnings
import numpy as np, pandas as pd
from scipy import stats, optimize
warnings.filterwarnings("ignore")
path = sys.argv[1] if len(sys.argv) > 1 else "data/_verify_design.csv"
out = sys.argv[2] if len(sys.argv) > 2 else "results/main/verify_gamma_gg.json"
D = pd.read_csv(path); t = D.time.values; d = D.status.values.astype(bool)
Xv = D.drop(columns=["time", "status"]); names = list(Xv.columns)
# predictors are centred and scaled for numerical conditioning; estimates are transformed back to the original scale at the end
mu_x, sd_x = Xv.values.mean(0), Xv.values.std(0); X = np.column_stack([np.ones(len(D)), (Xv.values - mu_x) / sd_x]); p = X.shape[1]
def back(th):
    b = th[:p].copy(); slopes = b[1:] / sd_x; icpt = b[0] - np.sum(slopes * mu_x); return np.r_[icpt, slopes, th[p:]]

def loglik(dist):
    def f(th):
        eta = X @ th[:p]; s = np.exp(th[p])
        if dist == "gamma":
            rv = stats.gamma(a=1 / s**2, scale=s**2 * np.exp(eta))
        elif dist == "gengamma":
            Q = th[p + 1]
            if Q <= 1e-4: return -1e12
            lam = Q**-2; rv = stats.gengamma(a=lam, c=Q / s, scale=np.exp(eta) * lam ** (-s / Q))
        elif dist == "weibull":
            rv = stats.weibull_min(c=1 / s, scale=np.exp(eta))
        elif dist == "lognormal":
            rv = stats.lognorm(s=s, scale=np.exp(eta))
        return np.sum(np.where(d, rv.logpdf(t), rv.logsf(t)))
    return f

# starting values from ordinary least squares on log t (independent of the R fits)
b0, *_ = np.linalg.lstsq(X, np.log(t), rcond=None); s0 = np.log(np.std(np.log(t) - X @ b0))
res = {}
for dist, extra in (("lognormal", []), ("weibull", []), ("gamma", []), ("gengamma", [0.5])):
    f = loglik(dist); best = None
    for k, start in enumerate([np.r_[b0, s0, extra], np.r_[b0 + 0.05, s0 - 0.2, [0.9] if extra else []]]):
        o = optimize.minimize(lambda th: -f(th), start, method="Nelder-Mead", options={"maxiter": 200000, "maxfev": 200000, "xatol": 1e-9, "fatol": 1e-10})
        o = optimize.minimize(lambda th: -f(th), o.x, method="BFGS", options={"gtol": 1e-8, "maxiter": 20000})
        o = optimize.minimize(lambda th: -f(th), o.x, method="Nelder-Mead", options={"maxiter": 200000, "xatol": 1e-10, "fatol": 1e-12})
        if best is None or o.fun < best.fun: best = o
    res[dist] = {"loglik": float(-best.fun), "par": dict(zip(["(Intercept)"] + names + ["logsigma"] + (["Q"] if extra else []), map(float, back(best.x))))}
    print(dist, round(-best.fun, 4))

# third implementation: lifelines generalized gamma regression (mu, ln_sigma, lambda = Q)
try:
    from lifelines import GeneralizedGammaRegressionFitter
    df = D.copy(); df["Intercept"] = 1.0
    reg = {"mu_": names + ["Intercept"], "sigma_": ["Intercept"], "lambda_": ["Intercept"]}
    gg = GeneralizedGammaRegressionFitter(penalizer=0.0)
    gg.fit(df, "time", "status", regressors=reg, initial_point=None)
    res["lifelines_gengamma"] = {"loglik": float(gg.log_likelihood_), "Q": float(gg.params_.loc[("lambda_", "Intercept")]),
                                  "sigma": float(np.exp(gg.params_.loc[("sigma_", "Intercept")]))}
    print("lifelines GG", round(gg.log_likelihood_, 4))
except Exception as e:
    res["lifelines_gengamma"] = {"error": str(e)[:300]}; print("lifelines failed:", e)
L = {k: v["loglik"] for k, v in res.items() if "loglik" in v}
res["lr"] = {k: {"stat": 2 * (L["gengamma"] - L[k]), "p": float(stats.chi2.sf(2 * (L["gengamma"] - L[k]), 1))} for k in ("weibull", "lognormal", "gamma")}
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res["lr"], indent=1))
