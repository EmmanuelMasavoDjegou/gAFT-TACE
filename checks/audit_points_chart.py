"""Independent re-implementation (Python, lifelines) of the exploratory 7-predictor points chart and its points-to-survival table.
Refits the lognormal AFT model in the development cohort, rebuilds the chart from category medians, rescores patients,
refits survival on the points and compares every cell with the tables produced by R/15_clinical_tools.R.  Run from code/."""
import json, numpy as np, pandas as pd
from lifelines import LogNormalAFTFitter
from scipy.stats import norm

d = pd.read_csv("data/analysis.csv"); dev = d[d.period == "dev"].copy(); val = d[d.period == "val"].copy()
X = ["lafp", "alb", "lbili", "size", "multi", "varices", "ascites"]
m = LogNormalAFTFitter().fit(dev[X + ["time", "status"]], "time", "status")
b = m.params_.loc["mu_"]; sigma = float(np.exp(m.params_.loc["sigma_"]["Intercept"]))
UNIT = np.log(0.9)
cats = {"afp": ([-np.inf, 20, 200, 1000, np.inf], "lafp", np.log, -1, lambda x: np.exp(x["lafp"])),
        "alb": ([-np.inf, 3.0, 3.5, 4.0, np.inf], "alb", lambda v: v, 1, lambda x: x["alb"]),
        "bili": ([-np.inf, 1, 2, np.inf], "lbili", np.log, -1, lambda x: np.exp(x["lbili"])),
        "size": ([-np.inf, 3, 5, 7, 10, np.inf], "size", lambda v: v, -1, lambda x: x["size"])}
chart = {}
for k, (br, var, f, direction, raw) in cats.items():
    g = pd.cut(raw(dev), br, right=False); ref = raw(dev).groupby(g, observed=False).median().values
    best = ref.min() if direction < 0 else ref.max()
    contrib = b[var] * (f(ref) - f(best))
    chart[k] = np.round(contrib / UNIT).astype(int) if np.sign(b[var]) == direction else np.zeros(len(ref), int)
for k in ["multi", "varices", "ascites"]:
    chart[k] = np.array([0, int(round(b[k] / UNIT)) if b[k] < 0 else 0])
def score(x):
    s = np.zeros(len(x), int)
    for k, (br, var, f, direction, raw) in cats.items():
        s += chart[k][pd.cut(raw(x), br, right=False, labels=False).astype(int)]
    for k in ["multi", "varices", "ascites"]:
        s += chart[k][x[k].astype(int).values]
    return s
dev["pts"] = score(dev); val["pts"] = score(val)
mp = LogNormalAFTFitter().fit(dev[["pts", "time", "status"]], "time", "status")
a0, a1 = mp.params_.loc["mu_"]["Intercept"], mp.params_.loc["mu_"]["pts"]; s2 = float(np.exp(mp.params_.loc["sigma_"]["Intercept"]))
P = np.arange(0, 15); lp = a0 + a1 * P
mine = pd.DataFrame({"points": P, "median": np.exp(lp), "s12": norm.sf((np.log(12) - lp) / s2), "s24": norm.sf((np.log(24) - lp) / s2), "s36": norm.sf((np.log(36) - lp) / s2)})
ref = pd.read_csv("results/aft_tace/points_survival_development.csv").set_index("points").loc[P]
pt_r = pd.read_csv("results/aft_tace/points_chart_development.csv")
order = {"afp": "afp", "alb": "alb", "bili": "bili", "size": "size", "multi": "multi", "varices": "varices", "ascites": "ascites"}
chart_match = all(list(pt_r[pt_r.predictor == k].points) == list(chart[k]) for k in order)
out = {
  "chart_cells_identical_to_R": bool(chart_match),
  "chart": {k: chart[k].tolist() for k in chart},
  "max_points": int(sum(v.max() for v in chart.values())),
  "time_ratio_per_point": float(np.exp(a1)),
  "max_abs_diff_median_months": float(np.max(np.abs(mine["median"].values - ref["median"].values))),
  "max_abs_diff_survival": float(np.max(np.abs(mine[["s12", "s24", "s36"]].values - ref[["surv12", "surv24", "surv36"]].values))),
  "monotone_decreasing_median": bool(np.all(np.diff(mine["median"].values) < 0)),
  "dev_cutoffs_from_median_rule": [int(P[mine["median"].values < 30].min()), int(P[mine["median"].values < 15].min())],
  "spearman_points_vs_predicted_log_time": float(pd.Series(dev["pts"].values).corr(pd.Series(np.asarray(m.predict_median(dev[X])).ravel()), method="spearman")),
}
print(json.dumps(out, indent=1))
json.dump(out, open("results/tables/points_chart_audit_python.json", "w"), indent=1)
