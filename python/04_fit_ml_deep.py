"""05_py_models.py : machine-learning and deep AFT models.
XGBoost AFT (normal / logistic / extreme), random survival forest (nonparametric reference),
DeepAFT (heteroscedastic lognormal likelihood) and deep Gehan rank AFT (semiparametric).
Same folds and output format as the R models: S(t) at t = 1..48 months."""
import json, sys, numpy as np, pandas as pd, torch, xgboost as xgb
from scipy.stats import norm, logistic
from sksurv.ensemble import RandomSurvivalForest
torch.set_num_threads(1); np.random.seed(0)
W = ""
d = pd.read_csv(W + "data/analysis.csv"); sets = json.load(open(W + "data/sets.json"))["sets"]
GRID = np.arange(1, 49); LG = np.log(GRID)
dev = d[d.period == "dev"].reset_index(drop=True); val = d[d.period == "val"].reset_index(drop=True)

def km_step(e, st):
    """Kaplan-Meier of residuals e with status st -> function returning S_e(x)."""
    o = np.argsort(e); e, st = e[o], st[o]; n = len(e); at = n - np.arange(n)
    s = np.cumprod(1 - st / at);
    return lambda x: np.concatenate([[1.0], s])[np.searchsorted(e, x, side="right")]

def run(name, fitfun):
    oof = np.full((len(dev), len(GRID)), np.nan)
    for k in range(1, 6):
        tr, te = dev[dev.fold != k], dev[dev.fold == k]
        oof[(dev.fold == k).values] = fitfun(tr)(te)
    pv = fitfun(dev)(val)
    cols = [f"S{t}" for t in GRID]
    out = pd.concat([pd.DataFrame(oof, columns=cols).assign(id=dev.id.values, set="oof"),
                     pd.DataFrame(pv, columns=cols).assign(id=val.id.values, set="val")])
    out[["id", "set"] + cols].to_csv(W + f"results/preds/{name}.csv", index=False); print(name, "done", flush=True)

def Xmat(tr, vars):
    mu, sd = tr[vars].mean(), tr[vars].std().replace(0, 1)
    return lambda df: ((df[vars] - mu) / sd).values.astype(np.float32)

# ---------------- XGBoost AFT ----------------
def fit_xgb(vars, dist):
    F = {"normal": norm.cdf, "logistic": logistic.cdf, "extreme": lambda z: 1 - np.exp(-np.exp(z))}[dist]
    def fit(tr):
        X = tr[vars].values; lo = np.log(tr.time.values); hi = np.where(tr.status.values == 1, lo, np.inf)
        def dm(i): m = xgb.DMatrix(X[i]); m.set_float_info("label_lower_bound", np.exp(lo[i])); m.set_float_info("label_upper_bound", np.exp(hi[i])); return m
        rng = np.random.default_rng(1); idx = rng.permutation(len(tr)); cut = int(.8 * len(tr)); a, b = idx[:cut], idx[cut:]
        best = None
        for depth in (1, 2, 3):
            for scale in (0.8, 1.0, 1.2):
                p = dict(objective="survival:aft", eval_metric="aft-nloglik", aft_loss_distribution=dist,
                         aft_loss_distribution_scale=scale, max_depth=depth, eta=0.03, subsample=0.8,
                         colsample_bynode=0.8, min_child_weight=5, reg_lambda=1.0, seed=1, nthread=1)
                bst = xgb.train(p, dm(a), 2000, evals=[(dm(b), "v")], early_stopping_rounds=100, verbose_eval=False)
                if best is None or bst.best_score < best[0]: best = (bst.best_score, p, bst.best_iteration + 1)
        bst = xgb.train(best[1], dm(np.arange(len(tr))), best[2]); sc = best[1]["aft_loss_distribution_scale"]
        def pred(te):
            mu = np.log(bst.predict(xgb.DMatrix(te[vars].values)))
            return 1 - F((LG[None, :] - mu[:, None]) / sc)
        return pred
    return fit

# ---------------- random survival forest (nonparametric reference) ----------------
def fit_rsf(vars):
    def fit(tr):
        y = np.array(list(zip(tr.status.astype(bool), tr.time)), dtype=[("e", bool), ("t", float)])
        m = RandomSurvivalForest(n_estimators=500, min_samples_leaf=15, max_features="sqrt", random_state=1, n_jobs=1).fit(tr[vars].values, y)
        def pred(te):
            fs = m.predict_survival_function(te[vars].values)
            return np.array([[f(min(max(t, f.x[0]), f.x[-1])) for t in GRID] for f in fs])
        return pred
    return fit

# ---------------- deep AFT models ----------------
class MLP(torch.nn.Module):
    def __init__(self, p, out, h=32, drop=0.2):
        super().__init__()
        self.net = torch.nn.Sequential(torch.nn.Linear(p, h), torch.nn.ReLU(), torch.nn.Dropout(drop),
                                       torch.nn.Linear(h, h), torch.nn.ReLU(), torch.nn.Dropout(drop), torch.nn.Linear(h, out))
    def forward(self, x): return self.net(x)

def lognormal_nll(o, lt, st):
    mu, ls = o[:, 0], o[:, 1].clamp(-3, 3); s = ls.exp(); z = (lt - mu) / s
    logpdf = -0.5 * z**2 - ls - 0.9189385; logS = torch.special.log_ndtr(-z)
    return -(st * logpdf + (1 - st) * logS).mean()

def gehan_loss(o, lt, st):
    e = lt - o[:, 0]; diff = e[None, :] - e[:, None]          # diff[i,j] = e_j - e_i
    return (st[:, None] * torch.relu(diff)).mean()

def train_net(Xtr, lt, st, kind, seed, wd=1e-3, epochs=600):
    torch.manual_seed(seed); rng = np.random.default_rng(seed); n = len(lt)
    idx = rng.permutation(n); a, b = idx[: int(.8 * n)], idx[int(.8 * n):]
    X = torch.tensor(Xtr); LT = torch.tensor(lt, dtype=torch.float32); ST = torch.tensor(st, dtype=torch.float32)
    net = MLP(X.shape[1], 2 if kind == "lognormal" else 1)
    with torch.no_grad():                                   # sensible starting point for the location
        net.net[-1].bias[0] = float(np.mean(lt));
        if kind == "lognormal": net.net[-1].bias[1] = 0.0
    opt = torch.optim.Adam(net.parameters(), lr=3e-3, weight_decay=wd)
    loss = lognormal_nll if kind == "lognormal" else gehan_loss
    best, state, wait = np.inf, None, 0
    for ep in range(epochs):
        net.train(); opt.zero_grad(); l = loss(net(X[a]), LT[a], ST[a]); l.backward(); opt.step()
        net.eval()
        with torch.no_grad(): v = loss(net(X[b]), LT[b], ST[b]).item()
        if v < best - 1e-5: best, state, wait = v, {k: t.clone() for k, t in net.state_dict().items()}, 0
        else:
            wait += 1
            if wait > 50: break
    net.load_state_dict(state); net.eval(); return net

def fit_deep(vars, kind, n_ens=5):
    def fit(tr):
        xf = Xmat(tr, vars); Xtr = xf(tr); lt = np.log(tr.time.values).astype(np.float32); st = tr.status.values.astype(np.float32)
        nets = [train_net(Xtr, lt, st, kind, s) for s in range(n_ens)]
        if kind == "gehan":
            with torch.no_grad(): mu_tr = np.mean([n(torch.tensor(Xtr))[:, 0].numpy() for n in nets], 0)
            Se = km_step(lt - mu_tr, st)
        def pred(te):
            Xte = torch.tensor(xf(te))
            with torch.no_grad(): outs = [n(Xte).numpy() for n in nets]
            if kind == "lognormal":   # average survival curves over the ensemble
                return np.mean([1 - norm.cdf((LG[None, :] - o[:, [0]]) / np.exp(np.clip(o[:, [1]], -3, 3))) for o in outs], 0)
            mu = np.mean([o[:, 0] for o in outs], 0)
            return Se(LG[None, :] - mu[:, None])
        return pred
    return fit

jobs = {}
for s in ("S7", "SALL"):
    for dist in ("normal", "logistic", "extreme"): jobs[f"ML_xgbAFT_{dist}_{s}"] = fit_xgb(sets[s], dist)
    jobs[f"ML_rsf_{s}"] = fit_rsf(sets[s])
    jobs[f"DEEP_deepAFT_lognormal_{s}"] = fit_deep(sets[s], "lognormal")
    jobs[f"DEEP_deepAFT_gehan_{s}"] = fit_deep(sets[s], "gehan")
only = sys.argv[1:]
for nm, f in jobs.items():
    if not only or any(o in nm for o in only): run(nm, f)
