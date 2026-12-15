"""Cross-check numbers quoted in the manuscript text against the result files (run from code/)."""
import json, re, pandas as pd
tex = open("../latex/main.tex").read()
S = json.load(open("results/aft_tace/summary.json"))
v = pd.read_csv("results/aft_tace/validation.csv").set_index("model")
a = pd.read_csv("results/all_models.csv"); x = a[a.model != "REF_mHAP3_cox"]
tr = pd.read_csv("results/aft_tace/time_ratios.csv"); dist = pd.read_csv("results/aft_tace/distribution_choice.csv").set_index("distribution")
pp = pd.read_csv("results/tables/prospective_precision.csv"); pw = json.load(open("results/tables/prospective_power.json"))
gv = pd.read_csv("results/aft_tace/risk_groups_validation.csv").set_index("group"); ps = pd.read_csv("results/aft_tace/points_survival.csv")
auc = pd.read_csv("results/aft_tace/validation_auc.csv"); sel = json.load(open("results/selection.json"))
A, M, R = v.loc["AFT-TACE"], v.loc["mHAP-III (published, Cox)"], v.loc["mHAP-III, AFT-recalibrated"]
ta = tr[tr.fit == "all"].set_index("term")
f = lambda z, k=3: f"{z:.{k}f}"
checks = {
  "n=621 dev": S["n_dev"] == 621, "552 deaths": S["deaths_dev"] == 552, "n=385": S["n_val"] == 385, "266 deaths": S["deaths_val"] == 266,
  "PH p=0.006": f(S["ph_mhap3_p"]) == "0.006", "Cox7 global p<0.001": S["ph_cox7_global_p"] < 0.001,
  "AFP PH p=0.002": f(S["ph_cox7_terms"]["lafp"]) == "0.002", "size PH p=0.004": f(S["ph_cox7_terms"]["size"]) == "0.004",
  "varices PH p=0.006": f(S["ph_cox7_terms"]["varices"]) == "0.006",
  "QQ 0.85": f(S["qq_tr_multi"], 2) == "0.85", "QQ 0.65": f(S["qq_tr_afp"], 2) == "0.65",
  "54 of 61": (x.dIBS < 0).sum() == 54 and len(x) == 61, "26 nominal": (x.p_IBS < 0.05).sum() == 26, "none Holm": (x.p_IBS_holm < 0.05).sum() == 0,
  "C range 0.649-0.682": f(x.C.min()) == "0.649" and f(x.C.max()) == "0.682",
  "SL CV IBS 0.158": f(a.set_index("model").loc["ENS_superlearner", "IBS_cv"]) == "0.158",
  "SL -2.9%": f(v.loc["Super learner (Stage 1 primary)", "rel_IBS"], 1) == "-2.9",
  "SL CI": f(v.loc["Super learner (Stage 1 primary)", "dIBS_lo"], 4) == "-0.0104" and f(v.loc["Super learner (Stage 1 primary)", "dIBS_hi"], 4) == "0.0007",
  "SL p 0.080": f(v.loc["Super learner (Stage 1 primary)", "p_IBS"]) == "0.080", "SL C 0.669": f(v.loc["Super learner (Stage 1 primary)", "C"]) == "0.669",
  "SL weight 0.54": sel["superlearner_weights"]["PAR_loglogistic_spline_S7"] == 0.54,
  "Q 0.57 (0.36-0.77)": f(S["gg_Q"], 2) == "0.57" and f(S["gg_Q_ci"][0], 2) == "0.36" and f(S["gg_Q_ci"][1], 2) == "0.77",
  "CV IBS 0.1600/0.1599/0.1603": [f(a.set_index("model").loc[m, "IBS_cv"], 4) for m in ["PAR_gengamma_S7", "PAR_loglogistic_S7", "PAR_lognormal_S7"]] == ["0.1600", "0.1599", "0.1603"],
  "gap 0.0024": f(a.set_index("model").loc["PAR_lognormal_S7", "IBS_cv"] - a.set_index("model").loc["ENS_superlearner", "IBS_cv"], 4) == "0.0024",
  "5 deviance": S["n_dev_resid_beyond3"] == 5,
  "TR AFP 0.80 (0.76-0.84)": [f(ta.loc["lafp", c], 2) for c in ["TR", "lo", "hi"]] == ["0.80", "0.76", "0.84"],
  "TR size 0.91 (0.89-0.94), 8.5%": [f(ta.loc["size", c], 2) for c in ["TR", "lo", "hi"]] == ["0.91", "0.89", "0.94"] and f(100 * (1 - ta.loc["size", "TR"]), 1) == "8.5",
  "TR multi 0.89 (0.80-0.99)": [f(ta.loc["multi", c], 2) for c in ["TR", "lo", "hi"]] == ["0.89", "0.80", "0.99"],
  "TR alb 1.26 (1.13-1.41)": [f(ta.loc["alb", c], 2) for c in ["TR", "lo", "hi"]] == ["1.26", "1.13", "1.41"],
  "TR bili 0.90 (0.83-0.98)": [f(ta.loc["lbili", c], 2) for c in ["TR", "lo", "hi"]] == ["0.90", "0.83", "0.98"],
  "TR ascites 0.73 (0.59-0.91)": [f(ta.loc["ascites", c], 2) for c in ["TR", "lo", "hi"]] == ["0.73", "0.59", "0.91"],
  "TR varices 1.31 (1.17-1.47)": [f(ta.loc["varices", c], 2) for c in ["TR", "lo", "hi"]] == ["1.31", "1.17", "1.47"],
  "boot slope 0.98, C 0.653/0.658": f(S["internal"]["slope"], 2) == "0.98" and f(S["internal"]["C_corr"]) == "0.653" and f(S["internal"]["C_app"]) == "0.658",
  "IBS 0.167->0.159": f(M.IBS) == "0.167" and f(A.IBS) == "0.158",
  "dIBS -0.0082 (-0.0132,-0.0031) p=0.010": [f(A[c], 4) for c in ["dIBS", "dIBS_lo", "dIBS_hi"]] == ["-0.0082", "-0.0132", "-0.0031"] and f(A.p_IBS) == "0.010",
  "-4.9%": f(A.rel_IBS, 1) == "-4.9",
  "Brier24 0.216->0.203; -0.0133 (-0.0217,-0.0045) p=0.006": f(M.Brier24) == "0.216" and f(A.Brier24) == "0.203" and [f(A[c], 4) for c in ["dBrier24", "dBrier24_lo", "dBrier24_hi"]] == ["-0.0133", "-0.0217", "-0.0045"] and f(A.p_Brier24) == "0.006",
  "6.1% Brier24": f(100 * A.dBrier24 / M.Brier24, 1) == "-6.1",
  "OE 1.12 (1.02-1.24) vs 1.21 (1.10-1.33)": [f(A[c], 2) for c in ["OE24", "OE24_lo", "OE24_hi"]] == ["1.12", "1.02", "1.24"] and [f(M[c], 2) for c in ["OE24", "OE24_lo", "OE24_hi"]] == ["1.21", "1.10", "1.33"],
  "C 0.680 (0.646-0.714) vs 0.671 (0.638-0.702)": [f(A[c]) for c in ["C", "C_lo", "C_hi"]] == ["0.680", "0.646", "0.714"] and [f(M[c]) for c in ["C", "C_lo", "C_hi"]] == ["0.671", "0.638", "0.702"],
  "dC CI (-0.009, 0.028)": f(A.dC_lo) == "-0.009" and f(A.dC_hi) == "0.028",
  "AUC24 0.751 vs 0.740": f(auc[(auc.model == "AFT-TACE") & (auc.times == 24)].AUC.iloc[0]) == "0.751" and f(auc[(auc.model == "mHAP-III (published, Cox)") & (auc.times == 24)].AUC.iloc[0]) == "0.740",
  "LR 13.2 / 1.0": f(S["lr_aft_given_mhap"], 1) == "13.2" and f(S["lr_mhap_given_aft"], 1) == "1.0",
  "NB 0.034": f(S["nb_mean_diff_30_70"]) == "0.034",
  "recal -2.3% p=0.002": f(R.rel_IBS, 1) == "-2.3" and f(R.p_IBS) == "0.002",
  "vs recal -0.0044 (-0.0089,0.0004) p=0.064": [f(z, 4) for z in S["aft_vs_mhapaft_IBS"][:3]] == ["-0.0044", "-0.0089", "0.0004"] and f(S["aft_vs_mhapaft_IBS"][3]) == "0.064",
  "vs recal 2.7%": f(100 * S["aft_vs_mhapaft_IBS"][0] / R.IBS, 1) == "-2.7",
  "Cox7 -3.1%": f(v.loc["Cox, 7 variables", "rel_IBS"], 1) == "-3.1",
  "sens 4.2/3.8/4.0, p<=0.014": [f(v.loc[m, "rel_IBS"], 1) for m in ["Sensitivity: log-logistic errors", "Sensitivity: generalized gamma errors", "Sensitivity: without varices"]] == ["-4.2", "-3.8", "-4.0"] and v.loc[[m for m in v.index if m.startswith("Sens")], "p_IBS"].max() <= 0.014,
  "points C 0.665, IBS 0.162, -2.6%, p 0.060": f(S["points_val"]["C"]) == "0.665" and f(S["points_val"]["IBS"]) == "0.162" and f(100 * S["points_val"]["dIBS_vs_mhap"][0] / M.IBS, 1) == "-2.6" and f(S["points_val"]["dIBS_vs_mhap"][3]) == "0.060",
  "max points 21; median 55 -> 12 at 13": S["maxpoints"] == 21 and round(ps.loc[0, "median"]) == 55 and round(ps.loc[13, "median"]) == 12,
  "groups 69/42/11; 34.7/20.8/15.4": [round(100 * gv.loc[g, "s24"]) for g in ["Low", "Intermediate", "High"]] == [69, 42, 11] and [f(gv.loc[g, "median"], 1) for g in ["Low", "Intermediate", "High"]] == ["34.7", "20.8", "15.4"],
  "group cuts 6, 11": S["group_cut_dev"] == [6, 11],
  "prospective 31 / 18 deaths": int(pp.deaths_median[1]) == 31 and int(pp.deaths12_median[1]) == 18,
  "O/E 0.70-1.62; slope 0.34-1.61": f(pp.OE12_lo[1], 2) == "0.70" and f(pp.OE12_hi[1], 2) == "1.62" and f(pp.slope12_lo[1], 2) == "0.34" and f(pp.slope12_hi[1], 2) == "1.61",
  "power 20%, n 875": round(100 * pp.power_dBrier12[1]) == 20 and pw["n_for_80pct_power_dBrier12"] == 875,
}
bad = [k for k, ok in checks.items() if not ok]
print(f"{len(checks) - len(bad)}/{len(checks)} checks passed"); [print("FAILED:", b) for b in bad]

# ---- claims from the comparison with Campani et al. (script 10) ----
C = json.load(open("results/campani/summary.json")); A = pd.read_csv("results/campani/benchmark_full_cohort.csv").set_index("system")
D = pd.read_csv("results/campani/benchmark_validation_cohort.csv").set_index("system"); G = pd.read_csv("results/campani/primary_comparison.csv").set_index("model")
Wr = pd.read_csv("results/campani/rolling_validation.csv"); co = C["cohort"]; ap = G.loc["AFT-TACE"]; pub = G.loc["mHAP-III, published predictions"]
pb = C["published_mhap3"]
c2 = {
  "mHAP-III LRT 145.0, first": f(A.loc["mHAP3", "LRT"], 1) == "145.0" and A.drop("AFT").LRT.idxmax() == "mHAP3",
  "rho 0.81": f(C["spearman_rank"], 2) == "0.81", "C 0.640": f(A.loc["mHAP3", "C"]) == "0.640",
  "PH mHAP-III <0.001, BCLC <0.001, mHAP-II 0.039": A.loc["mHAP3", "PH_p"] < 0.001 and A.loc["BCLC", "PH_p"] < 0.001 and f(A.loc["mHAP2", "PH_p"]) == "0.039",
  "BCLC 6th": int(A.drop("AFT").LRT.rank(ascending=False)["BCLC"]) == 6,
  "published 79.2/83.5, 37.9/39.9, 17.3/18.4": [f(100 * pb[k][0], 1) + "/" + f(100 * pb[k][1], 1) for k in ["12", "36", "60"]] == ["79.2/83.5", "37.9/39.9", "17.3/18.4"],
  "val LRT 91.2 vs 78.8, AIC 12.3": f(D.loc["AFT", "LRT"], 1) == "91.2" and f(D.loc["mHAP3", "LRT"], 1) == "78.8" and f(D.loc["mHAP3", "AIC"] - D.loc["AFT", "AIC"], 1) == "12.3",
  "Brier12 0.134 vs 0.137; -0.0029 (-0.0081, 0.0026) p 0.29": f(ap.Brier12) == "0.134" and f(pub.Brier12) == "0.137" and [f(ap[c], 4) for c in ["d12", "d12_lo", "d12_hi"]] == ["-0.0029", "-0.0081", "0.0026"] and f(ap.p12, 2) == "0.29",
  "Brier36 0.202 vs 0.203; -0.0005 (-0.0097, 0.0084) p 0.96": f(ap.Brier36) == "0.202" and f(pub.Brier36) == "0.203" and [f(ap[c], 4) for c in ["d36", "d36_lo", "d36_hi"]] == ["-0.0005", "-0.0097", "0.0084"] and f(ap.p36, 2) == "0.96",
  "O/E 1.15/1.11 vs 0.90/1.05; slopes 0.91 vs 1.55": [f(ap.OE12, 2), f(ap.OE36, 2), f(pub.OE12, 2), f(pub.OE36, 2), f(ap.slope12, 2), f(pub.slope12, 2)] == ["1.15", "1.11", "0.90", "1.05", "0.91", "1.55"],
  "local Cox +0.0055 p 0.026": f(G.loc["mHAP-III, Cox baseline re-estimated", "d36"], 4) == "0.0055" and f(G.loc["mHAP-III, Cox baseline re-estimated", "p36"]) == "0.026",
  "NB 0.005 / 0.011": f(C["nb_diff_12"][0]) == "0.005" and f(C["nb_diff_36"][0]) == "0.011",
  "rolling -0.0070 (-0.0102,-0.0038), -4.8%, I2 0": [f(z, 4) for z in C["rolling_pooled_dIBS"][:3]] == ["-0.0070", "-0.0102", "-0.0038"] and C["rolling_pooled_dIBS"][3] < 0.001 and f(C["rolling_rel_IBS"], 1) == "-4.8" and C["rolling_pooled_dIBS"][5] == 0,
  "all 4 windows negative": (Wr.dIBS < 0).all(),
  "vs recal -0.0033 (-0.0059,-0.0008) p 0.011": [f(z, 4) for z in C["rolling_pooled_vs_recal"][:3]] == ["-0.0033", "-0.0059", "-0.0008"] and f(C["rolling_pooled_vs_recal"][3]) == "0.011",
  "vs published pooled -0.0002 / +0.0001, p>0.9": f(C["rolling_vs_published_12"][0], 4) == "-0.0002" and f(C["rolling_vs_published_36"][0], 4) == "0.0001" and min(C["rolling_vs_published_12"][3], C["rolling_vs_published_36"][3]) > 0.9,
  "dC pooled +0.006 (-0.008, 0.020)": [f(z) for z in C["rolling_pooled_dC"][:3]] == ["0.006", "-0.008", "0.020"],
  "age HR 1.00 p 0.36; AFT p 0.97": f(C["add_age"][2], 2) == "1.00" and f(C["add_age"][1], 2) == "0.36" and f(C["add_age_to_aft"][1], 2) == "0.97",
  "response LRT 52.3, n 988, HR 1.46/1.00/2.12": f(C["add_response"]["LRT"], 1) == "52.3" and C["add_response"]["n"] == 988 and [f(C["add_response"]["HR"][k], 2) for k in ["responsePR", "responseSD", "responsePD"]] == ["1.46", "1.00", "2.12"],
  "response val C 0.674 vs 0.678; +0.0024 (-0.0033, 0.0076)": f(C["landmark_response_val"][2]) == "0.674" and f(C["landmark_response_val"][1]) == "0.678" and [f(C["landmark_response_val"][k], 4) for k in [5, 6, 7]] == ["0.0024", "-0.0033", "0.0076"],
  "cohort 61, 95.5% HCV, 29.6 m": round(co["age"]) == 61 and f(co["HCV"], 1) == "95.5" and f(co["median_os"], 1) == "29.6",
}
bad2 = [k for k, ok in c2.items() if not ok]
print(f"{len(c2) - len(bad2)}/{len(c2)} Campani-comparison checks passed"); [print("FAILED:", b) for b in bad2]

# ---- residual diagnostics (script 13) and cohort overview (script 12) ----
import math
rh = lambda x: math.floor(x + 0.5)   # conventional rounding (half up)
Rd = json.load(open("results/tables/residual_diagnostics.json")); Co = json.load(open("results/tables/cohort_overview.json"))
c3 = {
  "deviance: 8 beyond 3, 15 beyond 2.5, max TR change 6.3%": Rd["n_deviance_beyond3"] == 8 and Rd["n_deviance_beyond2_5"] == 15 and f(Rd["max_change_time_ratio_pct"], 1) == "6.3",
  "martingale curvature p: AFP 0.11, alb 0.002, bili 0.18, size 0.15": [f(Rd["martingale_quad_p"][k], 2 if k != 1 else 3) for k in range(4)] == ["0.11", "0.002", "0.18", "0.15"],
  "splines vs linear: LR 14.2, 8 df, p 0.076": f(Rd["spline_vs_linear"][0], 1) == "14.2" and Rd["spline_vs_linear"][1] == 8 and f(Rd["spline_vs_linear"][2]) == "0.076",
  "Schoenfeld: AFP 0.002, size 0.004, varices 0.006, global <0.001": [f(Rd["schoenfeld_p"][k]) for k in ["lafp", "size", "varices"]] == ["0.002", "0.004", "0.006"] and Rd["schoenfeld_p"]["GLOBAL"] < 0.001,
  "spline validation IBS 0.163 vs 0.158": f(a.set_index("model").loc["PAR_lognormal_spline_S7", "IBS"]) == "0.163" and f(a.set_index("model").loc["PAR_lognormal_S7", "IBS"]) == "0.158",
  "per year 208 (2019) / 241 (2022)": Co["per_year"]["2019"] == 208 and Co["per_year"]["2022"] == 241,
  "ALBI 68-85 -> 50-62; multi 41-55 -> 31-37": [rh(min(Co["albi2"][:6])), rh(max(Co["albi2"][:6])), rh(min(Co["albi2"][6:])), rh(max(Co["albi2"][6:])), rh(min(Co["multi"][:7])), rh(max(Co["multi"][:7])), rh(min(Co["multi"][7:])), rh(max(Co["multi"][7:]))] == [68, 85, 50, 62, 41, 55, 31, 37],
  "median OS 31.3 / 27.5, log-rank 0.003": Co["median_os"]["dev"] == 31.3 and Co["median_os"]["val"] == 27.5 and f(Co["logrank_p"]) == "0.003",
  "AFP 38, 0.7 to 285,208": round(Co["afp"][0]) == 38 and f(Co["afp"][1], 1) == "0.7" and round(Co["afp"][2]) == 285208,
  "correlations -0.40, -0.31": f(Co["cor"]["bili_plt"], 2) == "-0.40" and f(Co["cor"]["bili_alb"], 2) == "-0.31",
  "missing: platelets 14, hemoglobin 16, GGT 93, ALT 62": round(Co["missing"]["Platelets"]) == 14 and round(Co["missing"]["Hemoglobin"]) == 16 and round(Co["missing"]["GGT"]) == 93 and round(Co["missing"]["ALT"]) == 62,
}
bad3 = [k for k, ok in c3.items() if not ok]
print(f"{len(c3) - len(bad3)}/{len(c3)} residual and cohort-overview checks passed"); [print("FAILED:", b) for b in bad3]

# ---- audit analyses (script 14) and development-model clinical tools (script 15), used by the revised manuscript ----
Au = json.load(open("results/tables/audit.json")); Ct = json.load(open("results/tables/clinical_tools.json"))
gv2 = pd.DataFrame(Ct["groups"]).set_index("group"); ps2 = pd.read_csv("results/aft_tace/points_survival_development.csv")
td = tr[tr.fit != "all"].set_index("term")
c4 = {
  "dev LRT varices+ascites 17.7, 2 df, p<0.001": f(Au["dev_add_varices_ascites"][0], 1) == "17.7" and Au["dev_add_varices_ascites"][2] < 0.001,
  "dev varices 15.5 p<0.001; ascites 2.4 p 0.12": f(Au["dev_add_varices"][0], 1) == "15.5" and Au["dev_add_varices"][2] < 0.001 and f(Au["dev_add_ascites"][0], 1) == "2.4" and f(Au["dev_add_ascites"][2], 2) == "0.12",
  "dev AIC 5,062 vs 5,049": [round(z) for z in Au["dev_AIC"]] == [5062, 5049],
  "imputed 137/163/18/14/13/3; pAFT predictors complete": [Au["imputed"][k] for k in ["platelets", "hemoglobin", "htn", "smoking", "dm", "daa"]] == [137, 163, 18, 14, 13, 3] and sum(Au["paft_predictors_missing"]) == 0,
  "dev TRs 0.79/1.18/0.91/0.92/1.35/0.79 (21%,18%,9%,8%,35%,21%)": [f(td.loc[k, "TR"], 2) for k in ["lafp", "alb", "lbili", "size", "varices", "ascites"]] == ["0.79", "1.18", "0.91", "0.92", "1.35", "0.79"],
  "varices TR val-only 1.29 (1.08-1.55)": [f(z, 2) for z in Au["varices_TR"]["validation"]] == ["1.29", "1.08", "1.55"],
  "varices TR dev 1.35 (1.16-1.56)": [f(z, 2) for z in Au["varices_TR"]["development"]] == ["1.35", "1.16", "1.56"],
  "varices HR 0.64 (0.47-0.88) then 0.81 (0.64-1.04)": [f(z, 2) for z in Au["varices_HR_by_period"]["first_24m"]] == ["0.64", "0.47", "0.88"] and [f(z, 2) for z in Au["varices_HR_by_period"]["after_24m"]] == ["0.81", "0.64", "1.04"],
  "varices profile plt 90 vs 122, ascites 8.9 vs 4.8, size 3.5 vs 4.0, AFP 28 vs 45": [round(z) for z in Au["varices_profile"]["platelets"][:2]] == [90, 122] and [f(z, 1) for z in Au["varices_profile"]["ascites"][:2]] == ["8.9", "4.8"] and Au["varices_profile"]["size"][:2] == [3.5, 4] and [round(z) for z in Au["varices_profile"]["afp"][:2]] == [28, 45],
  "varices crude median 38.3 vs 27.2": f(Au["varices_crude_median"][1], 1) == "38.3" and f(Au["varices_crude_median"][0], 1) == "27.2",
  "mHAP-III R2 0.98": f(Au["mhap3_r2_vs_components"], 2) == "0.98",
  "Uno C 0.713/0.708, 0.676/0.667": [f(Au["uno_C"][k]) for k in ["paft_12", "mhap_12", "paft_36", "mhap_36"]] == ["0.713", "0.708", "0.676", "0.667"],
  "dev points: max 18, TR/point 0.88, cuts 6 and 11": Ct["max_points"] == 18 and f(Ct["time_ratio_per_point"], 2) == "0.88" and Ct["cuts"] == [6, 11],
  "dev points median 57 at 0, 10 at 14": round(ps2.loc[0, "median"]) == 57 and round(ps2.loc[14, "median"]) == 10,
  "groups obs 69 (63-76)/42 (35-51)/11 (3-39); pred 72/47/24; n 205/161/19": [rh(100 * gv2.loc[g, c]) for g in ["Low", "Intermediate", "High"] for c in ["obs24", "lo24", "hi24"]] == [69, 63, 76, 42, 35, 51, 11, 3, 39] and [rh(100 * gv2.loc[g, "pred24"]) for g in ["Low", "Intermediate", "High"]] == [72, 47, 24] and list(gv2.n) == [205, 161, 19],
  "groups log-rank p<0.001": Ct["logrank_p"] < 0.001,
}
bad4 = [k for k, ok in c4.items() if not ok]
print(f"{len(c4) - len(bad4)}/{len(c4)} audit and clinical-tool checks passed"); [print("FAILED:", b) for b in bad4]

# ---- revised manuscript (v3): development-only pAFT-TACE (scripts 16-20); each value is checked against the output file AND found in the text ----
T3 = open("../latex/body_v3.tex").read()
LS = json.load(open("results/leakfree/summary.json")); NR = json.load(open("results/leakfree/nested_rolling.json"))
PO = json.load(open("results/leakfree/primary_outputs.json")); IV = json.load(open("results/leakfree/imputation_varices_audit.json"))
VV = pd.read_csv("results/leakfree/validation_leakage_free.csv").set_index("model"); RW = pd.read_csv("results/leakfree/rolling_reselected.csv")
pa, pu, ex = VV.loc["pAFT-TACE (development-only)"], VV.loc["mHAP-III, published predictions"], VV.loc["Exploratory 7-predictor lognormal"]
s4 = lambda z: f"{z:+.4f}".replace("+", "+") if z >= 0 else f"{z:.4f}"
def t(*strs): return all(x in T3 for x in strs)
fa = LS["family_aic"]
c5 = {
  "family AIC 5,031.1 / 5,039.4 / 5,041.5 / 5,062.5": [f"{fa[k]:,.1f}" for k in ["gengamma", "loglogistic", "weibull", "lognormal"]] == ["5,031.1", "5,039.4", "5,041.5", "5,062.5"] and t("5,031.1", "5,039.4", "5,041.5", "5,062.5"),
  "Q 0.62 (0.41-0.84)": f(LS["Q"], 2) == "0.62" and [f(z, 2) for z in LS["Q_ci"]] == ["0.41", "0.84"] and t("$Q=0.62$ (95\\% CI 0.41--0.84)"),
  "stepwise path": [m for m in [p["move"] for p in LS["path"]]] == ["start", "+varices", "+smoking", "+hgb", "+htn", "+lcr"] and [f"{p['AIC']:,.1f}" for p in LS["path"]][1:] == ["5,020.3", "5,016.3", "5,011.0", "5,010.2", "5,009.7"] and t("5,020.3", "5,016.3", "5,011.0", "5,010.2", "5,009.7"),
  "BIC adds varices only": LS["spec_vars"]["Sensitivity: BIC selection"] == ["lafp", "alb", "lbili", "size", "multi", "varices"],
  "TR text (dev)": [PO["tr_scaled"][k][0] for k in ["lafp", "alb", "htn", "lcr", "varices"]] == ["0.80 (0.75--0.85)", "1.12 (0.99--1.26)", "0.90 (0.80--1.02)", "1.11 (0.97--1.27)", "1.27 (1.12--1.45)"] and t("1.12, 95\\% CI 0.99--1.26", "0.90, 0.80--1.02", "1.11 per doubling, 0.97--1.27") and PO["tr_scaled"]["lcr"][1].startswith("0.99"),
  "TR percents 20/8/14/12/19/5/27": [round(100 * (1 - float(PO["tr_scaled"][k][0][:4]))) for k in ["lafp", "size", "multi", "lbili", "smoking"]] == [20, 8, 14, 12, 19] and PO["tr_scaled"]["hgb"][0][:4] == "1.05",
  "nested CV 170.6/168.9/145.0; C 0.652": [f(NR["nested_cv"][i][0], 1) for i in range(3)] == ["170.6", "168.9", "145.0"] and f(NR["nested_cv"][0][2]) == "0.652",
  "nested CV selection 10/10 varices hgb smoking inr ascites; CP-B 7, DM 5, HTN 1": all(NR["nested_cv_selection_frequency"][k] == 10 for k in ["varices", "hgb", "smoking", "inr", "ascites"]) and [NR["nested_cv_selection_frequency"][k] for k in ["childB", "dm", "htn"]] == [7, 5, 1] and NR["nested_cv_family_frequency"]["gengamma"] == 10,
  "diagnostics: Schoenfeld 0.003/0.014/0.013/0.002": [f(PO["schoenfeld_p"][k]) for k in ["lafp", "size", "varices", "GLOBAL"]] == ["0.003", "0.014", "0.013", "0.002"] and t("$p=0.003$", "$p=0.014$", "$p=0.013$", "global $p=0.002$"),
  "deviance 4 >3 positive, 11 >2.5, 3.3%": PO["n_deviance_beyond3"] == 4 and PO["n_deviance_beyond3_positive"] == 4 and PO["n_deviance_beyond2_5"] == 11 and f(PO["max_change_time_ratio_pct"], 1) == "3.3",
  "martingale p 0.085/0.13/0.095/0.29/0.45; alb 0.006": [f(PO["martingale_quad_p"][k], 3) for k in ["lafp", "size"]] == ["0.085", "0.095"] and [f(PO["martingale_quad_p"][k], 2) for k in ["lbili", "hgb", "lcr"]] == ["0.13", "0.29", "0.45"] and f(PO["martingale_quad_p"]["alb"]) == "0.006",
  "splines 27.6, 12 df, p 0.006": f(PO["spline_vs_linear"][0], 1) == "27.6" and PO["spline_vs_linear"][1] == 12 and f(PO["spline_vs_linear"][2]) == "0.006",
  "nomogram reproduces model": PO["nomogram_check_max_abs_diff_S24"] < 1e-9,
  "val LR 82.6 vs 78.8, AIC 3.8": f(pa.LRT, 1) == "82.6" and f(pu.LRT, 1) == "78.8" and f(-pa.dAIC_vs_mhap, 1) == "3.8",
  "added info 8.0 p 0.005 / 4.2 p 0.040": f(LS["added_info"][0], 1) == "8.0" and f(LS["added_info_p"][0]) == "0.005" and f(LS["added_info"][1], 1) == "4.2" and f(LS["added_info_p"][1]) == "0.040",
  "C 0.670 vs 0.671, diff -0.001 (-0.022, 0.019); Uno 0.710/0.708, 0.666/0.667": [f(pa.C12), f(pu.C12), f(pa.dC), f(pa.dC_lo), f(pa.dC_hi)] == ["0.670", "0.671", "-0.001", "-0.022", "0.019"] and [f(pa.Uno12), f(pu.Uno12), f(pa.Uno36), f(pu.Uno36)] == ["0.710", "0.708", "0.666", "0.667"],
  "Brier12 0.137/0.137 +0.0001 (-0.0059, 0.0064) p 0.97": [f(pa.Brier12), f(pu.Brier12), f(pa.d12, 4), f(pa.d12_lo, 4), f(pa.d12_hi, 4), f(pa.p12, 2)] == ["0.137", "0.137", "0.0001", "-0.0059", "0.0064", "0.97"],
  "Brier36 0.210/0.203 +0.0076 (-0.0032, 0.0189) p 0.16": [f(pa.Brier36), f(pu.Brier36), f(pa.d36, 4), f(pa.d36_lo, 4), f(pa.d36_hi, 4), f(pa.p36, 2)] == ["0.210", "0.203", "0.0076", "-0.0032", "0.0189", "0.16"],
  "IBS vs local -0.0026 (-0.0073, 0.0028) p 0.32": [f(pa.dIBS_local, 4), f(pa.dIBS_local_lo, 4), f(pa.dIBS_local_hi, 4), f(pa.p_IBS_local, 2)] == ["-0.0026", "-0.0073", "0.0028", "0.32"],
  "O/E 1.28/1.17, slopes 1.00/0.99": [f(pa.OE12, 2), f(pa.OE36, 2), f(pa.slope12, 2), f(pa.slope36, 2)] == ["1.28", "1.17", "1.00", "0.99"],
  "NB -0.001 / -0.006": f(LS["nb_diff_12"][0]) == "-0.001" and f(LS["nb_diff_36"][0]) == "-0.006",
  "sensitivity specs within +-0.006, CIs include 0": all(abs(VV.loc[m, c]) < 0.006 and VV.loc[m, c + "_lo"] < 0 < VV.loc[m, c + "_hi"] for m in ["Sensitivity: BIC selection", "Sensitivity: lognormal imposed"] for c in ["d12", "d36"]),
  "exploratory 91.2, 0.680, 0.134/0.202, -0.0082 p 0.010": [f(ex.LRT, 1), f(ex.C12), f(ex.Brier12), f(ex.Brier36), f(ex.dIBS_local, 4), f(ex.p_IBS_local)] == ["91.2", "0.680", "0.134", "0.202", "-0.0082", "0.010"],
  "rolling: all windows negative; pooled -0.0040 (-0.0070, -0.0011), 2.8%": (RW.d_sel_local < 0).all() and [f(z, 4) for z in NR["rolling_sel_local"][:3]] == ["-0.0040", "-0.0070", "-0.0011"] and f(-NR["rolling_rel_sel"], 1) == "2.8",
  "rolling dependence: SE ratio 1.7; -0.0043 (-0.0069, 0.0026)": f(NR["rolling_dependence_bootstrap"]["sel"][2] / NR["rolling_dl_se"][0], 1) == "1.7" and [f(NR["rolling_dependence_bootstrap"]["point"]["sel"], 4)] + [f(z, 4) for z in NR["rolling_dependence_bootstrap"]["sel"][:2]] == ["-0.0043", "-0.0069", "0.0026"],
  "rolling vs recal -0.0008 (-0.0037, 0.0020); published +0.0014 (-0.0037, 0.0064), +0.0096 (-0.0062, 0.0254); fixed7 -0.0070": [f(z, 4) for z in NR["rolling_sel_recal"][:3]] == ["-0.0008", "-0.0037", "0.0020"] and [f(z, 4) for z in NR["rolling_sel_pub12"][:3]] == ["0.0014", "-0.0037", "0.0064"] and [f(z, 4) for z in NR["rolling_sel_pub36"][:3]] == ["0.0096", "-0.0062", "0.0254"] and f(NR["rolling_fixed7_local"][0], 4) == "-0.0070",
  "rolling: varices, Hb, smoking in all windows; all windows favor pAFT-TACE vs local": all(all(v in w.split("+") for v in ["varices", "hgb", "smoking"]) for w in RW.vars) and (RW.d_sel_local < 0).all(),
  "pALBI complete case n 869, rank 4; MI rank 4 in 20": IV["pALBI_complete_case"]["n"] == 869 and IV["pALBI_complete_case"]["rank_pALBI"] == 4 and IV["pALBI_mi_rank"] == {"4": 20},
  "varices adjusted 1.35/1.34/1.36; strata 1.29-1.62; eras 1.25-1.38": [f(IV["varices_TR_adjusted"][k][0], 2) for k in ["base5", "plus_portal_hypertension", "plus_all_candidates"]] == ["1.35", "1.34", "1.36"] and [f(min(v[0] for v in IV["varices_TR_strata"].values()), 2), f(max(v[0] for v in IV["varices_TR_strata"].values()), 2)] == ["1.29", "1.62"] and [f(min(v[0] for v in IV["varices_TR_era"].values()), 2), f(max(v[0] for v in IV["varices_TR_era"].values()), 2)] == ["1.25", "1.38"],
  "varices CIs 1.16-1.56 / 1.16-1.56 / 1.17-1.58": [f(z, 2) for z in IV["varices_TR_adjusted"]["base5"][1:]] == ["1.16", "1.56"] and [f(z, 2) for z in IV["varices_TR_adjusted"]["plus_portal_hypertension"][1:]] == ["1.16", "1.56"] and [f(z, 2) for z in IV["varices_TR_adjusted"]["plus_all_candidates"][1:]] == ["1.17", "1.58"],
  "records: obesity missing 23.8 vs 42.8, p<0.001": [f(z, 1) for z in IV["record_completeness"]["obesity_missing_pct"][:2]] == ["23.8", "42.8"] and IV["record_completeness"]["obesity_missing_pct"][2] < 0.001,
  "without varices C 0.661; Brier36 +0.0101 (0.0005, 0.0201) p 0.042": f(IV["with_without_varices"]["without"][0]) == "0.661" and [f(z, 4) for z in IV["with_without_varices"]["without"][5:8]] == ["0.0101", "0.0005", "0.0201"] and f(IV["with_without_varices"]["without"][8]) == "0.042",
  "age LRT 0.11 p 0.74; response LRT 55.4; landmark C 0.665 vs 0.668, IBS +0.0016 (-0.0039, 0.0075)": f(PO["add_age_to_paft"][0], 2) == "0.11" and f(PO["add_age_to_paft"][1], 2) == "0.74" and f(PO["add_response_to_paft"][1], 1) == "55.4" and [f(PO["landmark_response_val_paft"][k]) for k in [2, 1]] == ["0.665", "0.668"] and [f(z, 4) for z in PO["landmark_response_val_paft"][3:6]] == ["0.0016", "-0.0039", "0.0075"],
  "pALBI validation leakage-free 16.7 / 0.569": f(PO["pALBI_val_leakfree"][0], 1) == "16.7" and f(PO["pALBI_val_leakfree"][1]) == "0.569",
}
# validation-cohort results changed when test imputation became patient-by-patient (v4); they are re-checked in section v4 below
SUPERSEDED = ["nested CV 170.6/168.9/145.0; C 0.652", "val LR 82.6 vs 78.8, AIC 3.8", "added info 8.0 p 0.005 / 4.2 p 0.040",
  "C 0.670 vs 0.671, diff -0.001 (-0.022, 0.019); Uno 0.710/0.708, 0.666/0.667", "Brier12 0.137/0.137 +0.0001 (-0.0059, 0.0064) p 0.97",
  "Brier36 0.210/0.203 +0.0076 (-0.0032, 0.0189) p 0.16", "IBS vs local -0.0026 (-0.0073, 0.0028) p 0.32", "O/E 1.28/1.17, slopes 1.00/0.99",
  "sensitivity specs within +-0.006, CIs include 0", "rolling: all windows negative; pooled -0.0040 (-0.0070, -0.0011), 2.8%",
  "rolling vs recal -0.0008 (-0.0037, 0.0020); published +0.0014 (-0.0037, 0.0064), +0.0096 (-0.0062, 0.0254); fixed7 -0.0070",
  "without varices C 0.661; Brier36 +0.0101 (0.0005, 0.0201) p 0.042",
  "age LRT 0.11 p 0.74; response LRT 55.4; landmark C 0.665 vs 0.668, IBS +0.0016 (-0.0039, 0.0075)", "pALBI validation leakage-free 16.7 / 0.569"]
for k in SUPERSEDED: c5.pop(k)
bad5 = [k for k, ok in c5.items() if not ok]
print(f"{len(c5) - len(bad5)}/{len(c5)} development-only model checks passed (validation values re-checked below)"); [print("FAILED:", b) for b in bad5]

# ---- revised manuscript (v4): patient-by-patient test imputation, verification of the generalized gamma model, missing data, sample size, stability ----
import glob, os
T4 = open("../latex/main_2col.tex").read() if os.path.exists("../latex/main_2col.tex") else ""
GV = json.load(open("results/leakfree/gengamma_verification.json")); GL = json.load(open("results/leakfree/gengamma_lifelines_check.json"))
MS = json.load(open("results/leakfree/missing_samplesize_plausibility.json")); BS = json.load(open("results/leakfree/bootstrap_stability.json"))
V4 = pd.read_csv("results/leakfree/validation_leakage_free.csv").set_index("model"); pa4 = V4.loc["pAFT-TACE (development-only)"]
NR4 = json.load(open("results/leakfree/nested_rolling.json")); LS4 = json.load(open("results/leakfree/summary.json")); PO4 = json.load(open("results/leakfree/primary_outputs.json"))
IV4 = json.load(open("results/leakfree/imputation_varices_audit.json"))
def t4(*x): return all(z in T4 for z in x)
pct = lambda z: f"{100 * z:.0f}"
c6 = {
  "Q 0.6247, profile 0.413-0.849, Wald 0.408-0.841, sigma 0.707": f(GV["Q"], 4) == "0.6247" and [f(z) for z in GV["Q_profile"]] == ["0.413", "0.849"] and [f(z) for z in GV["Q_wald"]] == ["0.408", "0.841"] and f(GV["scale"]) == "0.707" and t4("$Q=0.6247$", "0.413--0.849", "0.408--0.841"),
  "LRT vs lognormal p<0.001, vs Weibull p=0.001": GV["lrt_vs_lognormal_p"] < 0.001 and f(GV["lrt_vs_weibull_p"]) == "0.001",
  "identities: density 2.4e-6, integral 1, monotone, special cases <1.4e-5": f"{GV['identities']['max_rel_err_density']:.1e}" == "2.4e-06" and abs(GV["identities"]["integral_min"] - 1) < 1e-6 and abs(GV["identities"]["integral_max"] - 1) < 1e-6 and GV["identities"]["all_monotone"] and max(GV["limit_lognormal"], GV["weibull_Q1"], GV["gamma_Q_eq_sigma"]) < 1.4e-5,
  "gradient 0.002, Hessian PD, 14/20 reached optimum, none better": f(GV["max_abs_gradient"]) == "0.002" and GV["hessian_min_eigen"] > 0 and GV["multistart"]["reached_optimum"] == 14 and GV["multistart"]["best_minus_fit"] > -1e-6,
  "lifelines: loglik <1e-9, Q/sigma <1e-6, coef 2.2e-6, S 2.4e-6": abs(GL["loglik_diff"]) < 1e-9 and abs(GL["Q_lifelines"] - GL["Q_R"]) < 1e-6 and abs(GL["sigma_lifelines"] - GL["sigma_R"]) < 1e-6 and f"{GL['max_abs_coef_diff']:.1e}" == "2.2e-06" and f"{max(GL['max_abs_diff_S12'], GL['max_abs_diff_S36']):.1e}" == "2.4e-06",
  "median formula <1e-11; w50 -0.217; none beyond 135": GV["median_formula_max_rel_err"] < 1e-11 and f(GV["w50"]) == "-0.217" and GV["share_val_median_beyond_followup"] == 0 and round(GV["max_followup_months"]) == 135,
  "leak test: per-patient 0/0, batch 4.1": MS["leak_test"] == [0, 0] and f(MS["leak_test_batch"][1], 1) == "4.1",
  "missing counts": [MS["missing"][k][0] for k in ["hgb", "plt", "htn", "smoking", "dm", "daa"]] == [163, 137, 18, 14, 13, 3],
  "sample size: 29 EPP, R2 0.18, Riley 838/441, shrinkage 0.85": f(MS["sample_size"]["epp_candidates"], 0) == "29" and f(MS["sample_size"]["R2cs"], 2) == "0.18" and MS["sample_size"]["riley1_n_candidates"] == 838 and MS["sample_size"]["riley1_n_final"] == 441 and f(MS["sample_size"]["heuristic_shrinkage_vanH"], 2) == "0.85" and round(552 / 13) == 42,
  "complete case 475/350, 8.6%, +0.0053 (-0.0026,0.0130), +0.0165 (0.0029,0.0309), C 0.662/0.669, O/E 1.57": [MS["complete_case"]["n_dev"], MS["complete_case"]["n_val"]] == [475, 350] and f(100 * MS["complete_case"]["tr_max_rel_change"], 1) == "8.6" and [f(z, 4) for z in MS["complete_case"]["metrics"][3:9]] == ["0.0053", "-0.0026", "0.0130", "0.0165", "0.0029", "0.0309"] and [f(z) for z in MS["complete_case"]["metrics"][1:3]] == ["0.662", "0.669"] and f(MS["complete_case"]["metrics"][9], 2) == "1.57",
  "MI: within 2.0%, fmi 0.11, +0.0005 (-0.0053,0.0070), +0.0086 (-0.0025,0.0195), C 0.667": f(100 * max(abs(r["TR"] / r["single_TR"] - 1) for r in MS["mi_tr"]), 1) == "2.0" and f(max(r["fmi"] for r in MS["mi_tr"]), 2) == "0.11" and [f(z, 4) for z in MS["mi_metrics"][3:9]] == ["0.0005", "-0.0053", "0.0070", "0.0086", "-0.0025", "0.0195"] and f(MS["mi_metrics"][1]) == "0.667",
  "smoking 19.6 (24.7/0.9), htn 35.9; albumin spline 1.17/1.26 vs linear 0.89/1.12": f(MS["smoking_pct"], 1) == "19.6" and [f(z, 1) for z in MS["smoking_by_sex"]] == ["24.7", "0.9"] and f(MS["htn_pct"], 1) == "35.9" and [f(MS["albumin_spline_TR_vs_3_5"][i], 2) for i in [0, 4]] == ["1.17", "1.26"] and [f(MS["albumin_linear_TR_vs_3_5"][i], 2) for i in [0, 4]] == ["0.89", "1.12"],
  "validation v4: LR 81.0, AIC 2.2, C 0.667 (-0.004; -0.024, 0.016), Uno 0.705/0.664": [f(pa4.LRT, 1), f(-pa4.dAIC_vs_mhap, 1), f(pa4.C12), f(pa4.dC), f(pa4.dC_lo), f(pa4.dC_hi), f(pa4.Uno12), f(pa4.Uno36)] == ["81.0", "2.2", "0.667", "-0.004", "-0.024", "0.016", "0.705", "0.664"],
  "validation v4: Brier +0.0004 (-0.0057,0.0066) p 0.91; 0.211 +0.0080 (-0.0027,0.0193) p 0.15; IBS -0.0018 (-0.0064,0.0035) p 0.46; O/E 1.28/1.17; slopes 0.98": [f(pa4.d12, 4), f(pa4.d12_lo, 4), f(pa4.d12_hi, 4), f(pa4.p12, 2), f(pa4.Brier36), f(pa4.d36, 4), f(pa4.d36_lo, 4), f(pa4.d36_hi, 4), f(pa4.p36, 2), f(pa4.dIBS_local, 4), f(pa4.dIBS_local_lo, 4), f(pa4.dIBS_local_hi, 4), f(pa4.p_IBS_local, 2), f(pa4.OE12, 2), f(pa4.OE36, 2), f(pa4.slope12, 2), f(pa4.slope36, 2)] == ["0.0004", "-0.0057", "0.0066", "0.91", "0.211", "0.0080", "-0.0027", "0.0193", "0.15", "-0.0018", "-0.0064", "0.0035", "0.46", "1.28", "1.17", "0.98", "0.98"],
  "added info 7.1 p 0.008 / 4.9 p 0.027; NB -0.001/-0.006": [f(z, 1) for z in LS4["added_info"]] == ["7.1", "4.9"] and [f(z) for z in LS4["added_info_p"]] == ["0.008", "0.027"] and f(LS4["nb_diff_12"][0]) == "-0.001" and f(LS4["nb_diff_36"][0]) == "-0.006",
  "sensitivity specs within +-0.007": all(abs(V4.loc[m, c]) < 0.007 and V4.loc[m, c + "_lo"] < 0 < V4.loc[m, c + "_hi"] for m in ["Sensitivity: BIC selection", "Sensitivity: lognormal imposed"] for c in ["d12", "d36"]),
  "nested CV 170.1; rolling -0.0047 (-0.0076,-0.0017) 3.2%; recal -0.0014 (-0.0042,0.0015); pub +0.0013 (-0.0034,0.0061), +0.0088 (-0.0060,0.0236); dependence -0.0043 (-0.0069,0.0026), SE ratio 1.7": f(NR4["nested_cv"][0][0], 1) == "170.1" and [f(z, 4) for z in NR4["rolling_sel_local"][:3]] == ["-0.0047", "-0.0076", "-0.0017"] and f(-NR4["rolling_rel_sel"], 1) == "3.2" and [f(z, 4) for z in NR4["rolling_sel_recal"][:3]] == ["-0.0014", "-0.0042", "0.0015"] and [f(z, 4) for z in NR4["rolling_sel_pub12"][:3]] == ["0.0013", "-0.0034", "0.0061"] and [f(z, 4) for z in NR4["rolling_sel_pub36"][:3]] == ["0.0088", "-0.0060", "0.0236"] and f(NR4["rolling_dependence_bootstrap"]["sel"][2] / NR4["rolling_dl_se"][0], 1) == "1.7",
  "pALBI val 16.7/0.568; landmark C 0.664 vs 0.665, IBS +0.0014 (-0.0041,0.0075)": f(PO4["pALBI_val_leakfree"][0], 1) == "16.7" and [f(PO4["landmark_response_val_paft"][k]) for k in [2, 1]] == ["0.664", "0.665"] and [f(z, 4) for z in PO4["landmark_response_val_paft"][3:6]] == ["0.0014", "-0.0041", "0.0075"],
  "without varices C 0.658, +0.0105 (0.0010,0.0206) p 0.038": f(IV4["with_without_varices"]["without"][0]) == "0.658" and [f(z, 4) for z in IV4["with_without_varices"]["without"][5:8]] == ["0.0105", "0.0010", "0.0206"] and f(IV4["with_without_varices"]["without"][8]) == "0.038",
}
c6["bootstrap: GG 88%, 92 sets, once; inclusion 99/91/77/59/43/48/47; creatinine 1.10-1.27; optimism 0.015; slope 0.90"] = (pct(BS["family_freq"]["gengamma"]) == "88" and BS["n_distinct_models"] == 92 and round(100 * BS["selected_model_freq"]) == 1
  and [pct(BS["inclusion_freq"][k]) for k in ["varices", "smoking", "hgb", "lcr", "htn", "ascites", "inr"]] == ["99", "91", "77", "59", "43", "48", "47"]
  and [f(BS["tr_when_selected"]["lcr_per_doubling"][i], 2) for i in [1, 3]] == ["1.10", "1.27"] and f(BS["optimism"]["C"]) == "0.015" and f(BS["optimism_corrected"][1], 2) == "0.90"
  and t4("88\\%", "92 different predictor sets", "1.10 to 1.27", "0.015 for the C-index", "slope was 0.90"))
c6["creatinine values: median 0.7, 0.4% > 1.5"] = f(MS["creatinine"][0], 1) == "0.7" and f(MS["creatinine"][3], 1) == "0.4"
bad6 = [k for k, ok in c6.items() if not ok]
print(f"{len(c6) - len(bad6)}/{len(c6)} v4 checks passed"); [print("FAILED:", b) for b in bad6]

# ---- revision 5: extended verification (script 25) ----
EV = json.load(open("results/leakfree/extended_verification_metrics.json"))
cal = EV["calibration"]; au = {(r["model"], r["times"]): r for r in EV["tdAUC"]}; dv = {r["times"]: r for r in EV["tdAUC_vs_published"]}
c7 = {
  "derived quantities: lp, S in [0,1], monotone, hazard, CDF, TR table, signs, nomogram": EV["lp_max_abs_diff"] < 1e-12 and EV["S_in_unit_interval"] and EV["S_monotone_all_patients"] and EV["hazard_max_rel_diff"] < 1e-8 and EV["cdf_max_abs_diff"] < 1e-12 and EV["table_TR_match"] and EV["sign_TR_consistent"] and EV["nomogram_vs_model_S12_S24_S36"] < 1e-12 and EV["validation_patients_outside_nomogram_axes"] == 0,
  "tdAUC 0.722/0.722, 0.708/0.709, 0.733; diffs (-0.036,0.036), (-0.034,0.033)": f(au[("pAFT", 12)]["AUC"]) == "0.722" and f(EV["tdAUC_published12"][0]["AUC"]) == "0.722" and f(au[("pAFT", 36)]["AUC"]) == "0.708" and f(EV["tdAUC_published36"][0]["AUC"]) == "0.709" and f(au[("pAFT", 24)]["AUC"]) == "0.733" and [f(-dv[12]["upper"]), f(-dv[12]["lower"])] == ["-0.036", "0.036"] and [f(-dv[36]["upper"]), f(-dv[36]["lower"])] == ["-0.034", "0.033"],
  "O/E with CIs": [f(z, 2) for z in cal["pAFT_12"][:3] + cal["pAFT_24"][:3] + cal["pAFT_36"][:3]] == ["1.28", "1.03", "1.53", "1.23", "1.11", "1.36", "1.17", "1.08", "1.25"] and [f(z, 2) for z in cal["published_12"][:3] + cal["published_36"][:3]] == ["0.90", "0.73", "1.08", "1.05", "0.98", "1.13"],
  "slopes with CIs": [f(z, 2) for z in cal["pAFT_12"][3:] + cal["pAFT_24"][3:] + cal["pAFT_36"][3:]] == ["0.98", "0.69", "1.32", "1.05", "0.83", "1.29", "0.98", "0.75", "1.22"] and [f(z, 2) for z in cal["published_12"][3:]] == ["1.55", "1.08", "2.06"],
  "Brier 24: 0.214 vs 0.216; G 0.99/0.92/0.77; no bounded weights": [f(EV["brier24"][0]), f(EV["brier24"][1])] == ["0.214", "0.216"] and [f(z, 2) for z in EV["G_at"]] == ["0.99", "0.92", "0.77"] and sum(EV["n_event_weights_bounded"]) == 0,
}
bad7 = [k for k, ok in c7.items() if not ok]
print(f"{len(c7) - len(bad7)}/{len(c7)} revision-5 checks passed"); [print("FAILED:", b) for b in bad7]
