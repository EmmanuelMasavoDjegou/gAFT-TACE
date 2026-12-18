# calculator_gAFT.R : stand-alone calculator for the gAFT-TACE model (no data or packages needed).
# Inputs are the values from the pre-procedural assessment before the first TACE.
#   afp ng/mL, albumin g/dL, bilirubin mg/dL, creatinine mg/dL, hemoglobin g/dL, size = largest tumor diameter in cm,
#   smoking, multiple (more than one tumor), varices, diabetes: 0 = no, 1 = yes.
# Model: log T = eta + sigma W, W standard generalized gamma with Q = sigma (gamma AFT).
#   S(t) = upper regularized incomplete gamma Q(a, a t exp(-eta)), a = 1 / sigma^2; t in months.
GAFT <- list(b = c(intercept = 2.0141437, afp_m05 = -0.002373495, afp_log = -0.15041582, albumin = 0.14021629, log_bilirubin = -0.17760233,
                   log_creatinine = 0.18621788, hemoglobin = 0.042488957, size = -0.075212477, smoking = -0.19549945, multiple = -0.16155566,
                   varices = 0.25936333, diabetes = -0.10496421), sigma = 0.6935906, afp_scale = 1e5)
gaft_eta <- function(afp, albumin, bilirubin, creatinine, hemoglobin, size, smoking, multiple, varices, diabetes) {
  b <- GAFT$b; z <- afp / GAFT$afp_scale
  unname(b["intercept"] + b["afp_m05"] * z^-0.5 + b["afp_log"] * log(z) + b["albumin"] * albumin + b["log_bilirubin"] * log(bilirubin) +
    b["log_creatinine"] * log(creatinine) + b["hemoglobin"] * hemoglobin + b["size"] * size + b["smoking"] * smoking + b["multiple"] * multiple +
    b["varices"] * varices + b["diabetes"] * diabetes) }
gaft_surv <- function(eta, t) { a <- 1 / GAFT$sigma^2; pgamma(a * t * exp(-eta), shape = a, lower.tail = FALSE) }
gaft_quantile <- function(eta, p = 0.5) { a <- 1 / GAFT$sigma^2; exp(eta) * qgamma(p, shape = a) / a }   # time by which a proportion p has died
gaft_predict <- function(..., times = c(12, 24, 36)) { eta <- gaft_eta(...)
  list(eta = eta, survival = setNames(gaft_surv(eta, times), paste0(times, " months")), median_months = gaft_quantile(eta, 0.5),
       iqr_months = c(q25 = gaft_quantile(eta, 0.25), q75 = gaft_quantile(eta, 0.75))) }
if (sys.nframe() == 0) {   # worked example used in the paper
  ex <- gaft_predict(afp = 25, albumin = 3.5, bilirubin = 1.1, creatinine = 0.9, hemoglobin = 12.5, size = 5, smoking = 0, multiple = 1, varices = 0, diabetes = 1)
  print(ex) }
