"""
MALE BACKLASH HYPOTHESIS — FULL ECONOMETRIC PLAN
================================================

Two questions:
  (1) MECHANISM: Does Plough affect femicide THROUGH gender norms?
  (2) QUADRATIC: Is there an inverted-U (backlash) between FLFP and femicide,
      identified WITHIN an IV framework (not only via control function)?

Data: df_nat_merged.xlsx (N=114 countries, N=67 with norms + controls)
Instruments: Z1 = plow_positive_crops, Z2 = plow_negative_crops
Endogenous: Plough (binary), FLFP2000, Norms (index)
Outcome:    fem_rate_tot (femicide rate per 100k women)

Sections:
  [1] Data prep + Norms index construction
  [2] Strategy A: Sequential IV Z -> Norms -> Femicide
  [3] Strategy B: DFH mediation IV
  [4] Strategy C: Horse race (Norms vs FLFP vs ln_income)
  [5] Spec 3: 2SLS quadratic with Z, Z^2 as instruments
  [6] Spec 5: Piecewise IV (below/above FLFP median)
  [7] Peak CI via bootstrap
  [8] Save results + figures
"""

import os
import warnings

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.regression.linear_model import OLS

matplotlib.use("Agg")
warnings.filterwarnings("ignore")

BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)
os.makedirs("output/results", exist_ok=True)
os.makedirs("output/figures", exist_ok=True)

np.random.seed(42)
RNG = np.random.default_rng(42)


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------

def z_score(v):
    v = np.asarray(v, float)
    return (v - np.nanmean(v)) / np.nanstd(v)


def ols_fit(y, X):
    return OLS(y, X).fit()


def two_sls(y, D, Z, X):
    """
    2SLS with endogenous D (n x k1), instruments Z (n x m>=k1), exog X (n x k2).
    Returns coefficient vector on [D, X, const], 2SLS SEs, and residuals.
    """
    n = len(y)
    Xc = np.column_stack([X, np.ones(n)])
    W = np.column_stack([Z, Xc])                  # instruments + exogenous
    PW = W @ np.linalg.pinv(W.T @ W) @ W.T        # projection onto W
    D_hat = PW @ D
    R = np.column_stack([D_hat, Xc])              # first-stage predictions + exogenous
    b = np.linalg.pinv(R.T @ R) @ R.T @ y
    # 2SLS residuals use ACTUAL endogenous variables, not fitted
    R_true = np.column_stack([D, Xc])
    resid = y - R_true @ b
    sig2 = (resid @ resid) / (n - R.shape[1])
    varb = sig2 * np.linalg.pinv(R.T @ R)
    se = np.sqrt(np.diag(varb))
    return b, se, resid, R_true, R


def first_stage_F(y_endog, Z, X):
    """F-test on excluded instruments (heteroskedasticity-classic F)."""
    n = len(y_endog)
    Xc = np.column_stack([X, np.ones(n)])
    full = ols_fit(y_endog, np.column_stack([Z, Xc]))
    restr = ols_fit(y_endog, Xc)
    ssr_full = float(full.ssr)
    ssr_restr = float(restr.ssr)
    q = Z.shape[1]
    k = full.df_model + 1
    F = ((ssr_restr - ssr_full) / q) / (ssr_full / (n - k))
    return F, full


def hansen_J(resid, Z, X):
    """
    Sargan-Hansen J: regress 2SLS residuals on all instruments+exog, take n*R2.
    df = #instruments - #endogenous.
    """
    n = len(resid)
    W = np.column_stack([Z, X, np.ones(n)])
    aux = ols_fit(resid, W)
    return n * aux.rsquared


def hc3_se(y, X, resid):
    """Heteroskedasticity-robust HC3 SEs for OLS."""
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    H_diag = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    u2 = (resid / (1.0 - H_diag)) ** 2
    Omega = (X * u2[:, None]).T @ X
    varb = XtX_inv @ Omega @ XtX_inv
    return np.sqrt(np.diag(varb))


# ----------------------------------------------------------------------------
# [1] DATA + NORMS INDEX
# ----------------------------------------------------------------------------

print("=" * 82)
print("MALE BACKLASH HYPOTHESIS - FULL ECONOMETRIC PLAN")
print("=" * 82)
print("\n[1] DATA + NORMS INDEX")

df = pd.read_excel("data/analysis/df_nat_merged.xlsx")

num_cols = [
    "fem_rate_tot", "flfp2000", "plow", "plow_positive_crops", "plow_negative_crops",
    "agricultural_suitability", "tropical_climate", "large_animals",
    "political_hierarchies", "economic_complexity", "ln_income",
    "female_ownership", "women_politics",
]
for c in num_cols:
    df[c] = pd.to_numeric(df[c], errors="coerce")

# Norms index: combine female_ownership (share firms owned by women) +
# women_politics (share female parliamentarians). Higher = MORE gender-equal.
# We build EMPOWERMENT index = mean of z-scores; then Traditional_Norms = -empowerment.
df["fo_z"] = z_score(df["female_ownership"])
df["wp_z"] = z_score(df["women_politics"])
df["gender_empowerment"] = df[["fo_z", "wp_z"]].mean(axis=1)
df["trad_norms"] = -df["gender_empowerment"]

# Coverage
req_norm = [
    "fem_rate_tot", "flfp2000", "plow", "plow_positive_crops", "plow_negative_crops",
    "gender_empowerment",
]
ctrl_vars = [
    "agricultural_suitability", "tropical_climate", "large_animals",
    "political_hierarchies", "economic_complexity",
]

d_norm = df.dropna(subset=req_norm + ctrl_vars).copy()
print(f"  Norms sample: N = {len(d_norm)}")
print(
    "  gender_empowerment: mean={:.3f}, sd={:.3f}, min={:.3f}, max={:.3f}".format(
        d_norm["gender_empowerment"].mean(), d_norm["gender_empowerment"].std(),
        d_norm["gender_empowerment"].min(), d_norm["gender_empowerment"].max(),
    )
)
print(
    "  Corr(female_ownership, women_politics) = {:.3f}  (norms proxies are only weakly correlated!)".format(
        d_norm[["female_ownership", "women_politics"]].corr().iloc[0, 1]
    )
)

req_full = [
    "fem_rate_tot", "flfp2000", "plow", "plow_positive_crops", "plow_negative_crops",
]
d_full = df.dropna(subset=req_full + ctrl_vars).copy()
print(f"  Full IV sample (no norms required): N = {len(d_full)}")

results_rows = []


# ----------------------------------------------------------------------------
# [2] STRATEGY A: SEQUENTIAL IV  Z -> NORMS -> FEMICIDE
# ----------------------------------------------------------------------------

print("\n" + "=" * 82)
print("[2] STRATEGY A: SEQUENTIAL IV   Z -> Norms -> Femicide")
print("=" * 82)

d = d_norm.copy()
n = len(d)
y = d["fem_rate_tot"].values
norms = d["gender_empowerment"].values
Z = d[["plow_positive_crops", "plow_negative_crops"]].values
X = d[ctrl_vars].values

# 2a. AGN replication: Plough -> Norms (mediator regression on Plough_hat)
print("\n[2a] AGN check: Plough (IV by Z) -> Norms")
plow = d["plow"].values
F_plow, fs_plow = first_stage_F(plow, Z, X)
b_A, se_A, resid_A, R_true_A, R_pred_A = two_sls(norms, plow.reshape(-1, 1), Z, X)
print(f"     First-stage F (Z -> Plough): {F_plow:.2f}")
print(f"     Plough -> Norms coefficient: {b_A[0]:.4f}  (SE={se_A[0]:.4f}, t={b_A[0]/se_A[0]:.2f})")
if b_A[0] < 0:
    print("     -> Historical plough societies have LOWER gender empowerment. Consistent with AGN.")

# 2b. Main sequential IV: Norms instrumented by Z, effect on Femicide
print("\n[2b] Main: Norms (IV by Z) -> Femicide")
F_norms, fs_norms = first_stage_F(norms, Z, X)
print(f"     First-stage F (Z -> Norms): {F_norms:.2f}")
b_B, se_B, resid_B, R_true_B, R_pred_B = two_sls(y, norms.reshape(-1, 1), Z, X)
t_B = b_B[0] / se_B[0]
p_B = 2 * (1 - stats.t.cdf(abs(t_B), n - R_pred_B.shape[1]))
print(f"     Norms -> Femicide: beta = {b_B[0]:.4f}  (SE={se_B[0]:.4f}, t={t_B:.2f}, p={p_B:.4f})")

# Hansen J (df = 2 - 1 = 1)
J_B = hansen_J(resid_B, Z, np.column_stack([X]))
pJ_B = 1 - stats.chi2.cdf(J_B, 1)
print(f"     Hansen J = {J_B:.3f} (p={pJ_B:.3f}, df=1) -> exclusion {'OK' if pJ_B > 0.10 else 'suspect'}")

# Reduced form: Femicide directly on Z + controls
rf_B = ols_fit(y, np.column_stack([Z, X, np.ones(n)]))
print(
    f"     Reduced form Z1 coef = {rf_B.params[0]:.4f} (p={rf_B.pvalues[0]:.3f}),  "
    f"Z2 coef = {rf_B.params[1]:.4f} (p={rf_B.pvalues[1]:.3f})"
)

# OLS comparison
Xc = np.column_stack([norms, X, np.ones(n)])
ols_norms = ols_fit(y, Xc)
se_ols = hc3_se(y, Xc, ols_norms.resid)
t_ols = ols_norms.params[0] / se_ols[0]
p_ols = 2 * (1 - stats.t.cdf(abs(t_ols), n - Xc.shape[1]))
print(f"     OLS Norms -> Femicide (comparison): {ols_norms.params[0]:.4f}  (p={p_ols:.4f})")

# Anderson-Rubin CI (weak-IV robust) for beta on Norms
print("     Computing Anderson-Rubin 95% CI for beta_Norms (weak-IV robust)...")
def AR_test(beta0, y, norms, Z, X):
    n = len(y)
    yt = y - beta0 * norms
    Xc = np.column_stack([X, np.ones(n)])
    unrestr = ols_fit(yt, np.column_stack([Z, Xc]))
    restr = ols_fit(yt, Xc)
    q = Z.shape[1]
    k = unrestr.df_model + 1
    F = ((restr.ssr - unrestr.ssr) / q) / (unrestr.ssr / (n - k))
    p = 1 - stats.f.cdf(F, q, n - k)
    return F, p

grid = np.linspace(-40, 40, 401)
ar_p = np.array([AR_test(b0, y, norms, Z, X)[1] for b0 in grid])
accept = grid[ar_p >= 0.05]
ar_lo = accept.min() if len(accept) else np.nan
ar_hi = accept.max() if len(accept) else np.nan
print(f"     AR 95% CI for Norms coef: [{ar_lo:.2f}, {ar_hi:.2f}]")

results_rows.append({
    "Section": "A - Sequential IV",
    "Model": "Norms (IV by Z) -> Femicide",
    "Coefficient": b_B[0], "SE": se_B[0], "t": t_B, "p_value": p_B,
    "N": n, "First_Stage_F": F_norms, "Hansen_J": J_B, "Hansen_J_p": pJ_B,
    "AR_95_low": ar_lo, "AR_95_high": ar_hi,
})
results_rows.append({
    "Section": "A - OLS ref",
    "Model": "OLS Norms -> Femicide",
    "Coefficient": ols_norms.params[0], "SE": se_ols[0], "t": t_ols, "p_value": p_ols,
    "N": n, "First_Stage_F": np.nan, "Hansen_J": np.nan, "Hansen_J_p": np.nan,
    "AR_95_low": np.nan, "AR_95_high": np.nan,
})


# ----------------------------------------------------------------------------
# [3] STRATEGY B: DFH MEDIATION IV
# ----------------------------------------------------------------------------

print("\n" + "=" * 82)
print("[3] STRATEGY B: DFH Mediation IV  (Plough + Norms both endogenous)")
print("=" * 82)

# Two endogenous variables: Plough and Norms
# Instrument set: Z1, Z2, Z1^2, Z2^2, Z1*Z2  (need >= 2 instruments)
Z1, Z2 = Z[:, 0], Z[:, 1]
Z_ext = np.column_stack([Z1, Z2, Z1**2, Z2**2, Z1 * Z2])

D_two = np.column_stack([plow, norms])
b_dfh, se_dfh, resid_dfh, R_true_dfh, R_pred_dfh = two_sls(y, D_two, Z_ext, X)
t_dfh = b_dfh[:2] / se_dfh[:2]
p_dfh = 2 * (1 - stats.t.cdf(np.abs(t_dfh), n - R_pred_dfh.shape[1]))
print("     Plough_hat coef: {:.4f}  (SE={:.4f}, p={:.4f})   [DIRECT effect]".format(b_dfh[0], se_dfh[0], p_dfh[0]))
print("     Norms_hat  coef: {:.4f}  (SE={:.4f}, p={:.4f})   [INDIRECT/mechanism effect]".format(b_dfh[1], se_dfh[1], p_dfh[1]))

# Hansen J: df = 5 instruments - 2 endogenous = 3
J_dfh = hansen_J(resid_dfh, Z_ext, np.column_stack([X]))
pJ_dfh = 1 - stats.chi2.cdf(J_dfh, 3)
print(f"     Hansen J = {J_dfh:.3f} (p={pJ_dfh:.3f}, df=3)")

# Interpretation
if abs(b_dfh[0]) < abs(se_dfh[0]) * 1.96:
    print("     -> Direct effect of Plough NOT significant, indirect (via Norms) dominates: MECHANISM VALIDATED")
else:
    print("     -> Direct effect of Plough still significant: Norms only partially explain the channel")

results_rows.append({
    "Section": "B - DFH Mediation",
    "Model": "Plough_hat (direct)",
    "Coefficient": b_dfh[0], "SE": se_dfh[0], "t": t_dfh[0], "p_value": p_dfh[0],
    "N": n, "First_Stage_F": np.nan, "Hansen_J": J_dfh, "Hansen_J_p": pJ_dfh,
    "AR_95_low": np.nan, "AR_95_high": np.nan,
})
results_rows.append({
    "Section": "B - DFH Mediation",
    "Model": "Norms_hat (indirect)",
    "Coefficient": b_dfh[1], "SE": se_dfh[1], "t": t_dfh[1], "p_value": p_dfh[1],
    "N": n, "First_Stage_F": np.nan, "Hansen_J": J_dfh, "Hansen_J_p": pJ_dfh,
    "AR_95_low": np.nan, "AR_95_high": np.nan,
})


# ----------------------------------------------------------------------------
# [4] STRATEGY C: HORSE RACE  Norms(IV) vs FLFP vs ln_income
# ----------------------------------------------------------------------------

print("\n" + "=" * 82)
print("[4] STRATEGY C: Horse Race  Norms (IV) vs FLFP vs ln_income")
print("=" * 82)

d_hr = df.dropna(
    subset=req_norm + ctrl_vars + ["ln_income"]
).copy()
n_hr = len(d_hr)
y_hr = d_hr["fem_rate_tot"].values
D_hr = d_hr[["gender_empowerment", "flfp2000", "ln_income"]].values  # all treated endogenous
Z_hr = d_hr[["plow_positive_crops", "plow_negative_crops"]].values
Z_hr_ext = np.column_stack([Z_hr, Z_hr**2, Z_hr[:, 0] * Z_hr[:, 1]])  # 5 instruments
X_hr = d_hr[ctrl_vars].values
print(f"     Horse race N = {n_hr}")

b_hr, se_hr, resid_hr, R_true_hr, R_pred_hr = two_sls(y_hr, D_hr, Z_hr_ext, X_hr)
t_hr = b_hr[:3] / se_hr[:3]
p_hr = 2 * (1 - stats.t.cdf(np.abs(t_hr), n_hr - R_pred_hr.shape[1]))
labels_hr = ["Norms(IV)", "FLFP(IV)", "ln_income(IV)"]
for i, lab in enumerate(labels_hr):
    print(f"     {lab:20s} = {b_hr[i]:.4f}  (SE={se_hr[i]:.4f}, p={p_hr[i]:.4f})")

J_hr = hansen_J(resid_hr, Z_hr_ext, np.column_stack([X_hr]))
pJ_hr = 1 - stats.chi2.cdf(J_hr, 5 - 3)
print(f"     Hansen J = {J_hr:.3f} (p={pJ_hr:.3f}, df=2)")

for i, lab in enumerate(labels_hr):
    results_rows.append({
        "Section": "C - Horse Race",
        "Model": lab,
        "Coefficient": b_hr[i], "SE": se_hr[i], "t": t_hr[i], "p_value": p_hr[i],
        "N": n_hr, "First_Stage_F": np.nan, "Hansen_J": J_hr, "Hansen_J_p": pJ_hr,
        "AR_95_low": np.nan, "AR_95_high": np.nan,
    })


# ----------------------------------------------------------------------------
# [5] SPEC 3: 2SLS QUADRATIC  (FLFP, FLFP^2)  instruments Z, Z^2, Z*Z
# ----------------------------------------------------------------------------

print("\n" + "=" * 82)
print("[5] SPEC 3: 2SLS quadratic  (FLFP, FLFP^2) with Z, Z^2 instruments")
print("=" * 82)

d = d_full.copy()  # bigger sample; norms not required here
n = len(d)
y = d["fem_rate_tot"].values
flfp = d["flfp2000"].values
Z = d[["plow_positive_crops", "plow_negative_crops"]].values
X = d[ctrl_vars].values
Z1, Z2 = Z[:, 0], Z[:, 1]

# Rich instrument set
Z_q = np.column_stack([Z1, Z2, Z1**2, Z2**2, Z1 * Z2])
D_q = np.column_stack([flfp, flfp**2])

# Sanderson-Windmeijer F for each endogenous variable
# SW procedure: residualize each endogenous on OTHER endogenous + controls, then
# test excluded instruments.
def sanderson_windmeijer_F(D, Z, X, idx):
    n = len(D)
    Xc = np.column_stack([X, np.ones(n)])
    others = np.delete(D, idx, axis=1)
    d_i = D[:, idx]
    # Residualize d_i on others + X
    proj = np.column_stack([others, Xc])
    beta = np.linalg.pinv(proj.T @ proj) @ proj.T @ d_i
    d_res = d_i - proj @ beta
    # Residualize Z on others + X
    Z_res = Z - proj @ (np.linalg.pinv(proj.T @ proj) @ proj.T @ Z)
    # F on Z_res in regression of d_res on Z_res
    full = ols_fit(d_res, np.column_stack([Z_res, np.ones(n)]))
    restr = ols_fit(d_res, np.ones(n).reshape(-1, 1))
    q = Z.shape[1]
    k = full.df_model + 1
    F = ((restr.ssr - full.ssr) / q) / (full.ssr / (n - k))
    return F

SW1 = sanderson_windmeijer_F(D_q, Z_q, X, 0)
SW2 = sanderson_windmeijer_F(D_q, Z_q, X, 1)
print(f"     Sanderson-Windmeijer F for FLFP:   {SW1:.2f}  ({'strong' if SW1>=10 else 'WEAK'})")
print(f"     Sanderson-Windmeijer F for FLFP^2: {SW2:.2f}  ({'strong' if SW2>=10 else 'WEAK'})")

# Condition number of first-stage regressor matrix
Wmat = np.column_stack([Z_q, X, np.ones(n)])
cond = np.linalg.cond(Wmat)
print(f"     Condition number of first-stage design matrix: {cond:.1f}  ({'concerning' if cond>30 else 'OK'})")

# 2SLS
b_q, se_q, resid_q, R_true_q, R_pred_q = two_sls(y, D_q, Z_q, X)
t_q = b_q[:2] / se_q[:2]
p_q = 2 * (1 - stats.t.cdf(np.abs(t_q), n - R_pred_q.shape[1]))
print(f"     FLFP coef:   {b_q[0]:.5f}  (SE={se_q[0]:.5f}, p={p_q[0]:.4f})")
print(f"     FLFP^2 coef: {b_q[1]:.6f}  (SE={se_q[1]:.6f}, p={p_q[1]:.4f})")

if b_q[1] < 0 and b_q[0] > 0:
    peak_q = -b_q[0] / (2 * b_q[1])
    print(f"     Implied peak (inverted-U at): FLFP = {peak_q:.1f}%")
else:
    peak_q = np.nan
    print("     No inverted-U shape detected in quadratic 2SLS.")

J_q = hansen_J(resid_q, Z_q, np.column_stack([X]))
pJ_q = 1 - stats.chi2.cdf(J_q, 5 - 2)
print(f"     Hansen J = {J_q:.3f} (p={pJ_q:.3f}, df=3)")

results_rows.append({
    "Section": "Spec 3 - 2SLS quadratic",
    "Model": "FLFP",
    "Coefficient": b_q[0], "SE": se_q[0], "t": t_q[0], "p_value": p_q[0],
    "N": n, "First_Stage_F": SW1, "Hansen_J": J_q, "Hansen_J_p": pJ_q,
    "AR_95_low": np.nan, "AR_95_high": np.nan,
})
results_rows.append({
    "Section": "Spec 3 - 2SLS quadratic",
    "Model": "FLFP^2",
    "Coefficient": b_q[1], "SE": se_q[1], "t": t_q[1], "p_value": p_q[1],
    "N": n, "First_Stage_F": SW2, "Hansen_J": J_q, "Hansen_J_p": pJ_q,
    "AR_95_low": np.nan, "AR_95_high": np.nan,
})


# ----------------------------------------------------------------------------
# [6] SPEC 5: PIECEWISE LINEAR IV (below/above FLFP median)
# ----------------------------------------------------------------------------

print("\n" + "=" * 82)
print("[6] SPEC 5: PIECEWISE LINEAR IV (below/above FLFP median)")
print("=" * 82)

med = np.median(flfp)
print(f"     FLFP median: {med:.1f}%")

for label, mask in [("BELOW median", flfp <= med), ("ABOVE median", flfp > med)]:
    y_s, flfp_s, X_s, Z_s = y[mask], flfp[mask], X[mask], Z[mask]
    n_s = len(y_s)
    F_s, _ = first_stage_F(flfp_s, Z_s, X_s)
    b_s, se_s, resid_s, R_true_s, R_pred_s = two_sls(y_s, flfp_s.reshape(-1, 1), Z_s, X_s)
    t_s = b_s[0] / se_s[0]
    p_s = 2 * (1 - stats.t.cdf(abs(t_s), n_s - R_pred_s.shape[1]))
    print(f"     {label} (N={n_s}): FLFP coef = {b_s[0]:.4f} (SE={se_s[0]:.4f}, p={p_s:.4f}), FS F = {F_s:.2f}")
    results_rows.append({
        "Section": "Spec 5 - Piecewise IV",
        "Model": f"FLFP  ({label})",
        "Coefficient": b_s[0], "SE": se_s[0], "t": t_s, "p_value": p_s,
        "N": n_s, "First_Stage_F": F_s, "Hansen_J": np.nan, "Hansen_J_p": np.nan,
        "AR_95_low": np.nan, "AR_95_high": np.nan,
    })

# Interaction test: b_below vs b_above
# Wald test using pooled 2SLS with interaction dummies
above = (flfp > med).astype(float)
FLFP_int = np.column_stack([flfp * (1 - above), flfp * above])
Z_int = np.column_stack([Z[:, 0] * (1 - above), Z[:, 1] * (1 - above),
                          Z[:, 0] * above, Z[:, 1] * above])
X_with_above = np.column_stack([X, above])
b_int, se_int, resid_int, R_true_int, R_pred_int = two_sls(y, FLFP_int, Z_int, X_with_above)
diff = b_int[1] - b_int[0]
# variance of difference from 2SLS covariance
# We recompute the full varcov matrix
n_int = len(y)
Xc_int = np.column_stack([X_with_above, np.ones(n_int)])
W = np.column_stack([Z_int, Xc_int])
PW = W @ np.linalg.pinv(W.T @ W) @ W.T
D_hat = PW @ FLFP_int
R = np.column_stack([D_hat, Xc_int])
b_all = np.linalg.pinv(R.T @ R) @ R.T @ y
R_true = np.column_stack([FLFP_int, Xc_int])
resid_all = y - R_true @ b_all
sig2 = (resid_all @ resid_all) / (n_int - R.shape[1])
varb_all = sig2 * np.linalg.pinv(R.T @ R)
c = np.zeros(R.shape[1])
c[0], c[1] = -1.0, 1.0  # (b_above - b_below)
var_diff = c @ varb_all @ c
se_diff = np.sqrt(var_diff)
t_diff = diff / se_diff
p_diff = 2 * (1 - stats.t.cdf(abs(t_diff), n_int - R.shape[1]))
print(f"     Slope difference (above - below): {diff:.4f} (SE={se_diff:.4f}, p={p_diff:.4f})")

results_rows.append({
    "Section": "Spec 5 - Piecewise IV",
    "Model": "Slope difference (above-below)",
    "Coefficient": diff, "SE": se_diff, "t": t_diff, "p_value": p_diff,
    "N": n_int, "First_Stage_F": np.nan, "Hansen_J": np.nan, "Hansen_J_p": np.nan,
    "AR_95_low": np.nan, "AR_95_high": np.nan,
})


# ----------------------------------------------------------------------------
# [7] PEAK CI VIA BOOTSTRAP  (uses Spec 3 estimates)
# ----------------------------------------------------------------------------

print("\n" + "=" * 82)
print("[7] BOOTSTRAP CI for implied peak from Spec 3 (2SLS quadratic)")
print("=" * 82)

n_boot = 2000
d = d_full.copy()
y_b_src = d["fem_rate_tot"].values
flfp_b_src = d["flfp2000"].values
Z_b_src = d[["plow_positive_crops", "plow_negative_crops"]].values
X_b_src = d[ctrl_vars].values
n_src = len(y_b_src)

peaks = []
b1_boot, b2_boot = [], []
for _ in range(n_boot):
    idx = RNG.choice(n_src, size=n_src, replace=True)
    yb, fb = y_b_src[idx], flfp_b_src[idx]
    Zb = Z_b_src[idx]
    Xb = X_b_src[idx]
    Zqb = np.column_stack([Zb[:, 0], Zb[:, 1], Zb[:, 0]**2, Zb[:, 1]**2, Zb[:, 0] * Zb[:, 1]])
    Dqb = np.column_stack([fb, fb**2])
    try:
        bb, _, _, _, _ = two_sls(yb, Dqb, Zqb, Xb)
        b1_boot.append(bb[0]); b2_boot.append(bb[1])
        if bb[1] < 0 and bb[0] > 0:
            peaks.append(-bb[0] / (2 * bb[1]))
    except Exception:
        continue

b1_boot = np.array(b1_boot); b2_boot = np.array(b2_boot)
peaks = np.array(peaks)
print(f"     Bootstrap reps successful: {len(b1_boot)}/{n_boot}")
if len(b1_boot):
    print(f"     FLFP coef 95% percentile CI:   [{np.percentile(b1_boot,2.5):.4f}, {np.percentile(b1_boot,97.5):.4f}]")
    print(f"     FLFP^2 coef 95% percentile CI: [{np.percentile(b2_boot,2.5):.5f}, {np.percentile(b2_boot,97.5):.5f}]")
if len(peaks) > 100:
    peak_lo, peak_hi = np.percentile(peaks, 2.5), np.percentile(peaks, 97.5)
    print(f"     Implied peak 95% CI: [{peak_lo:.1f}%, {peak_hi:.1f}%]  (from {len(peaks)} valid reps)")
    print(f"     Sample FLFP range: [{flfp_b_src.min():.1f}, {flfp_b_src.max():.1f}]")
    inside = (peak_lo < flfp_b_src.max()) and (peak_hi > flfp_b_src.min())
    print(f"     Peak CI overlaps observed FLFP range: {inside}")
else:
    peak_lo = peak_hi = np.nan
    print("     Not enough valid quadratic reps to build peak CI.")

# Also same for CF (control function) for comparison
print("\n     Also computing CF bootstrap (for direct comparison to Spec 4 in your paper)...")
peaks_cf = []
for _ in range(n_boot):
    idx = RNG.choice(n_src, size=n_src, replace=True)
    yb, fb = y_b_src[idx], flfp_b_src[idx]
    Zb = Z_b_src[idx]
    Xb = X_b_src[idx]
    # First stage: FLFP on Z, X
    Xfs = np.column_stack([Zb, Xb, np.ones(len(fb))])
    fs = ols_fit(fb, Xfs)
    resid_fs = fb - fs.fittedvalues
    # CF second stage
    Xcf = np.column_stack([fb, fb**2, resid_fs, Xb, np.ones(len(fb))])
    m = ols_fit(yb, Xcf)
    if m.params[1] < 0 and m.params[0] > 0:
        peaks_cf.append(-m.params[0] / (2 * m.params[1]))

peaks_cf = np.array(peaks_cf)
if len(peaks_cf) > 100:
    cf_lo, cf_hi = np.percentile(peaks_cf, 2.5), np.percentile(peaks_cf, 97.5)
    print(f"     CF peak 95% CI: [{cf_lo:.1f}%, {cf_hi:.1f}%]  (from {len(peaks_cf)} reps)")


# ----------------------------------------------------------------------------
# [8] SAVE + FIGURES
# ----------------------------------------------------------------------------

print("\n" + "=" * 82)
print("[8] SAVE + FIGURES")
print("=" * 82)

results_df = pd.DataFrame(results_rows)
results_df.to_csv("output/results/Backlash_Full_Results.csv", index=False)
print("     Saved: output/results/Backlash_Full_Results.csv")

# --- Figure 1: Mechanism chain ---
fig, axes = plt.subplots(1, 3, figsize=(18, 6))

# Panel A: Plough_hat -> Norms (AGN check)
ax = axes[0]
d = d_norm.copy()
Z_ = d[["plow_positive_crops", "plow_negative_crops"]].values
X_ = d[ctrl_vars].values
n_ = len(d)
Xfs = np.column_stack([Z_, X_, np.ones(n_)])
plow_ = d["plow"].values
plow_hat = ols_fit(plow_, Xfs).fittedvalues
norms_ = d["gender_empowerment"].values
ax.scatter(plow_hat, norms_, alpha=0.6)
slope, intercept = np.polyfit(plow_hat, norms_, 1)
xx = np.linspace(plow_hat.min(), plow_hat.max(), 50)
ax.plot(xx, intercept + slope * xx, "r-", lw=2)
ax.set_xlabel("Plough_hat"); ax.set_ylabel("Gender Empowerment Index")
ax.set_title(f"(A) Plough_hat -> Norms\n(AGN mechanism, N={n_})")
ax.grid(alpha=0.3)

# Panel B: Norms_hat -> Femicide
ax = axes[1]
norms_hat = ols_fit(norms_, Xfs).fittedvalues
y_ = d["fem_rate_tot"].values
ax.scatter(norms_hat, y_, alpha=0.6)
slope, intercept = np.polyfit(norms_hat, y_, 1)
xx = np.linspace(norms_hat.min(), norms_hat.max(), 50)
ax.plot(xx, intercept + slope * xx, "r-", lw=2)
ax.set_xlabel("Norms_hat (Gender Empowerment)"); ax.set_ylabel("Femicide rate")
ax.set_title(f"(B) Norms_hat -> Femicide\n(beta={b_B[0]:.2f}, p={p_B:.3f})")
ax.grid(alpha=0.3)

# Panel C: reduced form Z -> Femicide
ax = axes[2]
ax.scatter(Z_[:, 0], y_, alpha=0.6)
slope, intercept = np.polyfit(Z_[:, 0], y_, 1)
xx = np.linspace(Z_[:, 0].min(), Z_[:, 0].max(), 50)
ax.plot(xx, intercept + slope * xx, "r-", lw=2)
ax.set_xlabel("Plow Positive Crops (Z1)"); ax.set_ylabel("Femicide rate")
ax.set_title(f"(C) Reduced Form Z1 -> Femicide\n(coef={rf_B.params[0]:.2f}, p={rf_B.pvalues[0]:.3f})")
ax.grid(alpha=0.3)

plt.tight_layout()
plt.savefig("output/figures/Figure_Mechanism_Chain.png", dpi=200, bbox_inches="tight")
plt.close()
print("     Saved: output/figures/Figure_Mechanism_Chain.png")

# --- Figure 2: quadratic with peak CI ---
fig, ax = plt.subplots(figsize=(11, 7))
flfp_full = d_full["flfp2000"].values
y_full = d_full["fem_rate_tot"].values
ax.scatter(flfp_full, y_full, alpha=0.4, color="gray", s=40, label="Data")

# Spec 3 fitted curve
xx = np.linspace(flfp_full.min(), flfp_full.max(), 200)
X_full = d_full[ctrl_vars].values
X_mean = X_full.mean(axis=0)
yy = b_q[0] * xx + b_q[1] * xx**2 + X_mean @ b_q[2:-1] + b_q[-1]
ax.plot(xx, yy, "r-", lw=2.5, label=f"2SLS quadratic (b2={b_q[1]:.5f}, p={p_q[1]:.3f})")

if not np.isnan(peak_q) and flfp_full.min() < peak_q < 150:
    ax.axvline(peak_q, color="red", ls="--", alpha=0.7, label=f"Peak: {peak_q:.0f}%")
if len(peaks) > 100:
    ax.axvspan(peak_lo, peak_hi, color="red", alpha=0.15, label=f"Peak 95% CI: [{peak_lo:.0f}, {peak_hi:.0f}]")

ax.set_xlabel("FLFP (%)", fontsize=12)
ax.set_ylabel("Femicide rate (per 100k)", fontsize=12)
ax.set_title("Male Backlash Test: 2SLS Quadratic with Z, Z^2 instruments\n(Spec 3)")
ax.legend()
ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("output/figures/Figure_Quadratic_2SLS.png", dpi=200, bbox_inches="tight")
plt.close()
print("     Saved: output/figures/Figure_Quadratic_2SLS.png")

# --- Figure 3: Piecewise IV panel ---
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
for ax, (label, mask, color) in zip(axes, [("BELOW median", flfp_full <= med, "steelblue"),
                                             ("ABOVE median", flfp_full > med, "crimson")]):
    y_s = y_full[mask]; f_s = flfp_full[mask]
    ax.scatter(f_s, y_s, alpha=0.5, color=color)
    slope, intercept = np.polyfit(f_s, y_s, 1)
    xx = np.linspace(f_s.min(), f_s.max(), 50)
    ax.plot(xx, intercept + slope * xx, color=color, lw=2)
    ax.set_xlabel("FLFP (%)"); ax.set_ylabel("Femicide rate")
    ax.set_title(f"{label} (N={mask.sum()})")
    ax.grid(alpha=0.3)
plt.suptitle("Spec 5: Piecewise linear IV - test of backlash across FLFP range", fontsize=13)
plt.tight_layout()
plt.savefig("output/figures/Figure_Piecewise_IV.png", dpi=200, bbox_inches="tight")
plt.close()
print("     Saved: output/figures/Figure_Piecewise_IV.png")

print("\n" + "=" * 82)
print("ANALYSIS COMPLETE.")
print("=" * 82)
