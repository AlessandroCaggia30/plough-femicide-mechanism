"""
CHAINED IV MECHANISM TEST
=========================

Causal chain (user's specification):
    Z (soil) --> Plough --> Norms --> Femicide

Instrumentation:
    Stage 1: Plough = f(Z, X)              -> Plough_hat
    Stage 2: Norms  = f(Plough_hat, X)     -> Norms_hat
    Stage 3: Femicide = f(Norms_hat, X)

This is "iterated / sequential 2SLS" (Wooldridge 2010, sec. 6.2).
Point estimates are consistent under the chain of exclusion restrictions:
    (E1) Z affects Femicide only through Plough
    (E2) Plough affects Femicide only through Norms
Standard errors must be BOOTSTRAPPED because the third-stage regressor is a
generated variable that already carries first- and second-stage noise.

Comparison specs:
    Spec CH1: Full chain (Plough_hat instruments Norms, using single instrument
              Plough_hat that is itself a linear combination of Z).
    Spec CH2: Same chain but instrumenting Norms with Z1 alone (positive crops).
    Spec CH3: Same chain but instrumenting Norms with Z2 alone (negative crops).
    Spec CH4: Reduced form of the whole chain: Femicide on Z directly (with X).
    Spec CH5: DFH mediation - put Plough_hat and Norms_hat both in second stage.
              If direct effect of Plough_hat is ~0, the chain assumption (E2) holds.

If CH2 and CH3 give SIMILAR beta -> chain is internally consistent.
If they disagree strongly -> at least one Z violates (E1) or Plough works through
non-Norms channels for that Z.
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
RNG = np.random.default_rng(20260701)


def z_score(v):
    v = np.asarray(v, float)
    return (v - np.nanmean(v)) / np.nanstd(v)


def ols_fit(y, X):
    return OLS(y, X).fit()


def add_const(X):
    return np.column_stack([X, np.ones(len(X))])


# --- Load data ---
df = pd.read_excel("data/analysis/df_nat_merged.xlsx")
numeric_needed = [
    "fem_rate_tot", "flfp2000", "plow", "plow_positive_crops", "plow_negative_crops",
    "agricultural_suitability", "tropical_climate", "large_animals",
    "political_hierarchies", "economic_complexity", "ln_income", "ln_income_squared",
    "female_ownership", "women_politics",
    "communist_dummy", "european_descent",
    "cath00", "prot00", "othchrist00", "muslim00", "hindu00",
    "trade_GDP", "polity2_2000", "oil_pc",
]
for c in numeric_needed:
    df[c] = pd.to_numeric(df[c], errors="coerce")

df["gender_empowerment"] = np.nanmean(
    np.column_stack([z_score(df["female_ownership"]), z_score(df["women_politics"])]),
    axis=1,
)

# COMPLETE AGN CONTROL STRUCTURE (matches Table III/IV of AGN 2013)
# Tier 1: AGN baseline (geo + pre-modern institutional)
AGN_BASELINE = [
    "agricultural_suitability", "tropical_climate", "large_animals",
    "political_hierarchies", "economic_complexity",
]
# Tier 2: development controls (AGN Table IV)
DEV_CONTROLS = ["ln_income", "ln_income_squared"]
# Tier 3: political / colonial / religion (post-AGN robustness)
POST_AGN = [
    "communist_dummy", "european_descent",
    "cath00", "prot00", "muslim00",
]
# Tier 4: continent fixed effects
# create dummies (drop_first to avoid collinearity)
cont_dummies = pd.get_dummies(df["continent"], prefix="cont", drop_first=True).astype(float)
df = pd.concat([df, cont_dummies], axis=1)
CONT_FE = list(cont_dummies.columns)

# Build the FULL control set: geo + dev + political + continent FE
ctrl_vars = AGN_BASELINE + DEV_CONTROLS + POST_AGN + CONT_FE
# For missing controls, impute with mean within the analysis sample later
# (standard AGN practice: they run baseline w/o all controls, then add)

req = [
    "fem_rate_tot", "flfp2000", "plow", "plow_positive_crops", "plow_negative_crops",
    "gender_empowerment",
]
# We require the baseline controls to be non-missing but IMPUTE the others.
# This preserves N while including the full control structure.
d = df.dropna(subset=req + AGN_BASELINE).copy()
# Impute remaining controls with column mean on the retained sample
for c in DEV_CONTROLS + POST_AGN:
    d[c] = d[c].fillna(d[c].mean())
for c in CONT_FE:
    d[c] = d[c].fillna(0)
N = len(d)
print(f"Sample: N = {N}")
print(f"Control structure ({len(ctrl_vars)} vars):")
print(f"  Tier 1 (AGN baseline): {AGN_BASELINE}")
print(f"  Tier 2 (development):  {DEV_CONTROLS}")
print(f"  Tier 3 (political):    {POST_AGN}")
print(f"  Tier 4 (continent FE): {CONT_FE}")

y = d["fem_rate_tot"].values
plow = d["plow"].values
norms = d["gender_empowerment"].values
Z = d[["plow_positive_crops", "plow_negative_crops"]].values
X = d[ctrl_vars].values.astype(float)
Xc = add_const(X)


def chain_point_estimate(y, plow, norms, Z, X, use_Z_cols=None):
    """
    Chained IV: Z -> Plough -> Norms -> Femicide.
    If use_Z_cols=None, uses all columns of Z.
    Returns beta on Norms_hat plus stage-wise stats.
    """
    n = len(y)
    Xc = add_const(X)
    Zsel = Z if use_Z_cols is None else Z[:, use_Z_cols]
    # Stage 1: Plough = f(Z, X)
    W1 = np.column_stack([Zsel, Xc])
    fs1 = ols_fit(plow, W1)
    plow_hat = fs1.fittedvalues
    # Stage 2: Norms = f(Plough_hat, X) - use Plough_hat as instrument
    W2 = np.column_stack([plow_hat.reshape(-1, 1), Xc])
    fs2 = ols_fit(norms, W2)
    norms_hat = fs2.fittedvalues
    # Stage 3: Femicide = f(Norms_hat, X)
    R = np.column_stack([norms_hat.reshape(-1, 1), Xc])
    b = np.linalg.pinv(R.T @ R) @ R.T @ y
    # residuals with ACTUAL norms
    R_true = np.column_stack([norms.reshape(-1, 1), Xc])
    resid = y - R_true @ b
    return {
        "beta_norms": b[0],
        "beta_all": b,
        "resid": resid,
        "plow_hat": plow_hat,
        "norms_hat": norms_hat,
        "fs1_F": _partial_F(plow, Zsel, X),
        "fs2_F": _partial_F(norms, plow_hat.reshape(-1, 1), X),
    }


def _partial_F(y_endog, Z_excluded, X):
    n = len(y_endog)
    Xc = add_const(X)
    full = ols_fit(y_endog, np.column_stack([Z_excluded, Xc]))
    restr = ols_fit(y_endog, Xc)
    q = Z_excluded.shape[1]
    k = full.df_model + 1
    return ((restr.ssr - full.ssr) / q) / (full.ssr / (n - k))


def bootstrap_chain(y, plow, norms, Z, X, use_Z_cols=None, B=2000):
    n = len(y)
    betas = []
    for _ in range(B):
        idx = RNG.choice(n, size=n, replace=True)
        try:
            r = chain_point_estimate(
                y[idx], plow[idx], norms[idx], Z[idx], X[idx], use_Z_cols
            )
            betas.append(r["beta_norms"])
        except Exception:
            continue
    return np.array(betas)


# ------------------------------------------------------------------
# HIERARCHICAL CONTROLS: how does the chain change as we add controls?
# ------------------------------------------------------------------
print("\n" + "=" * 82)
print("HIERARCHICAL CONTROLS: chain estimate as controls are added")
print("=" * 82)

def _get_X(d, vars_list):
    return d[vars_list].values.astype(float)

def _partial_F(y_endog, Z_excluded, X):
    n = len(y_endog)
    Xc = add_const(X)
    full = ols_fit(y_endog, np.column_stack([Z_excluded, Xc]))
    restr = ols_fit(y_endog, Xc)
    q = Z_excluded.shape[1]
    k = full.df_model + 1
    return ((restr.ssr - full.ssr) / q) / (full.ssr / (n - k))

tier_specs = [
    ("T0: No controls",          []),
    ("T1: AGN baseline",         AGN_BASELINE),
    ("T1+T2: + ln_income",       AGN_BASELINE + DEV_CONTROLS),
    ("T1+T2+T3: + political",    AGN_BASELINE + DEV_CONTROLS + POST_AGN),
    ("T1+T2+T3+T4: + continent", AGN_BASELINE + DEV_CONTROLS + POST_AGN + CONT_FE),
]

tier_rows = []
for lab, vars_list in tier_specs:
    Xi = _get_X(d, vars_list) if vars_list else np.zeros((N, 0))
    # Stage 1 F
    F1 = _partial_F(plow, Z, Xi)
    # Stage 2 F: Plough_hat on Norms
    Xci = add_const(Xi)
    plow_hat_i = ols_fit(plow, np.column_stack([Z, Xci])).fittedvalues
    F2 = _partial_F(norms, plow_hat_i.reshape(-1, 1), Xi)
    # Chain estimate
    ch = chain_point_estimate(y, plow, norms, Z, Xi, use_Z_cols=None)
    # Bootstrap once for SE (light: 500 reps to speed up)
    boots = []
    for _ in range(500):
        idx = RNG.choice(N, size=N, replace=True)
        try:
            r = chain_point_estimate(y[idx], plow[idx], norms[idx], Z[idx], Xi[idx], None)
            boots.append(r["beta_norms"])
        except Exception:
            continue
    boots = np.array(boots)
    se_b = boots.std() if len(boots) else np.nan
    tier_rows.append({
        "Controls": lab,
        "Stage1_F(Z->Plough)": round(F1, 2),
        "Stage2_F(P->Norms)": round(F2, 2),
        "Beta(Norms->Fem)": round(ch["beta_norms"], 3),
        "Bootstrap_SE": round(se_b, 3),
        "|t|": round(abs(ch["beta_norms"]/se_b), 2) if se_b > 0 else np.nan,
    })

hier_df = pd.DataFrame(tier_rows)
print(hier_df.to_string(index=False))
hier_df.to_csv("output/results/Chain_IV_Hierarchical_Controls.csv", index=False)
print("\nSaved: output/results/Chain_IV_Hierarchical_Controls.csv")

# ------------------------------------------------------------------
# CH1: full chain, both Z's
# ------------------------------------------------------------------
print("\n" + "=" * 82)
print("CH1: Full chain  Z1,Z2 -> Plough -> Norms -> Femicide  (FULL controls)")
print("=" * 82)
ch1 = chain_point_estimate(y, plow, norms, Z, X, use_Z_cols=None)
print(f"     Stage 1 F (Z -> Plough):        {ch1['fs1_F']:.2f}")
print(f"     Stage 2 F (Plough_hat -> Norms): {ch1['fs2_F']:.2f}")
print(f"     Beta(Norms_hat) = {ch1['beta_norms']:.4f}")

ch1_boot = bootstrap_chain(y, plow, norms, Z, X, None, B=2000)
se1 = ch1_boot.std()
t1 = ch1['beta_norms'] / se1
p1 = 2 * (1 - stats.norm.cdf(abs(t1)))
lo1, hi1 = np.percentile(ch1_boot, [2.5, 97.5])
print(f"     Bootstrap SE = {se1:.4f}, t = {t1:.2f}, p = {p1:.4f}")
print(f"     95% percentile CI: [{lo1:.4f}, {hi1:.4f}]")


# ------------------------------------------------------------------
# CH2: chain using ONLY Z1 (positive crops) at stage 1
# ------------------------------------------------------------------
print("\n" + "=" * 82)
print("CH2: Chain using Z1 alone (plow_positive_crops)")
print("=" * 82)
ch2 = chain_point_estimate(y, plow, norms, Z, X, use_Z_cols=[0])
print(f"     Stage 1 F: {ch2['fs1_F']:.2f}")
print(f"     Stage 2 F: {ch2['fs2_F']:.2f}")
print(f"     Beta(Norms_hat) = {ch2['beta_norms']:.4f}")
ch2_boot = bootstrap_chain(y, plow, norms, Z, X, [0], B=2000)
se2 = ch2_boot.std(); t2 = ch2['beta_norms']/se2; p2 = 2*(1-stats.norm.cdf(abs(t2)))
lo2, hi2 = np.percentile(ch2_boot, [2.5, 97.5])
print(f"     Bootstrap SE = {se2:.4f}, t = {t2:.2f}, p = {p2:.4f}, CI = [{lo2:.4f}, {hi2:.4f}]")


# ------------------------------------------------------------------
# CH3: chain using ONLY Z2 (negative crops) at stage 1
# ------------------------------------------------------------------
print("\n" + "=" * 82)
print("CH3: Chain using Z2 alone (plow_negative_crops)")
print("=" * 82)
ch3 = chain_point_estimate(y, plow, norms, Z, X, use_Z_cols=[1])
print(f"     Stage 1 F: {ch3['fs1_F']:.2f}")
print(f"     Stage 2 F: {ch3['fs2_F']:.2f}")
print(f"     Beta(Norms_hat) = {ch3['beta_norms']:.4f}")
ch3_boot = bootstrap_chain(y, plow, norms, Z, X, [1], B=2000)
se3 = ch3_boot.std(); t3 = ch3['beta_norms']/se3; p3 = 2*(1-stats.norm.cdf(abs(t3)))
lo3, hi3 = np.percentile(ch3_boot, [2.5, 97.5])
print(f"     Bootstrap SE = {se3:.4f}, t = {t3:.2f}, p = {p3:.4f}, CI = [{lo3:.4f}, {hi3:.4f}]")


# ------------------------------------------------------------------
# CH4: Reduced form of whole chain
# ------------------------------------------------------------------
print("\n" + "=" * 82)
print("CH4: Reduced form  Femicide = f(Z, X)")
print("=" * 82)
rf = ols_fit(y, np.column_stack([Z, Xc]))
print(f"     Z1 (plow_positive_crops): {rf.params[0]:.4f} (p={rf.pvalues[0]:.4f})")
print(f"     Z2 (plow_negative_crops): {rf.params[1]:.4f} (p={rf.pvalues[1]:.4f})")
print("     -> If Z's disagree in sign, exclusion (E1) or single-channel (E2) is violated.")

# Component test: AGN said plow_positive_crops SHOULD predict plough. Both Zs enter
# stage 1 significantly?
fs1_full = ols_fit(plow, np.column_stack([Z, Xc]))
print(f"     Stage 1: Z1 coef on Plough = {fs1_full.params[0]:.4f} (p={fs1_full.pvalues[0]:.4f})")
print(f"     Stage 1: Z2 coef on Plough = {fs1_full.params[1]:.4f} (p={fs1_full.pvalues[1]:.4f})")


# ------------------------------------------------------------------
# CH5: DFH mediation with clearer decomposition
# ------------------------------------------------------------------
print("\n" + "=" * 82)
print("CH5: Mediation IV (put Plough_hat AND Norms_hat both in 2nd stage)")
print("=" * 82)

# We need at least 2 instruments to identify 2 endogenous variables.
# Instruments: Z1, Z2, Z1^2, Z2^2, Z1*Z2  (5 -> 3 overid restrictions)
Z1, Z2 = Z[:, 0], Z[:, 1]
Zx = np.column_stack([Z1, Z2, Z1**2, Z2**2, Z1 * Z2])
Wm = np.column_stack([Zx, Xc])
PW = Wm @ np.linalg.pinv(Wm.T @ Wm) @ Wm.T
D = np.column_stack([plow, norms])
D_hat = PW @ D
R = np.column_stack([D_hat, Xc])
b = np.linalg.pinv(R.T @ R) @ R.T @ y
R_true = np.column_stack([D, Xc])
resid_dfh = y - R_true @ b
sig2 = (resid_dfh @ resid_dfh) / (N - R.shape[1])
varb = sig2 * np.linalg.pinv(R.T @ R)
se = np.sqrt(np.diag(varb))
print(f"     Plough_hat (direct effect): {b[0]:.4f} (SE={se[0]:.4f}, p={2*(1-stats.norm.cdf(abs(b[0]/se[0]))):.4f})")
print(f"     Norms_hat (indirect):       {b[1]:.4f} (SE={se[1]:.4f}, p={2*(1-stats.norm.cdf(abs(b[1]/se[1]))):.4f})")

# Hansen J
J = N * ols_fit(resid_dfh, np.column_stack([Zx, Xc])).rsquared
pJ = 1 - stats.chi2.cdf(J, 5 - 2)
print(f"     Hansen J = {J:.3f} (p={pJ:.3f}, df=3)")

# Formal decomposition (total effect breakdown)
# Total effect of Plough on Femicide (from Methodology 1)
W_tot = np.column_stack([Z, Xc])
PW_tot = W_tot @ np.linalg.pinv(W_tot.T @ W_tot) @ W_tot.T
plow_hat_tot = PW_tot @ plow
R_tot = np.column_stack([plow_hat_tot.reshape(-1, 1), Xc])
b_tot = np.linalg.pinv(R_tot.T @ R_tot) @ R_tot.T @ y
total_effect = b_tot[0]

# Indirect (through norms): (Plough -> Norms coef) x (Norms -> Femicide coef)
# Using chained specs
# alpha1 = Plough_hat -> Norms  from stage 2 regression
alpha1 = ols_fit(norms, np.column_stack([plow_hat_tot.reshape(-1, 1), Xc])).params[0]
beta_norms = ch1["beta_norms"]
indirect = alpha1 * beta_norms
direct_dfh = b[0]  # from CH5
print(f"\n     DECOMPOSITION (product-of-coefficients):")
print(f"       Total effect (Plough -> Femicide, via IV):  {total_effect:.4f}")
print(f"       Indirect (Plough -> Norms -> Femicide):     {indirect:.4f}  ({100*indirect/total_effect:.0f}% of total)")
print(f"       Direct (from CH5 mediation IV):             {direct_dfh:.4f}")
print(f"       Residual gap (Total - Indirect - Direct):   {total_effect - indirect - direct_dfh:.4f}")

# Sobel-style approximate test: SE(indirect) via delta method
# Var(alpha1 * beta) ~ beta^2 * Var(alpha1) + alpha1^2 * Var(beta)
# For now just use bootstrap
print("\n     Bootstrapping indirect effect (alpha1 * beta_norms)...")
indirect_boot = []
for _ in range(2000):
    idx = RNG.choice(N, size=N, replace=True)
    try:
        # stage 1: plough on Z
        yi, plowi, normsi, Zi, Xi = y[idx], plow[idx], norms[idx], Z[idx], X[idx]
        Xci = add_const(Xi)
        plow_hat_i = ols_fit(plowi, np.column_stack([Zi, Xci])).fittedvalues
        a1 = ols_fit(normsi, np.column_stack([plow_hat_i.reshape(-1, 1), Xci])).params[0]
        # chain estimate of beta_norms
        norms_hat_i = ols_fit(normsi, np.column_stack([plow_hat_i.reshape(-1, 1), Xci])).fittedvalues
        R_i = np.column_stack([norms_hat_i.reshape(-1, 1), Xci])
        b_i = np.linalg.pinv(R_i.T @ R_i) @ R_i.T @ yi
        indirect_boot.append(a1 * b_i[0])
    except Exception:
        continue

indirect_boot = np.array(indirect_boot)
se_ind = indirect_boot.std()
p_ind = 2 * (1 - stats.norm.cdf(abs(indirect / se_ind)))
lo_ind, hi_ind = np.percentile(indirect_boot, [2.5, 97.5])
print(f"       Bootstrap SE(indirect) = {se_ind:.4f}, p = {p_ind:.4f}")
print(f"       Indirect 95% CI: [{lo_ind:.4f}, {hi_ind:.4f}]")


# ------------------------------------------------------------------
# SUMMARY TABLE
# ------------------------------------------------------------------
print("\n" + "=" * 82)
print("SUMMARY: CHAINED IV MECHANISM TEST")
print("=" * 82)

table = pd.DataFrame([
    ["CH1 (Z1+Z2)", ch1["beta_norms"], se1, p1, f"[{lo1:.3f}, {hi1:.3f}]", ch1["fs1_F"], ch1["fs2_F"]],
    ["CH2 (Z1 only)", ch2["beta_norms"], se2, p2, f"[{lo2:.3f}, {hi2:.3f}]", ch2["fs1_F"], ch2["fs2_F"]],
    ["CH3 (Z2 only)", ch3["beta_norms"], se3, p3, f"[{lo3:.3f}, {hi3:.3f}]", ch3["fs1_F"], ch3["fs2_F"]],
], columns=["Spec", "Beta(Norms_hat)", "SE", "p_val", "95% CI", "Stage1_F", "Stage2_F"])
print(table.to_string(index=False))

decomposition = pd.DataFrame([
    ["Total (Plough -> Femicide)",  total_effect, np.nan, np.nan, np.nan, np.nan],
    ["Indirect (Plough -> Norms -> Fem)", indirect, se_ind, p_ind, lo_ind, hi_ind],
    ["Direct (Plough_hat direct)", direct_dfh, se[0], 2*(1-stats.norm.cdf(abs(b[0]/se[0]))), np.nan, np.nan],
], columns=["Effect", "Estimate", "SE", "p_val", "CI_lo", "CI_hi"])
print("\nMediation decomposition:")
print(decomposition.to_string(index=False))

# Save
table.to_csv("output/results/Chain_IV_Mechanism.csv", index=False)
decomposition.to_csv("output/results/Mediation_Decomposition.csv", index=False)
print("\nSaved: output/results/Chain_IV_Mechanism.csv")
print("Saved: output/results/Mediation_Decomposition.csv")


# ------------------------------------------------------------------
# FIGURE: three-stage chain
# ------------------------------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(18, 6))

# Panel A: Z -> Plough
ax = axes[0]
Xfs = np.column_stack([Z, Xc])
plow_hat_all = ols_fit(plow, Xfs).fittedvalues
# partial residual scatter
b_res = ols_fit(plow, Xc).resid
z_res = ols_fit(Z[:, 0], Xc).resid
ax.scatter(z_res, b_res, alpha=0.5, s=40)
ax.plot(*np.polyfit(z_res, b_res, 1).reshape(1, -1)[0] * np.array([1, 0]) + [0, 0], "r-")
xx = np.linspace(z_res.min(), z_res.max(), 50)
slope, intercept = np.polyfit(z_res, b_res, 1)
ax.plot(xx, slope * xx + intercept, "r-", lw=2)
ax.set_xlabel("Plow Positive Crops (residualized)")
ax.set_ylabel("Plough (residualized)")
ax.set_title(f"Stage 1: Z -> Plough (F={ch1['fs1_F']:.1f})")
ax.grid(alpha=0.3)

# Panel B: Plough_hat -> Norms
ax = axes[1]
n_res = ols_fit(norms, Xc).resid
p_res = ols_fit(plow_hat_all, Xc).resid
ax.scatter(p_res, n_res, alpha=0.5, s=40)
slope, intercept = np.polyfit(p_res, n_res, 1)
xx = np.linspace(p_res.min(), p_res.max(), 50)
ax.plot(xx, slope * xx + intercept, "r-", lw=2)
ax.set_xlabel("Plough_hat (residualized)")
ax.set_ylabel("Gender Empowerment (residualized)")
ax.set_title(f"Stage 2: Plough_hat -> Norms (F={ch1['fs2_F']:.1f})")
ax.grid(alpha=0.3)

# Panel C: Norms_hat -> Femicide
ax = axes[2]
norms_hat_all = ols_fit(norms, np.column_stack([plow_hat_all.reshape(-1, 1), Xc])).fittedvalues
y_res = ols_fit(y, Xc).resid
nh_res = ols_fit(norms_hat_all, Xc).resid
ax.scatter(nh_res, y_res, alpha=0.5, s=40)
slope, intercept = np.polyfit(nh_res, y_res, 1)
xx = np.linspace(nh_res.min(), nh_res.max(), 50)
ax.plot(xx, slope * xx + intercept, "r-", lw=2)
ax.set_xlabel("Norms_hat (residualized)")
ax.set_ylabel("Femicide (residualized)")
ax.set_title(f"Stage 3: Norms_hat -> Femicide (beta={ch1['beta_norms']:.2f}, p={p1:.3f})")
ax.grid(alpha=0.3)

plt.suptitle("Chained IV:  Z --> Plough --> Norms --> Femicide", fontsize=14)
plt.tight_layout()
plt.savefig("output/figures/Figure_Chain_IV.png", dpi=200, bbox_inches="tight")
plt.close()
print("Saved: output/figures/Figure_Chain_IV.png")

print("\n" + "=" * 82)
print("DONE")
print("=" * 82)
