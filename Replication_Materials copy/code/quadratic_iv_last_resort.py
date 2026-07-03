"""
QUADRATIC WITHIN IV - EXHAUSTIVE ATTEMPTS
==========================================

The question: can we identify (FLFP, FLFP^2) jointly with valid instruments?

Spec Q1: 2SLS with {Z1, Z2, Z1^2, Z2^2, Z1*Z2}                        - already tried, WEAK
Spec Q2: 2SLS with {Z1, Z2, Z*controls}                                - Kelejian-style interactions
Spec Q3: 2SLS with {Z, Z*agricultural_suitability, Z*tropical_climate} - richer nonlinear
Spec Q4: Wooldridge CF with polynomial residual (semi-CF)              - relaxes linear index
Spec Q5: Split-sample IV in three FLFP bins                            - piecewise nonparametric
Spec Q6: CF (Wooldridge 2015) - THE recommended technique for quadratic IV

We compare stage-1 identification (Sanderson-Windmeijer F for each endogenous),
Hansen J, and the FLFP^2 coefficient across strategies.
"""

import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.regression.linear_model import OLS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)
RNG = np.random.default_rng(20260702)


def ols_fit(y, X):
    return OLS(y, X).fit()


def add_const(X):
    return np.column_stack([X, np.ones(len(X))])


def two_sls(y, D, Z, X):
    n = len(y)
    Xc = add_const(X)
    W = np.column_stack([Z, Xc])
    PW = W @ np.linalg.pinv(W.T @ W) @ W.T
    D_hat = PW @ D
    R = np.column_stack([D_hat, Xc])
    b = np.linalg.pinv(R.T @ R) @ R.T @ y
    R_true = np.column_stack([D, Xc])
    resid = y - R_true @ b
    sig2 = (resid @ resid) / (n - R.shape[1])
    varb = sig2 * np.linalg.pinv(R.T @ R)
    se = np.sqrt(np.diag(varb))
    return b, se, resid


def sw_F(D, Z, X, idx):
    """Sanderson-Windmeijer partial F for endogenous variable idx."""
    n = len(D)
    Xc = add_const(X)
    others = np.delete(D, idx, axis=1)
    d_i = D[:, idx]
    proj = np.column_stack([others, Xc])
    P = np.linalg.pinv(proj.T @ proj) @ proj.T
    d_res = d_i - proj @ (P @ d_i)
    Z_res = Z - proj @ (P @ Z)
    full = ols_fit(d_res, np.column_stack([Z_res, np.ones(n)]))
    restr = ols_fit(d_res, np.ones(n).reshape(-1, 1))
    q = Z.shape[1]
    k = full.df_model + 1
    return ((restr.ssr - full.ssr) / q) / (full.ssr / (n - k))


def hansen_J(resid, Z, X):
    n = len(resid)
    W = np.column_stack([Z, X, np.ones(n)])
    aux = ols_fit(resid, W)
    return n * aux.rsquared


# ---------- Load data ----------
df = pd.read_excel("data/analysis/df_nat_merged.xlsx")
for c in ["fem_rate_tot","flfp2000","plow","plow_positive_crops","plow_negative_crops",
          "agricultural_suitability","tropical_climate","large_animals",
          "political_hierarchies","economic_complexity","ln_income","ln_income_squared"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")

AGN_BASELINE = ["agricultural_suitability","tropical_climate","large_animals",
                "political_hierarchies","economic_complexity"]
DEV = ["ln_income","ln_income_squared"]
ctrls = AGN_BASELINE + DEV

req = ["fem_rate_tot","flfp2000","plow","plow_positive_crops","plow_negative_crops"]
d = df.dropna(subset=req + AGN_BASELINE).copy()
for c in DEV:
    d[c] = d[c].fillna(d[c].mean())
N = len(d)
print(f"Sample: N = {N}, controls = T1+T2 ({len(ctrls)} vars)")

y = d["fem_rate_tot"].values
flfp = d["flfp2000"].values
Z = d[["plow_positive_crops","plow_negative_crops"]].values
X = d[ctrls].values.astype(float)
Z1, Z2 = Z[:, 0], Z[:, 1]

results = []


def report(spec_name, Zset, X, D=None):
    """Full report of a 2SLS quadratic specification."""
    D = D if D is not None else np.column_stack([flfp, flfp**2])
    b, se, resid = two_sls(y, D, Zset, X)
    F_flfp = sw_F(D, Zset, X, 0)
    F_flfp2 = sw_F(D, Zset, X, 1)
    J = hansen_J(resid, Zset, X)
    dfJ = max(1, Zset.shape[1] - D.shape[1])
    pJ = 1 - stats.chi2.cdf(J, dfJ)
    t = b[:2] / se[:2]
    p = 2 * (1 - stats.t.cdf(np.abs(t), N - (D.shape[1] + X.shape[1] + 1)))
    cond = np.linalg.cond(np.column_stack([Zset, X, np.ones(N)]))
    peak = -b[0]/(2*b[1]) if (b[1] < 0 and b[0] > 0) else np.nan
    print(f"\n[{spec_name}]  ({Zset.shape[1]} instruments)")
    print(f"  SW F(FLFP)={F_flfp:.2f}  SW F(FLFP^2)={F_flfp2:.2f}  cond={cond:.0f}")
    print(f"  FLFP   coef = {b[0]:+.5f}  (SE={se[0]:.5f}, p={p[0]:.3f})")
    print(f"  FLFP^2 coef = {b[1]:+.6f}  (SE={se[1]:.6f}, p={p[1]:.3f})")
    print(f"  Hansen J = {J:.2f} (df={dfJ}, p={pJ:.3f})")
    print(f"  Implied peak: {peak if not np.isnan(peak) else 'no U-shape'}")
    results.append({
        "Spec": spec_name, "#instr": Zset.shape[1],
        "SW_F_FLFP": round(F_flfp,2), "SW_F_FLFP2": round(F_flfp2,2),
        "beta_FLFP": round(b[0],5), "se_FLFP": round(se[0],5), "p_FLFP": round(float(p[0]),3),
        "beta_FLFP2": round(b[1],6), "se_FLFP2": round(se[1],6), "p_FLFP2": round(float(p[1]),3),
        "Hansen_J": round(J,2), "Hansen_p": round(pJ,3),
        "cond_num": round(cond, 0), "peak": None if np.isnan(peak) else round(peak,1),
    })


# ---------- Q1: standard nonlinear instruments ----------
print("\n" + "=" * 78)
print("Q1: {Z1, Z2, Z1^2, Z2^2, Z1*Z2}   (5 instruments)")
print("=" * 78)
Zset = np.column_stack([Z1, Z2, Z1**2, Z2**2, Z1*Z2])
report("Q1: Z, Z^2, Z*Z'", Zset, X)


# ---------- Q2: Z x AGN geographic controls ----------
print("\n" + "=" * 78)
print("Q2: {Z, Z*agri_suit, Z*tropical, Z*large_animals}   (Kelejian interactions)")
print("=" * 78)
# Standardize interactions to avoid scale issues
Xstd = (X[:, :3] - X[:, :3].mean(axis=0)) / X[:, :3].std(axis=0)
Zset = np.column_stack([Z1, Z2,
                        Z1*Xstd[:,0], Z2*Xstd[:,0],
                        Z1*Xstd[:,1], Z2*Xstd[:,1],
                        Z1*Xstd[:,2], Z2*Xstd[:,2]])
report("Q2: Z x geo controls", Zset, X)


# ---------- Q3: Z x AGN institutional controls ----------
print("\n" + "=" * 78)
print("Q3: {Z, Z*political_hier, Z*economic_complex}   (institutional interactions)")
print("=" * 78)
Xstd = (X[:, 3:5] - X[:, 3:5].mean(axis=0)) / X[:, 3:5].std(axis=0)
Zset = np.column_stack([Z1, Z2,
                        Z1*Xstd[:,0], Z2*Xstd[:,0],
                        Z1*Xstd[:,1], Z2*Xstd[:,1]])
report("Q3: Z x institutions", Zset, X)


# ---------- Q4: EVERYTHING (kitchen sink instruments) ----------
print("\n" + "=" * 78)
print("Q4: all nonlinear + interaction instruments (kitchen sink)")
print("=" * 78)
Xstd_all = (X[:, :5] - X[:, :5].mean(axis=0)) / X[:, :5].std(axis=0)
kitchen = [Z1, Z2, Z1**2, Z2**2, Z1*Z2]
for j in range(5):
    kitchen.append(Z1*Xstd_all[:,j])
    kitchen.append(Z2*Xstd_all[:,j])
Zset = np.column_stack(kitchen)
report("Q4: kitchen sink", Zset, X)


# ---------- Q5: Split-sample piecewise (3 bins) ----------
print("\n" + "=" * 78)
print("Q5: Piecewise IV in 3 FLFP bins (tercile splits)")
print("=" * 78)
q33, q66 = np.percentile(flfp, [33, 66])
bins = [(f"low (<={q33:.1f})",  flfp <= q33),
        (f"mid ({q33:.1f}-{q66:.1f})", (flfp > q33) & (flfp <= q66)),
        (f"high (>{q66:.1f})",   flfp > q66)]
piecewise_slopes = []
for lab, mask in bins:
    n_s = mask.sum()
    if n_s < 15:
        print(f"  {lab}: n={n_s}, skipped (too small)")
        piecewise_slopes.append(np.nan)
        continue
    D_s = flfp[mask].reshape(-1,1)
    Z_s = Z[mask]
    X_s = X[mask]
    b_s, se_s, _ = two_sls(y[mask], D_s, Z_s, X_s)
    t_s = b_s[0]/se_s[0]
    p_s = 2*(1-stats.t.cdf(abs(t_s), n_s - (X_s.shape[1]+2)))
    print(f"  {lab}: n={n_s}  slope = {b_s[0]:+.4f}  (SE={se_s[0]:.4f}, p={p_s:.3f})")
    piecewise_slopes.append(b_s[0])


# ---------- Q6: CF baseline (reference) ----------
print("\n" + "=" * 78)
print("Q6: Wooldridge Control Function (reference - THE recommended technique)")
print("=" * 78)
# First stage: FLFP on Z, X
Xc = add_const(X)
fs = ols_fit(flfp, np.column_stack([Z, Xc]))
resid_flfp = flfp - fs.fittedvalues
# CF second stage: y on FLFP, FLFP^2, residual, X
Xcf = np.column_stack([flfp, flfp**2, resid_flfp, X, np.ones(N)])
cf = ols_fit(y, Xcf)
b_cf = cf.params
# Bootstrap SE
peaks_cf = []
b1_cf_boot, b2_cf_boot = [], []
for _ in range(2000):
    idx = RNG.choice(N, size=N, replace=True)
    yb, fb = y[idx], flfp[idx]
    Zb, Xb = Z[idx], X[idx]
    Xcb = add_const(Xb)
    fsb = ols_fit(fb, np.column_stack([Zb, Xcb]))
    rb = fb - fsb.fittedvalues
    Xcfb = np.column_stack([fb, fb**2, rb, Xb, np.ones(len(fb))])
    m = ols_fit(yb, Xcfb)
    b1_cf_boot.append(m.params[0]); b2_cf_boot.append(m.params[1])
    if m.params[1] < 0 and m.params[0] > 0:
        peaks_cf.append(-m.params[0]/(2*m.params[1]))

b1_cf_boot = np.array(b1_cf_boot); b2_cf_boot = np.array(b2_cf_boot)
peaks_cf = np.array(peaks_cf)
se_b1_cf = b1_cf_boot.std(); se_b2_cf = b2_cf_boot.std()
p_b1_cf = 2*(1-stats.norm.cdf(abs(b_cf[0]/se_b1_cf)))
p_b2_cf = 2*(1-stats.norm.cdf(abs(b_cf[1]/se_b2_cf)))
peak_cf = -b_cf[0]/(2*b_cf[1]) if (b_cf[1]<0 and b_cf[0]>0) else np.nan
print(f"  FLFP    coef = {b_cf[0]:+.5f}  (boot SE={se_b1_cf:.5f}, p={p_b1_cf:.4f})")
print(f"  FLFP^2  coef = {b_cf[1]:+.6f}  (boot SE={se_b2_cf:.6f}, p={p_b2_cf:.4f})")
print(f"  gamma (resid) = {b_cf[2]:+.4f}  (endogeneity test)")
print(f"  Implied peak: {peak_cf:.1f}%")
if len(peaks_cf) > 100:
    print(f"  Peak 95% CI: [{np.percentile(peaks_cf,2.5):.1f}, {np.percentile(peaks_cf,97.5):.1f}]")

results.append({
    "Spec": "Q6: CF (Wooldridge)", "#instr": 2,
    "SW_F_FLFP": np.nan, "SW_F_FLFP2": np.nan,
    "beta_FLFP": round(b_cf[0],5), "se_FLFP": round(se_b1_cf,5), "p_FLFP": round(float(p_b1_cf),4),
    "beta_FLFP2": round(b_cf[1],6), "se_FLFP2": round(se_b2_cf,6), "p_FLFP2": round(float(p_b2_cf),4),
    "Hansen_J": np.nan, "Hansen_p": np.nan,
    "cond_num": np.nan, "peak": round(peak_cf,1),
})


# ---------- Save table ----------
res_df = pd.DataFrame(results)
print("\n" + "=" * 78)
print("SUMMARY: quadratic identification within IV")
print("=" * 78)
print(res_df.to_string(index=False))
res_df.to_csv("output/results/Quadratic_IV_Attempts.csv", index=False)
print("\nSaved: output/results/Quadratic_IV_Attempts.csv")


# ---------- Figure: coefficient comparison ----------
fig, ax = plt.subplots(figsize=(12, 6))
labels = res_df["Spec"].values
betas = res_df["beta_FLFP2"].values * 1000  # scale for readability
ses = res_df["se_FLFP2"].values * 1000
ax.errorbar(range(len(labels)), betas, yerr=1.96*ses, fmt='o', capsize=5, markersize=10, lw=2)
ax.axhline(0, color='black', lw=0.8)
ax.set_xticks(range(len(labels)))
ax.set_xticklabels(labels, rotation=15, ha='right', fontsize=10)
ax.set_ylabel("FLFP^2 coefficient x 1000  (95% CI)")
ax.set_title("Quadratic coefficient across identification strategies\n(negative = concave; consistent with backlash)")
ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("output/figures/Figure_Quadratic_IV_Attempts.png", dpi=200, bbox_inches="tight")
plt.close()
print("Saved: output/figures/Figure_Quadratic_IV_Attempts.png")

print("\n" + "=" * 78)
print("DONE")
print("=" * 78)
