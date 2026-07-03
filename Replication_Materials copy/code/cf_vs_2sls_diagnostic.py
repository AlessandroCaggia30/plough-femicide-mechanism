"""
Diagnostic figure for Section 6 of the manuscript:
Why the Control Function is the recommended IV technique for
nonlinear-in-endogenous-variable models (Wooldridge 2015).

Panel A: near-collinearity of FLFP_hat and FLFP_hat^2 that kills 2SLS.
Panel B: three fits (OLS, naive 2SLS, CF) on the FLFP-femicide plane.
"""

import os
import warnings
import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)

df = pd.read_excel("data/analysis/df_nat_merged.xlsx")
for c in ["fem_rate_tot","flfp2000","plow","plow_positive_crops","plow_negative_crops",
          "agricultural_suitability","tropical_climate","large_animals",
          "political_hierarchies","economic_complexity","ln_income","ln_income_squared"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")

ctrls = ["agricultural_suitability","tropical_climate","large_animals",
         "political_hierarchies","economic_complexity","ln_income","ln_income_squared"]
req = ["fem_rate_tot","flfp2000","plow","plow_positive_crops","plow_negative_crops"]
d = df.dropna(subset=req + ctrls[:5]).copy()
for c in ctrls[5:]:
    d[c] = d[c].fillna(d[c].mean())

y = d["fem_rate_tot"].values
flfp = d["flfp2000"].values
Z = d[["plow_positive_crops","plow_negative_crops"]].values
X = d[ctrls].values.astype(float)
N = len(d)

# First stage: predict FLFP from Z + X
Xc = np.column_stack([X, np.ones(N)])
fs = OLS(flfp, np.column_stack([Z, Xc])).fit()
flfp_hat = fs.fittedvalues
resid_flfp = flfp - flfp_hat

# Correlation between FLFP_hat and FLFP_hat^2
rho = np.corrcoef(flfp_hat, flfp_hat**2)[0, 1]
print(f"Correlation FLFP_hat vs FLFP_hat^2:  {rho:.4f}")

# --- three fits ---
# 1. OLS on FLFP + FLFP^2 + X
X_ols = np.column_stack([flfp, flfp**2, X, np.ones(N)])
ols = OLS(y, X_ols).fit()
b_ols = ols.params

# 2. Naive 2SLS: use FLFP_hat + (FLFP_hat)^2 as regressors -- this is what fails
X_2sls = np.column_stack([flfp_hat, flfp_hat**2, X, np.ones(N)])
tsls = OLS(y, X_2sls).fit()
b_tsls = tsls.params

# 3. CF: FLFP + FLFP^2 + residual + X
X_cf = np.column_stack([flfp, flfp**2, resid_flfp, X, np.ones(N)])
cf = OLS(y, X_cf).fit()
b_cf = cf.params

print("\nCoefficients on FLFP and FLFP^2 across specifications:")
print(f"  OLS       : beta_1 = {b_ols[0]:+.4f} (p={ols.pvalues[0]:.3f}),  beta_2 = {b_ols[1]:+.5f} (p={ols.pvalues[1]:.3f})")
print(f"  Naive 2SLS: beta_1 = {b_tsls[0]:+.4f} (p={tsls.pvalues[0]:.3f}),  beta_2 = {b_tsls[1]:+.5f} (p={tsls.pvalues[1]:.3f})")
print(f"  CF        : beta_1 = {b_cf[0]:+.4f} (p={cf.pvalues[0]:.3f}),  beta_2 = {b_cf[1]:+.5f} (p={cf.pvalues[1]:.3f})")
print(f"  CF gamma  = {b_cf[2]:+.4f} (p={cf.pvalues[2]:.4f})  <-- endogeneity test")

# --- Build figure ---
fig, axes = plt.subplots(1, 2, figsize=(15, 6))

# Panel A: FLFP_hat vs FLFP_hat^2 near-collinearity
ax = axes[0]
ax.scatter(flfp_hat, flfp_hat**2, alpha=0.7, s=40, color="steelblue")
# Fit a line through them (collinearity visualization)
slope, intercept = np.polyfit(flfp_hat, flfp_hat**2, 1)
xx = np.linspace(flfp_hat.min(), flfp_hat.max(), 100)
ax.plot(xx, slope * xx + intercept, "r--", lw=2, label=f"Linear fit  (R$^2$ = {rho**2:.3f})")
ax.set_xlabel(r"$\widehat{FLFP}$", fontsize=13)
ax.set_ylabel(r"$(\widehat{FLFP})^2$", fontsize=13)
ax.set_title(
    f"(A) 2SLS collinearity problem\n"
    r"Corr$(\widehat{FLFP}, \widehat{FLFP}^2)$ = " + f"{rho:.3f}"
    "\n(2SLS cannot separately identify linear & quadratic terms)",
    fontsize=12,
)
ax.legend(loc="upper left", fontsize=11)
ax.grid(alpha=0.3)

# Panel B: three fits on the FLFP-femicide plane
ax = axes[1]
ax.scatter(flfp, y, alpha=0.4, s=40, color="gray", label="Data")
X_mean = X.mean(axis=0)
xx = np.linspace(flfp.min(), flfp.max(), 200)

# OLS fit
y_ols = b_ols[0] * xx + b_ols[1] * xx**2 + X_mean @ b_ols[2:-1] + b_ols[-1]
ax.plot(xx, y_ols, color="tab:blue", ls="--", lw=2.5,
        label=fr"OLS  $\beta_2$={b_ols[1]:+.5f} ($p$={ols.pvalues[1]:.3f}) — not significant")

# Naive 2SLS fit -- evaluated at FLFP_hat_bar range
y_tsls = b_tsls[0] * xx + b_tsls[1] * xx**2 + X_mean @ b_tsls[2:-1] + b_tsls[-1]
ax.plot(xx, y_tsls, color="tab:orange", ls=":", lw=2.5,
        label=fr"Naive 2SLS  $\beta_2$={b_tsls[1]:+.5f} ($p$={tsls.pvalues[1]:.3f}) — unstable")

# CF fit
y_cf = b_cf[0] * xx + b_cf[1] * xx**2 + X_mean @ b_cf[3:-1] + b_cf[-1]
ax.plot(xx, y_cf, color="tab:red", lw=3,
        label=fr"CF  $\beta_2$={b_cf[1]:+.5f} ($p$={cf.pvalues[1]:.3f}) — significant")

ax.set_xlabel("FLFP (%)", fontsize=13)
ax.set_ylabel("Femicide rate (per 100k women)", fontsize=13)
ax.set_title(
    "(B) Quadratic identification: OLS vs 2SLS vs CF\n"
    r"CF endogeneity test: $\hat\gamma$ = " + f"{b_cf[2]:+.3f}, $p$={cf.pvalues[2]:.4f}",
    fontsize=12,
)
ax.legend(loc="upper left", fontsize=10)
ax.grid(alpha=0.3)

plt.suptitle(
    "Why the Control Function is the recommended IV technique for quadratic-in-endogenous models",
    fontsize=14, fontweight="bold",
)
plt.tight_layout()
out = "output/figures/Figure_CF_vs_2SLS_Diagnostic.png"
plt.savefig(out, dpi=200, bbox_inches="tight")
plt.close()
print(f"\nSaved: {out}")
