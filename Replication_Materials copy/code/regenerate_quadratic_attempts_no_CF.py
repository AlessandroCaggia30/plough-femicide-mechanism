"""
Regenerate Figure_Quadratic_IV_Attempts.png WITHOUT the CF panel.
Only the failed 2SLS specifications are shown, to make the point that
none of them identifies FLFP^2 reliably.
"""

import os
import warnings
import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

warnings.filterwarnings("ignore")
BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)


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
    return b, se


# --- Data ---
df = pd.read_excel("data/analysis/df_nat_merged.xlsx")
for c in ["fem_rate_tot","flfp2000","plow","plow_positive_crops","plow_negative_crops",
          "agricultural_suitability","tropical_climate","large_animals",
          "political_hierarchies","economic_complexity","ln_income","ln_income_squared"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")
AGN = ["agricultural_suitability","tropical_climate","large_animals",
       "political_hierarchies","economic_complexity"]
DEV = ["ln_income","ln_income_squared"]
ctrls = AGN + DEV
req = ["fem_rate_tot","flfp2000","plow","plow_positive_crops","plow_negative_crops"]
d = df.dropna(subset=req + AGN).copy()
for c in DEV:
    d[c] = d[c].fillna(d[c].mean())
N = len(d)
y = d["fem_rate_tot"].values
flfp = d["flfp2000"].values
Z = d[["plow_positive_crops","plow_negative_crops"]].values
X = d[ctrls].values.astype(float)
Z1, Z2 = Z[:,0], Z[:,1]

results = []


def run(label, Zset, X):
    D = np.column_stack([flfp, flfp**2])
    b, se = two_sls(y, D, Zset, X)
    results.append({
        "Spec": label,
        "beta2": b[1] * 1000,   # scale x1000 for readability
        "se2":   se[1] * 1000,
    })


# Q1: Z, Z^2, Z*Z'
run("Q1: Z, Z$^2$, Z$\\times$Z'",
    np.column_stack([Z1, Z2, Z1**2, Z2**2, Z1*Z2]), X)

# Q2: Z x geo controls
Xstd = (X[:,:3] - X[:,:3].mean(axis=0)) / X[:,:3].std(axis=0)
run("Q2: Z $\\times$ geo",
    np.column_stack([Z1, Z2,
                     Z1*Xstd[:,0], Z2*Xstd[:,0],
                     Z1*Xstd[:,1], Z2*Xstd[:,1],
                     Z1*Xstd[:,2], Z2*Xstd[:,2]]), X)

# Q3: Z x institutions
Xstd = (X[:,3:5] - X[:,3:5].mean(axis=0)) / X[:,3:5].std(axis=0)
run("Q3: Z $\\times$ institutions",
    np.column_stack([Z1, Z2,
                     Z1*Xstd[:,0], Z2*Xstd[:,0],
                     Z1*Xstd[:,1], Z2*Xstd[:,1]]), X)

# Q4: kitchen sink
Xstd_all = (X[:,:5] - X[:,:5].mean(axis=0)) / X[:,:5].std(axis=0)
kitchen = [Z1, Z2, Z1**2, Z2**2, Z1*Z2]
for j in range(5):
    kitchen.append(Z1*Xstd_all[:,j])
    kitchen.append(Z2*Xstd_all[:,j])
run("Q4: kitchen sink", np.column_stack(kitchen), X)


# --- Plot ---
fig, ax = plt.subplots(figsize=(11, 6))
labels = [r["Spec"] for r in results]
betas = np.array([r["beta2"] for r in results])
ses = np.array([r["se2"] for r in results])
ax.errorbar(range(len(labels)), betas, yerr=1.96*ses,
            fmt='o', capsize=6, markersize=12, lw=2.5, color="tab:blue")
ax.axhline(0, color='black', lw=0.8)
ax.set_xticks(range(len(labels)))
ax.set_xticklabels(labels, rotation=15, ha='right', fontsize=11)
ax.set_ylabel(r"FLFP$^2$ coefficient $\times$ 1000  (95% CI)", fontsize=12)
ax.set_title(
    "Joint 2SLS quadratic: FLFP$^2$ coefficient across instrument sets\n"
    "Every specification: wide CI straddles zero; sign flips across specs",
    fontsize=13,
)
ax.grid(alpha=0.3)
plt.tight_layout()
out = "output/figures/Figure_Quadratic_IV_Attempts.png"
plt.savefig(out, dpi=200, bbox_inches="tight")
plt.close()
print(f"Saved: {out}")

# Report
for r in results:
    print(f"  {r['Spec']:30s}  beta_2 (x1000) = {r['beta2']:+.3f}  (SE={r['se2']:.3f})")
