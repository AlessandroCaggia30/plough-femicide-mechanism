"""
Single figure: pooled-panel binned scatter + OLS quadratic fit.
Style of Task 1 middle panel (country dots) but WITHOUT LOWESS and WITH the
OLS quadratic overlaid instead.
"""

import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import binned_statistic
from statsmodels.regression.linear_model import OLS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)
RNG = np.random.default_rng(20260703)

p = pd.read_csv("data/analysis/Panel_Full_1990_2020.csv")
p["flfp"] = pd.to_numeric(p["flfp"], errors="coerce")
p["fem_rate_tot"] = pd.to_numeric(p["fem_rate_tot"], errors="coerce")
d = p.dropna(subset=["flfp", "fem_rate_tot"]).copy()
x = d["flfp"].values
y = d["fem_rate_tot"].values
n = len(x)

# OLS quadratic
X = np.column_stack([x, x ** 2, np.ones(n)])
m = OLS(y, X).fit()
b1, b2, b0 = m.params
peak = -b1 / (2 * b2) if b2 < 0 and b1 > 0 else np.nan

# Bootstrap peak CI
peaks = []
for _ in range(2000):
    idx = RNG.choice(n, size=n, replace=True)
    Xb = np.column_stack([x[idx], x[idx] ** 2, np.ones(n)])
    mb = OLS(y[idx], Xb).fit()
    b1b, b2b = mb.params[0], mb.params[1]
    if b2b < 0 and b1b > 0:
        peaks.append(-b1b / (2 * b2b))
peaks = np.array(peaks)
peak_lo, peak_hi = np.percentile(peaks, [2.5, 97.5])
z45 = (peaks.mean() - 45) / peaks.std()
p_z45 = 2 * (1 - stats.norm.cdf(abs(z45)))

# Binned means
n_bins = 20
bin_means, edges, _ = binned_statistic(x, y, statistic="mean", bins=n_bins)
bin_sems, _, _ = binned_statistic(
    x, y, statistic=lambda v: np.std(v) / max(np.sqrt(len(v)), 1), bins=n_bins,
)
centers = 0.5 * (edges[1:] + edges[:-1])

# --- FIGURE (Panel-D style: clean, minimal) ---
fig, ax = plt.subplots(figsize=(9, 6))

# Binned means with 95% CI (main visual element)
ax.errorbar(centers, bin_means, yerr=1.96 * bin_sems,
            fmt="o", markersize=8, capsize=4, color="black",
            lw=1.5, label="Binned mean ± 1.96 SE", zorder=3)

# OLS quadratic fit (replaces the LOWESS)
xx = np.linspace(x.min(), x.max(), 300)
yy = b1 * xx + b2 * xx ** 2 + b0
ax.plot(xx, yy, color="crimson", lw=2.5, label="OLS quadratic", zorder=2)

ax.set_xlabel("FLFP (%)", fontsize=12)
ax.set_ylabel("Mean femicide in bin", fontsize=12)
ax.set_title("Binned mean + OLS quadratic on the pooled panel", fontsize=13)
ax.legend(loc="upper right", fontsize=11)
ax.grid(alpha=0.3)

plt.tight_layout()
out = "output/figures/Figure_Panel_Shape.png"
plt.savefig(out, dpi=200, bbox_inches="tight")
plt.close()
print(f"Saved: {out}")
print(f"N = {n}")
print(f"OLS quadratic: b1={b1:+.4f}, b2={b2:+.5f}, p(b2)={m.pvalues[1]:.4f}")
print(f"Peak = {peak:.1f}, 95% CI [{peak_lo:.1f}, {peak_hi:.1f}]")
print(f"H0: peak=45 -> z={z45:.2f}, p={p_z45:.3f}")
