"""
Same figure as Figure_Panel_Shape but overlaid: plough-positive (green) and
plough-negative (red) on the SAME axes. Binned means share the same bin edges
so points at the same FLFP bin can be compared directly.

A country is classified plough-positive if plow > 0.5, else plough-negative.
"""

import os
import warnings
import numpy as np
import pandas as pd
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
p["plow"] = pd.to_numeric(p["plow"], errors="coerce")
d = p.dropna(subset=["flfp", "fem_rate_tot", "plow"]).copy()
d["plough_class"] = np.where(d["plow"] > 0.5, "Plough-positive", "Plough-negative")


def fit_quadratic(x, y):
    n = len(x)
    X = np.column_stack([x, x ** 2, np.ones(n)])
    m = OLS(y, X).fit()
    b1, b2, b0 = m.params
    peak = -b1 / (2 * b2) if b2 < 0 and b1 > 0 else np.nan

    peaks = []
    for _ in range(1000):
        idx = RNG.choice(n, size=n, replace=True)
        Xb = np.column_stack([x[idx], x[idx] ** 2, np.ones(n)])
        mb = OLS(y[idx], Xb).fit()
        b1b, b2b = mb.params[0], mb.params[1]
        if b2b < 0 and b1b > 0:
            peaks.append(-b1b / (2 * b2b))
    peaks = np.array(peaks)
    if len(peaks) > 50:
        peak_lo, peak_hi = np.percentile(peaks, [2.5, 97.5])
    else:
        peak_lo = peak_hi = np.nan

    return {"b0": b0, "b1": b1, "b2": b2, "p_b2": m.pvalues[1],
            "peak": peak, "peak_lo": peak_lo, "peak_hi": peak_hi, "n": n}


# --- Data by class ---
d_neg = d[d["plough_class"] == "Plough-negative"]
d_pos = d[d["plough_class"] == "Plough-positive"]
x_neg, y_neg = d_neg["flfp"].values, d_neg["fem_rate_tot"].values
x_pos, y_pos = d_pos["flfp"].values, d_pos["fem_rate_tot"].values

# --- Fit quadratics ---
r_neg = fit_quadratic(x_neg, y_neg)
r_pos = fit_quadratic(x_pos, y_pos)

# --- Common bins across both classes so bin i is the same FLFP range ---
n_bins = 20
xmin = min(x_neg.min(), x_pos.min())
xmax = max(x_neg.max(), x_pos.max())
edges = np.linspace(xmin, xmax, n_bins + 1)
centers = 0.5 * (edges[1:] + edges[:-1])

def sem(v):
    return np.std(v) / max(np.sqrt(len(v)), 1)

mean_neg, _, _ = binned_statistic(x_neg, y_neg, statistic="mean", bins=edges)
sem_neg, _, _ = binned_statistic(x_neg, y_neg, statistic=sem, bins=edges)
mean_pos, _, _ = binned_statistic(x_pos, y_pos, statistic="mean", bins=edges)
sem_pos, _, _ = binned_statistic(x_pos, y_pos, statistic=sem, bins=edges)

# --- Figure ---
fig, ax = plt.subplots(figsize=(10, 6.5))

# Small horizontal offset so overlapping error bars stay readable
dx = (edges[1] - edges[0]) * 0.15

ax.errorbar(centers - dx, mean_neg, yerr=1.96 * sem_neg,
            fmt="o", markersize=7, capsize=3, color="crimson",
            lw=1.4, label=f"Plough-negative binned mean (N={r_neg['n']})",
            zorder=3)
ax.errorbar(centers + dx, mean_pos, yerr=1.96 * sem_pos,
            fmt="s", markersize=7, capsize=3, color="green",
            lw=1.4, label=f"Plough-positive binned mean (N={r_pos['n']})",
            zorder=3)

# Quadratic fits over each group's own x-range
xx_neg = np.linspace(x_neg.min(), x_neg.max(), 300)
yy_neg = r_neg["b1"] * xx_neg + r_neg["b2"] * xx_neg ** 2 + r_neg["b0"]
ax.plot(xx_neg, yy_neg, color="crimson", lw=2.2, linestyle="-",
        label=f"Plough-neg OLS quad. (peak={r_neg['peak']:.1f} "
              f"[{r_neg['peak_lo']:.1f}, {r_neg['peak_hi']:.1f}])",
        zorder=2)

xx_pos = np.linspace(x_pos.min(), x_pos.max(), 300)
yy_pos = r_pos["b1"] * xx_pos + r_pos["b2"] * xx_pos ** 2 + r_pos["b0"]
ax.plot(xx_pos, yy_pos, color="green", lw=2.2, linestyle="-",
        label=f"Plough-pos OLS quad. (peak={r_pos['peak']:.1f} "
              f"[{r_pos['peak_lo']:.1f}, {r_pos['peak_hi']:.1f}])",
        zorder=2)

ax.set_xlabel("FLFP (%)", fontsize=12)
ax.set_ylabel("Mean femicide in bin", fontsize=12)
ax.set_title("Binned mean + OLS quadratic, by plough class", fontsize=13)
ax.legend(loc="upper right", fontsize=9)
ax.grid(alpha=0.3)
ax.set_ylim(bottom=0)

plt.tight_layout()
out = "output/figures/Figure_Panel_Shape_By_Plough.png"
plt.savefig(out, dpi=200, bbox_inches="tight")
plt.close()

print(f"Saved: {out}")
print()
print("Plough-negative:")
print(f"  N = {r_neg['n']}, beta1={r_neg['b1']:+.4f}, beta2={r_neg['b2']:+.5f} (p={r_neg['p_b2']:.4f})")
print(f"  Peak = {r_neg['peak']:.1f}, 95% CI [{r_neg['peak_lo']:.1f}, {r_neg['peak_hi']:.1f}]")
print()
print("Plough-positive:")
print(f"  N = {r_pos['n']}, beta1={r_pos['b1']:+.4f}, beta2={r_pos['b2']:+.5f} (p={r_pos['p_b2']:.4f})")
print(f"  Peak = {r_pos['peak']:.1f}, 95% CI [{r_pos['peak_lo']:.1f}, {r_pos['peak_hi']:.1f}]")
