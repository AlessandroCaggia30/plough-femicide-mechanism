"""
FLFP by plough class on the extended panel:
  Left panel : mean FLFP by year, plough-positive vs plough-negative
               (± 1.96 SE band)
  Right panel: kernel density of FLFP pooled 1990-2024

Output: output/figures/Figure_FLFP_By_Plough.png
"""

import os
import warnings
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)

p = pd.read_csv("data/analysis/Panel_Extended.csv")
for c in ("flfp_wb", "plow"):
    p[c] = pd.to_numeric(p[c], errors="coerce")

d = p.dropna(subset=["flfp_wb", "plow"]).copy()
d["plough_class"] = np.where(d["plow"] > 0.5, "Plough-positive", "Plough-negative")

n_neg_cty = d[d["plough_class"] == "Plough-negative"]["iso3"].nunique()
n_pos_cty = d[d["plough_class"] == "Plough-positive"]["iso3"].nunique()
print(f"Countries: neg = {n_neg_cty}, pos = {n_pos_cty}")
print(f"Rows:      neg = {(d['plough_class']=='Plough-negative').sum():,}, "
      f"pos = {(d['plough_class']=='Plough-positive').sum():,}")

# Yearly mean and SE by class
def yearly(sub):
    g = sub.groupby("year")["flfp_wb"].agg(["mean", "std", "count"]).reset_index()
    g["se"] = g["std"] / np.sqrt(g["count"])
    return g

y_neg = yearly(d[d["plough_class"] == "Plough-negative"])
y_pos = yearly(d[d["plough_class"] == "Plough-positive"])

# --- FIGURE --- #
fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))

# (A) Time series
ax = axes[0]
ax.plot(y_neg["year"], y_neg["mean"], color="crimson", lw=2.2, marker="o",
        markersize=5, label=f"Plough-negative ({n_neg_cty} countries)")
ax.fill_between(y_neg["year"], y_neg["mean"] - 1.96 * y_neg["se"],
                y_neg["mean"] + 1.96 * y_neg["se"], color="crimson", alpha=0.18)
ax.plot(y_pos["year"], y_pos["mean"], color="green", lw=2.2, marker="s",
        markersize=5, label=f"Plough-positive ({n_pos_cty} countries)")
ax.fill_between(y_pos["year"], y_pos["mean"] - 1.96 * y_pos["se"],
                y_pos["mean"] + 1.96 * y_pos["se"], color="green", alpha=0.18)
ax.set_xlabel("Year", fontsize=12)
ax.set_ylabel("Mean FLFP (%)", fontsize=12)
ax.set_title("Mean FLFP over time, by plough class", fontsize=12)
ax.legend(loc="best", fontsize=10)
ax.grid(alpha=0.3)

# (B) Kernel density (pooled 1990-2024)
ax = axes[1]
x_grid = np.linspace(0, 100, 400)
for cls, color, label in [
    ("Plough-negative", "crimson", f"Plough-negative (N={(d['plough_class']=='Plough-negative').sum():,})"),
    ("Plough-positive", "green",   f"Plough-positive (N={(d['plough_class']=='Plough-positive').sum():,})"),
]:
    v = d.loc[d["plough_class"] == cls, "flfp_wb"].values
    kde = gaussian_kde(v)
    ax.fill_between(x_grid, kde(x_grid), color=color, alpha=0.25)
    ax.plot(x_grid, kde(x_grid), color=color, lw=2.2, label=label)
    ax.axvline(v.mean(), color=color, lw=1.2, linestyle="--", alpha=0.85)

ax.set_xlabel("FLFP (%)", fontsize=12)
ax.set_ylabel("Density", fontsize=12)
ax.set_title("Distribution of FLFP (pooled 1990-2024)", fontsize=12)
ax.legend(loc="upper left", fontsize=10)
ax.grid(alpha=0.3)

plt.tight_layout()
out = "output/figures/Figure_FLFP_By_Plough.png"
plt.savefig(out, dpi=200, bbox_inches="tight")
plt.close()

# Console summary
print()
print(f"Saved: {out}")
print()
print(f"Overall mean FLFP  (plough-neg): {d.loc[d['plough_class']=='Plough-negative', 'flfp_wb'].mean():.2f}%")
print(f"Overall mean FLFP  (plough-pos): {d.loc[d['plough_class']=='Plough-positive', 'flfp_wb'].mean():.2f}%")
print(f"Delta (pos - neg): "
      f"{d.loc[d['plough_class']=='Plough-positive','flfp_wb'].mean() - d.loc[d['plough_class']=='Plough-negative','flfp_wb'].mean():+.2f} pp")
