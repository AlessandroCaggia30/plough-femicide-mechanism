"""
Sample-balance check: how are plough-positive vs plough-negative countries
distributed across development stages?

Development stages defined by terciles of ln(GDP per capita) averaged 2000-2015:
  * NO development (stage 1)  = bottom tercile
  * UNDERGOING     (stage 2)  = middle tercile
  * DONE           (stage 3)  = top tercile

Plough classification: binary AGN measure -- share of ancestors from plough
societies. Countries with plow > 0.5 are "plough-positive"; else "plough-negative".
"""

import os
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)

# ---------- Load panel and take 2000-2015 averages ----------
p = pd.read_csv("data/analysis/Panel_Full_1990_2020.csv")
p["ln_gdp_pc"] = pd.to_numeric(p["ln_gdp_pc"], errors="coerce")
p["plow"] = pd.to_numeric(p["plow"], errors="coerce")
p["fem_rate_tot"] = pd.to_numeric(p["fem_rate_tot"], errors="coerce")
p["flfp"] = pd.to_numeric(p["flfp"], errors="coerce")

sub = p[(p["year"] >= 2000) & (p["year"] <= 2015)].copy()
agg = sub.groupby("country").agg(
    ln_gdp=("ln_gdp_pc", "mean"),
    plow=("plow", "mean"),
    fem=("fem_rate_tot", "mean"),
    flfp=("flfp", "mean"),
).reset_index().dropna(subset=["ln_gdp", "plow"])
print(f"Countries with GDP and plough: N = {len(agg)}")

# ---------- Development stage: terciles of ln(GDP) ----------
agg["stage"] = pd.qcut(agg["ln_gdp"], q=3, labels=["No", "Undergoing", "Done"])

# ---------- Plough classification ----------
agg["plough_class"] = np.where(agg["plow"] > 0.5, "Plough-positive", "Plough-negative")

# ---------- 3x2 cross-tabulation ----------
ct = pd.crosstab(agg["plough_class"], agg["stage"])
ct_pct_row = pd.crosstab(agg["plough_class"], agg["stage"], normalize="index") * 100
ct_pct_col = pd.crosstab(agg["plough_class"], agg["stage"], normalize="columns") * 100

print("\n=== Contingency table (counts) ===")
print(ct.to_string())
print("\n=== Row percentages (how each plough class splits across stages) ===")
print(ct_pct_row.round(1).to_string())
print("\n=== Column percentages (composition of each stage by plough class) ===")
print(ct_pct_col.round(1).to_string())

# ---------- Chi-square test of independence ----------
from scipy.stats import chi2_contingency
chi2, pval, dof, expected = chi2_contingency(ct)
print(f"\nChi-square test: chi2 = {chi2:.2f}, df = {dof}, p = {pval:.6f}")
if pval < 0.05:
    print("-> The distribution across stages differs significantly by plough class.")
else:
    print("-> No significant imbalance detected.")

# ---------- Additional per-stage means ----------
print("\n=== Mean femicide and FLFP within each cell ===")
for col in ["fem", "flfp", "ln_gdp"]:
    print(f"\n{col}:")
    print(agg.groupby(["plough_class", "stage"])[col].mean().unstack().round(2).to_string())

# ---------- Save ----------
os.makedirs("output/results", exist_ok=True)
ct.to_csv("output/results/DevStage_Plough_CrossTab.csv")
print("\nSaved: output/results/DevStage_Plough_CrossTab.csv")
