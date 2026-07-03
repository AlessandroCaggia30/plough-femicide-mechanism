"""
Re-run descriptive figures + FE regressions on the EXTENDED country-year panel
(UNODC female outcomes + WB WDI + AGN plough).

Outcomes:
  y1 = fem_rate_total  (UNODC female-victim rate, per 100k)
  y2 = fem_rate_ipfm   (UNODC intimate-partner-or-family-member rate)

For each outcome:
  1) Pooled binned mean + OLS quadratic in FLFP
  2) Same, by plough class (overlaid, common bins)

Plus panel FE regressions: country FE, and country + year FE.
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

p = pd.read_csv("data/analysis/Panel_Extended.csv")
print(f"Panel: {len(p):,} rows, {p['iso3'].nunique()} iso3, "
      f"years {int(p['year'].min())}-{int(p['year'].max())}")

for c in ("flfp_wb", "fem_rate_total", "fem_rate_ipfm", "plow", "ln_gdp_pc"):
    p[c] = pd.to_numeric(p[c], errors="coerce")


def fit_quad(x, y, boots=1000):
    n = len(x)
    X = np.column_stack([x, x ** 2, np.ones(n)])
    m = OLS(y, X).fit()
    b1, b2, b0 = m.params
    peak = -b1 / (2 * b2) if b2 < 0 and b1 > 0 else np.nan
    peaks = []
    for _ in range(boots):
        idx = RNG.choice(n, size=n, replace=True)
        Xb = np.column_stack([x[idx], x[idx] ** 2, np.ones(n)])
        try:
            mb = OLS(y[idx], Xb).fit()
            b1b, b2b = mb.params[0], mb.params[1]
            if b2b < 0 and b1b > 0:
                peaks.append(-b1b / (2 * b2b))
        except Exception:
            pass
    peaks = np.array(peaks)
    if len(peaks) > 50:
        peak_lo, peak_hi = np.percentile(peaks, [2.5, 97.5])
    else:
        peak_lo = peak_hi = np.nan
    return {"b0": b0, "b1": b1, "b2": b2, "p_b2": m.pvalues[1],
            "peak": peak, "peak_lo": peak_lo, "peak_hi": peak_hi, "n": n}


def sem(v):
    return np.std(v) / max(np.sqrt(len(v)), 1)


def bin_stats(x, y, edges):
    means, _, _ = binned_statistic(x, y, statistic="mean", bins=edges)
    sems, _, _ = binned_statistic(x, y, statistic=sem, bins=edges)
    return means, sems


def plot_pooled(x, y, out_paths, ylabel, title, color="crimson"):
    n_bins = 20
    edges = np.linspace(x.min(), x.max(), n_bins + 1)
    centers = 0.5 * (edges[1:] + edges[:-1])
    means, sems = bin_stats(x, y, edges)
    r = fit_quad(x, y)
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.errorbar(centers, means, yerr=1.96 * sems, fmt="o", markersize=8,
                capsize=4, color="black", lw=1.5,
                label="Binned mean ± 1.96 SE", zorder=3)
    xx = np.linspace(x.min(), x.max(), 300)
    yy = r["b1"] * xx + r["b2"] * xx ** 2 + r["b0"]
    ax.plot(xx, yy, color=color, lw=2.5, label="OLS quadratic", zorder=2)
    ax.set_xlabel("FLFP (%)", fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    peak_txt = (f"peak = {r['peak']:.1f}  95% CI [{r['peak_lo']:.1f}, {r['peak_hi']:.1f}]"
                if not np.isnan(r["peak"]) else "no interior peak")
    ax.set_title(f"{title}\n{peak_txt}", fontsize=12)
    ax.legend(loc="upper right", fontsize=11)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    for out_path in out_paths:
        plt.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close()
    return r


def plot_by_plough(x_neg, y_neg, x_pos, y_pos, out_paths, ylabel, title):
    r_neg = fit_quad(x_neg, y_neg)
    r_pos = fit_quad(x_pos, y_pos)
    n_bins = 20
    xmin, xmax = min(x_neg.min(), x_pos.min()), max(x_neg.max(), x_pos.max())
    edges = np.linspace(xmin, xmax, n_bins + 1)
    centers = 0.5 * (edges[1:] + edges[:-1])
    m_neg, s_neg = bin_stats(x_neg, y_neg, edges)
    m_pos, s_pos = bin_stats(x_pos, y_pos, edges)
    dx = (edges[1] - edges[0]) * 0.15
    fig, ax = plt.subplots(figsize=(10, 6.5))
    ax.errorbar(centers - dx, m_neg, yerr=1.96 * s_neg, fmt="o", markersize=7,
                capsize=3, color="crimson", lw=1.4,
                label=f"Plough-negative (N={r_neg['n']})", zorder=3)
    ax.errorbar(centers + dx, m_pos, yerr=1.96 * s_pos, fmt="s", markersize=7,
                capsize=3, color="green", lw=1.4,
                label=f"Plough-positive (N={r_pos['n']})", zorder=3)
    xx = np.linspace(x_neg.min(), x_neg.max(), 300)
    ax.plot(xx, r_neg["b1"] * xx + r_neg["b2"] * xx**2 + r_neg["b0"],
            color="crimson", lw=2.2,
            label=f"Plough-neg OLS quad. (peak={r_neg['peak']:.1f} "
                  f"[{r_neg['peak_lo']:.1f}, {r_neg['peak_hi']:.1f}])")
    xx = np.linspace(x_pos.min(), x_pos.max(), 300)
    ax.plot(xx, r_pos["b1"] * xx + r_pos["b2"] * xx**2 + r_pos["b0"],
            color="green", lw=2.2,
            label=f"Plough-pos OLS quad. (peak={r_pos['peak']:.1f} "
                  f"[{r_pos['peak_lo']:.1f}, {r_pos['peak_hi']:.1f}])")
    ax.set_xlabel("FLFP (%)", fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.set_title(title, fontsize=12)
    ax.legend(loc="upper right", fontsize=9)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    for out_path in out_paths:
        plt.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close()
    return r_neg, r_pos


os.makedirs("output/figures", exist_ok=True)
os.makedirs("output/results", exist_ok=True)

# ----------- Total female-victim rate (main outcome) ----------- #
y_var, y_label, y_pretty = "fem_rate_total", "UNODC total female-victim rate", "female-victim"

print("\n" + "=" * 78)
print(f"OUTCOME: {y_var}")
print("=" * 78)

core = p.dropna(subset=["flfp_wb", y_var, "plow"]).copy()
core["plough_class"] = np.where(core["plow"] > 0.5, "Plough-positive", "Plough-negative")

r = plot_pooled(core["flfp_wb"].values, core[y_var].values,
                ["output/figures/Figure_Panel_Shape.png"],
                y_label, f"Extended panel, pooled ({y_pretty})")
print(f"[Pooled] N={r['n']}, b2={r['b2']:+.5f} (p={r['p_b2']:.4f}), "
      f"peak={r['peak']:.1f} [{r['peak_lo']:.1f},{r['peak_hi']:.1f}]")

d_neg = core[core["plough_class"] == "Plough-negative"]
d_pos = core[core["plough_class"] == "Plough-positive"]
r_neg, r_pos = plot_by_plough(
    d_neg["flfp_wb"].values, d_neg[y_var].values,
    d_pos["flfp_wb"].values, d_pos[y_var].values,
    ["output/figures/Figure_Panel_Shape_By_Plough.png"],
    y_label, f"Extended panel by plough class ({y_pretty})")
print(f"[By plough] neg N={r_neg['n']} peak={r_neg['peak']:.1f} "
      f"[{r_neg['peak_lo']:.1f},{r_neg['peak_hi']:.1f}], "
      f"pos N={r_pos['n']} peak={r_pos['peak']:.1f} "
      f"[{r_pos['peak_lo']:.1f},{r_pos['peak_hi']:.1f}]")
print(f"[Gap] plough-neg minus plough-pos mean = "
      f"{d_neg[y_var].mean() - d_pos[y_var].mean():+.2f}")

# ----------- Panel FE regressions ----------- #
print("\n" + "=" * 78)
print("Panel FE regressions on extended panel")
print("=" * 78)
import statsmodels.formula.api as smf

def run_fe(df, y, formula, name):
    m = smf.ols(formula, data=df).fit(cov_type="cluster",
                                       cov_kwds={"groups": df["iso3"]})
    print(f"\n-- {name} (N={int(m.nobs)}, groups={df['iso3'].nunique()}) --")
    for k in ["flfp_wb", "flfp_sq", "ln_gdp_pc"]:
        if k in m.params.index:
            print(f"  {k:>12s}: {m.params[k]:+.5f}  (SE={m.bse[k]:.5f}, "
                  f"t={m.tvalues[k]:+.2f}, p={m.pvalues[k]:.4f})")
    return m

for y_var in ["fem_rate_total"]:
    df = p.dropna(subset=["flfp_wb", y_var]).copy()
    df["flfp_sq"] = df["flfp_wb"] ** 2
    if len(df) < 200:
        continue
    run_fe(df, y_var, f"{y_var} ~ flfp_wb + flfp_sq + C(iso3)",
           f"{y_var}: country FE, quadratic FLFP")
    run_fe(df, y_var, f"{y_var} ~ flfp_wb + flfp_sq + C(iso3) + C(year)",
           f"{y_var}: country + year FE")

print("\nDone.")
