"""
Mediator sweep. Chained-IV test of whether each candidate AGN empowerment
variable mediates the plough -> femicide relationship.

Design (Dippel-Ferrara-Heblich / two-step IV, cross-section):
  Stage 1  plow      ~ Z + X          (Z = plow_pos crops + plow_neg crops)
  Stage 2  mediator  ~ plow_hat + X   (does plough shift the mediator?)
  Stage 3  femicide  ~ mediator_hat + X + (plow_hat)  (chain coefficient)

Chained-IV point estimate for the mediator effect on femicide is delivered by
2SLS of femicide on the mediator, using Z as the excluded instrument set
(so Z operates only via plow -> mediator).

Femicide outcome (country cross-section):
  Country-level average of UNODC fem_rate_total, 2005-2019 (peak coverage
  window), from data/analysis/Panel_Extended.csv.  Iso3 -> AGN 'isocode' via
  the isocode key that already lives in crosscountry_dataset.dta.

Mediators tested:
  flfp2000, female_ownership, women_politics, polity2_2000

Controls (three tiers):
  T1  geographies:      agricultural_suitability, tropical_climate,
                        large_animals, political_hierarchies,
                        economic_complexity
  T2  T1 + ln_income
  T3  T2 + continent fixed effects
"""

import os
import warnings
import numpy as np
import pandas as pd
from linearmodels.iv import IV2SLS
from statsmodels.regression.linear_model import OLS
import statsmodels.api as sm

warnings.filterwarnings("ignore")
BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)

# ------------------------------------------------------------------ data ---- #
X = pd.read_stata("data/original_AGN/crosscountry_dataset.dta")
X.columns = [c.lower() for c in X.columns]

fem = pd.read_csv("data/analysis/Panel_Extended.csv")
sub = fem[(fem["year"] >= 2005) & (fem["year"] <= 2019)]
femc = (sub.dropna(subset=["fem_rate_total"])
           .groupby("iso3", as_index=False)["fem_rate_total"].mean()
           .rename(columns={"iso3": "isocode", "fem_rate_total": "fem"}))

d = X.merge(femc, on="isocode", how="left")
print(f"AGN cross-section: {len(d)} rows. With femicide merged: "
      f"{d['fem'].notna().sum()}.")
print(f"With plow, Z1, Z2, ln_income: "
      f"{d.dropna(subset=['plow','plow_positive_crops','plow_negative_crops','ln_income','fem']).shape[0]}")

Z_COLS = ["plow_positive_crops", "plow_negative_crops"]
T1 = ["agricultural_suitability", "tropical_climate", "large_animals",
      "political_hierarchies", "economic_complexity"]
T2 = T1 + ["ln_income"]

MEDIATORS = [
    ("flfp2000",         "FLFP (WB 2000)"),
    ("female_ownership", "Female ownership share"),
    ("women_politics",   "Women in politics"),
    ("polity2_2000",     "Polity2 (regime)"),
]


def add_continent_dummies(df):
    c = pd.get_dummies(df["continent"], prefix="cont", drop_first=True)
    for col in c.columns:
        df[col] = c[col].astype(int)
    return list(c.columns)


def prep(df, mediator, controls):
    cols = ["plow", mediator, "fem"] + Z_COLS + controls
    return df.dropna(subset=cols).copy()


def _fit_ols_hc1(y, X):
    X = sm.add_constant(X, has_constant="add")
    return sm.OLS(y, X).fit(cov_type="HC1")


def stage1_F(df, controls):
    """Return partial F of Z on plow, controlling for X."""
    X_ctrl = df[controls] if controls else pd.DataFrame(index=df.index)
    # restricted: plow ~ X only
    r_res = _fit_ols_hc1(df["plow"], X_ctrl)
    # unrestricted: plow ~ X + Z
    r_unr = _fit_ols_hc1(df["plow"], pd.concat([X_ctrl, df[Z_COLS]], axis=1))
    rss_r = float(((r_res.resid) ** 2).sum())
    rss_u = float(((r_unr.resid) ** 2).sum())
    q = len(Z_COLS)
    n_k = int(r_unr.df_resid)
    return ((rss_r - rss_u) / q) / (rss_u / n_k) if rss_u > 0 else np.nan


def run_spec(df, mediator, controls, tier_label):
    """Return dict with Stage-1 F, Stage-2 (plough -> mediator),
    Stage-3 chained IV (fem on mediator instrumented by Z), full mediator on
    fem sample."""

    d1 = prep(df, mediator, controls)
    if len(d1) < 30:
        return None

    # Drop any control that has zero variance in this subsample (e.g. continent
    # dummy that no longer identifies).
    controls_used = [c for c in controls if d1[c].nunique(dropna=True) > 1]
    # Iteratively drop linearly-dependent controls (continent dummies that
    # perfectly co-vary with others in this subsample). Rank check on
    # [const, controls_used, endog=plow]; drop candidates from the end.
    def _rank(cols):
        M = np.column_stack([np.ones(len(d1)), d1[cols].values, d1["plow"].values])
        return np.linalg.matrix_rank(M), M.shape[1]
    r, k = _rank(controls_used)
    while r < k and controls_used:
        controls_used.pop()  # drop last (continent dummies come last)
        r, k = _rank(controls_used)

    F1 = stage1_F(d1, controls_used)

    # Stage 2: mediator ~ plow (endog, IV by Z) + controls
    X_ctrl = d1[controls_used] if controls_used else pd.DataFrame(index=d1.index)
    exog_s2 = sm.add_constant(X_ctrl, has_constant="add")
    m_s2 = IV2SLS(dependent=d1[mediator], exog=exog_s2,
                  endog=d1[["plow"]], instruments=d1[Z_COLS]).fit(cov_type="robust")
    b_plow_on_M = float(m_s2.params["plow"])
    t_plow_on_M = float(m_s2.tstats["plow"])
    p_plow_on_M = float(m_s2.pvalues["plow"])

    # Stage 3 / chained IV: femicide ~ mediator (endog), IV = Z, + controls
    m_s3 = IV2SLS(dependent=d1["fem"], exog=exog_s2,
                  endog=d1[[mediator]], instruments=d1[Z_COLS]).fit(cov_type="robust")
    b_med_on_fem = float(m_s3.params[mediator])
    t_med_on_fem = float(m_s3.tstats[mediator])
    p_med_on_fem = float(m_s3.pvalues[mediator])
    ci_lo, ci_hi = m_s3.conf_int().loc[mediator]

    return {
        "tier": tier_label, "mediator": mediator, "N": int(len(d1)),
        "F_stage1": F1,
        "plow->M_b": b_plow_on_M, "plow->M_t": t_plow_on_M, "plow->M_p": p_plow_on_M,
        "M->fem_b":  b_med_on_fem, "M->fem_t":  t_med_on_fem, "M->fem_p":  p_med_on_fem,
        "M->fem_ci_lo": ci_lo, "M->fem_ci_hi": ci_hi,
    }


# Add continent dummies
CONT_D = add_continent_dummies(d)

TIERS = {
    "T1 geographies": T1,
    "T2 +ln_income":  T2,
    "T3 +continent":  T2 + CONT_D,
}

# ------------------------------------------------------------------ run ---- #
results = []
for tier_label, controls in TIERS.items():
    for med_var, _ in MEDIATORS:
        r = run_spec(d, med_var, controls, tier_label)
        if r is not None:
            results.append(r)

R = pd.DataFrame(results)
os.makedirs("output/results", exist_ok=True)
R.to_csv("output/results/Mediator_Sweep.csv", index=False)

# ------------------------------------------------------------- summary ---- #
print("\n" + "=" * 90)
print("MEDIATOR SWEEP  |  chained IV:  plow -> mediator -> femicide")
print("=" * 90)

for tier in TIERS:
    print(f"\n---- {tier} ----")
    sub = R[R["tier"] == tier].copy()
    for _, row in sub.iterrows():
        print(f"  {row['mediator']:<18s} N={row['N']:>3d}  "
              f"Stage-1 F(Z->plow)={row['F_stage1']:6.2f}  |  "
              f"plow->M  b={row['plow->M_b']:+8.3f} (t={row['plow->M_t']:+5.2f}, "
              f"p={row['plow->M_p']:.3f})  |  "
              f"M->fem   b={row['M->fem_b']:+9.3f} (t={row['M->fem_t']:+5.2f}, "
              f"p={row['M->fem_p']:.3f})  95% CI [{row['M->fem_ci_lo']:+.2f}, "
              f"{row['M->fem_ci_hi']:+.2f}]")

print("\nSaved: output/results/Mediator_Sweep.csv")
