"""
CORRECTED IV ANALYSIS: FLFP → Femicide
======================================
This script fixes the conceptual mismatch by properly instrumenting FLFP.

Key insight from AGN (2013):
- Historical plow agriculture → Gender norms → FLFP
- We use Plow (and plow crop suitability) as INSTRUMENTS for FLFP

For the quadratic (inverted-U) relationship, we use the CONTROL FUNCTION approach:
1. First stage: FLFP = π₀ + π₁·Plow + π₂·X + ν
2. Save residuals ν̂ from first stage
3. Second stage: Femicide = β₀ + β₁·FLFP + β₂·FLFP² + γ·ν̂ + δ·X + ε

The control function approach handles endogeneity in nonlinear models and allows
testing the inverted-U causally.

Author: Analysis Script
Date: January 2025
"""

import pandas as pd
import numpy as np
from scipy import stats
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant
from statsmodels.stats.outliers_influence import OLSInfluence
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
import warnings
warnings.filterwarnings('ignore')

import os
os.chdir("/Users/Alessandro/Desktop/ESS/2nd semester/crime group project/Replication_Materials copy")

print("=" * 80)
print("CORRECTED IV ANALYSIS: Instrumenting FLFP (not Plow)")
print("Following AGN (2013) identification strategy")
print("=" * 80)

# ============================================================================
# 1. LOAD AND PREPARE DATA
# ============================================================================
print("\n[1] Loading data...")

df = pd.read_excel('data/analysis/df_nat_merged.xlsx')
print(f"Loaded: {df.shape[0]} countries, {df.shape[1]} variables")

# Convert numeric columns
numeric_cols = ['fem_rate_tot', 'plow', 'flfp2000', 'plow_negative_crops',
                'plow_positive_crops', 'agricultural_suitability', 'tropical_climate',
                'large_animals', 'political_hierarchies', 'economic_complexity', 'ln_income']

for col in numeric_cols:
    if col in df.columns:
        df[col] = pd.to_numeric(df[col], errors='coerce')

# Create FLFP variable (check various names)
flfp_var = None
for v in ['flfp2000', 'flfp', 'female_lfp']:
    if v in df.columns and df[v].notna().sum() > 50:
        flfp_var = v
        df['flfp'] = df[v]
        break

if flfp_var is None:
    print("ERROR: No FLFP variable found!")
    exit()

print(f"Using FLFP variable: {flfp_var}")

# Create analysis sample
required = ['fem_rate_tot', 'flfp', 'plow', 'plow_negative_crops', 'plow_positive_crops']
df_analysis = df.dropna(subset=required).copy()
df_analysis['flfp_sq'] = df_analysis['flfp'] ** 2

print(f"Analysis sample: N = {len(df_analysis)}")

# ============================================================================
# 2. DESCRIPTIVE STATISTICS
# ============================================================================
print("\n[2] Descriptive Statistics...")

desc_vars = ['fem_rate_tot', 'flfp', 'plow', 'plow_negative_crops', 'plow_positive_crops']
print("\n" + df_analysis[desc_vars].describe().round(3).to_string())

# ============================================================================
# 3. OLS BASELINE (for comparison)
# ============================================================================
print("\n" + "=" * 80)
print("[3] OLS BASELINE (potentially biased)")
print("=" * 80)

y = df_analysis['fem_rate_tot'].values
X_ols = add_constant(df_analysis[['flfp', 'flfp_sq']])
ols_model = OLS(y, X_ols).fit(cov_type='HC3')

print("\nOLS: Femicide = β₀ + β₁·FLFP + β₂·FLFP² + ε")
print(f"  FLFP coefficient:    {ols_model.params['flfp']:.4f} (p = {ols_model.pvalues['flfp']:.4f})")
print(f"  FLFP² coefficient:   {ols_model.params['flfp_sq']:.6f} (p = {ols_model.pvalues['flfp_sq']:.4f})")
peak_ols = -ols_model.params['flfp'] / (2 * ols_model.params['flfp_sq']) if ols_model.params['flfp_sq'] != 0 else np.nan
print(f"  Implied peak FLFP:   {peak_ols:.1f}%")
print(f"  R²:                  {ols_model.rsquared:.4f}")
print(f"  N:                   {len(y)}")

# ============================================================================
# 4. LINEAR IV: FLFP → Femicide (using Plow as instrument)
# ============================================================================
print("\n" + "=" * 80)
print("[4] LINEAR IV: Instrumenting FLFP with Plow")
print("=" * 80)

# First stage: FLFP ~ Plow + controls
Z = df_analysis[['plow']].values
n = len(df_analysis)

# Control variables
control_vars = []
for v in ['agricultural_suitability', 'tropical_climate', 'large_animals',
          'political_hierarchies', 'economic_complexity']:
    if v in df_analysis.columns and df_analysis[v].notna().sum() > n * 0.7:
        control_vars.append(v)

print(f"Controls: {control_vars}")

if len(control_vars) > 0:
    X_controls = df_analysis[control_vars].fillna(df_analysis[control_vars].mean()).values
    X_first = np.column_stack([Z, X_controls, np.ones(n)])
    X_second_controls = np.column_stack([X_controls, np.ones(n)])
else:
    X_first = np.column_stack([Z, np.ones(n)])
    X_second_controls = np.ones((n, 1))

# First stage
flfp_values = df_analysis['flfp'].values
first_stage = OLS(flfp_values, X_first).fit()

print("\n--- First Stage: FLFP = π₀ + π₁·Plow + π₂·Controls + ν ---")
print(f"  Plow coefficient:   {first_stage.params[0]:.4f} (SE = {first_stage.bse[0]:.4f})")
print(f"  t-statistic:        {first_stage.tvalues[0]:.2f}")
print(f"  p-value:            {first_stage.pvalues[0]:.6f}")
print(f"  R²:                 {first_stage.rsquared:.4f}")

# F-statistic for instrument strength
# Compare full model vs restricted (without plow)
restricted_first = OLS(flfp_values, X_second_controls).fit() if len(control_vars) > 0 else OLS(flfp_values, np.ones(n)).fit()
SSR_full = np.sum(first_stage.resid**2)
SSR_restr = np.sum(restricted_first.resid**2)
k_full = X_first.shape[1]
F_stat_linear = ((SSR_restr - SSR_full) / 1) / (SSR_full / (n - k_full))
print(f"  First-stage F:      {F_stat_linear:.2f}")

if F_stat_linear < 10:
    print("  WARNING: Weak instrument (F < 10)")
else:
    print("  STRONG instrument (F > 10)")

# Second stage
flfp_fitted = first_stage.fittedvalues
if len(control_vars) > 0:
    X_second = np.column_stack([flfp_fitted, X_controls, np.ones(n)])
else:
    X_second = np.column_stack([flfp_fitted, np.ones(n)])

second_stage = OLS(y, X_second).fit()

# Correct 2SLS standard errors
residuals_2sls = y - second_stage.predict(X_second)
sigma2 = np.sum(residuals_2sls**2) / (n - k_full)

# Using original FLFP (not fitted) for SE calculation
if len(control_vars) > 0:
    X_endog = np.column_stack([flfp_values, X_controls, np.ones(n)])
else:
    X_endog = np.column_stack([flfp_values, np.ones(n)])

PZ = X_first @ np.linalg.inv(X_first.T @ X_first) @ X_first.T
XPZX = X_endog.T @ PZ @ X_endog
var_beta = sigma2 * np.linalg.inv(XPZX)
se_2sls = np.sqrt(np.diag(var_beta))

beta_flfp_iv = second_stage.params[0]
se_flfp_iv = se_2sls[0]
t_flfp_iv = beta_flfp_iv / se_flfp_iv
p_flfp_iv = 2 * (1 - stats.t.cdf(abs(t_flfp_iv), n - k_full))

print("\n--- Second Stage: Femicide = β₀ + β₁·FLFP_hat + β₂·Controls + ε ---")
print(f"  FLFP coefficient:   {beta_flfp_iv:.4f} (SE = {se_flfp_iv:.4f})")
print(f"  t-statistic:        {t_flfp_iv:.2f}")
print(f"  p-value:            {p_flfp_iv:.6f}")

# ============================================================================
# 5. CONTROL FUNCTION APPROACH FOR QUADRATIC IV
# ============================================================================
print("\n" + "=" * 80)
print("[5] CONTROL FUNCTION APPROACH: Testing Inverted-U Causally")
print("=" * 80)

print("""
The control function approach for nonlinear IV:
1. First stage: FLFP = π₀ + π₁·Z + π₂·X + ν (where Z = instruments)
2. Get residuals ν̂ (capturing endogeneity)
3. Second stage: Femicide = β₀ + β₁·FLFP + β₂·FLFP² + γ₁·ν̂ + γ₂·ν̂² + δ·X + ε

If γ₁ is significant, FLFP is endogenous.
The β coefficients are consistent estimates of causal effects.
""")

# Using both instruments for better precision
Z_both = df_analysis[['plow_negative_crops', 'plow_positive_crops']].values
if len(control_vars) > 0:
    X_first_both = np.column_stack([Z_both, X_controls, np.ones(n)])
else:
    X_first_both = np.column_stack([Z_both, np.ones(n)])

# First stage with both instruments
first_stage_cf = OLS(flfp_values, X_first_both).fit()
resid_first = first_stage_cf.resid  # ν̂
resid_first_sq = resid_first ** 2   # ν̂²

# First stage F-statistic (for both instruments jointly)
if len(control_vars) > 0:
    restr_cf = OLS(flfp_values, np.column_stack([X_controls, np.ones(n)])).fit()
else:
    restr_cf = OLS(flfp_values, np.ones(n)).fit()
SSR_full_cf = np.sum(first_stage_cf.resid**2)
SSR_restr_cf = np.sum(restr_cf.resid**2)
k_full_cf = X_first_both.shape[1]
F_stat_cf = ((SSR_restr_cf - SSR_full_cf) / 2) / (SSR_full_cf / (n - k_full_cf))

print("--- First Stage Results ---")
print(f"  plow_negative_crops: {first_stage_cf.params[0]:.4f} (p = {first_stage_cf.pvalues[0]:.4f})")
print(f"  plow_positive_crops: {first_stage_cf.params[1]:.4f} (p = {first_stage_cf.pvalues[1]:.4f})")
print(f"  R²:                  {first_stage_cf.rsquared:.4f}")
print(f"  First-stage F:       {F_stat_cf:.2f}")

# Second stage with control function
flfp_sq_values = df_analysis['flfp_sq'].values

# Model: Femicide ~ FLFP + FLFP² + v_hat + v_hat_sq + controls
if len(control_vars) > 0:
    X_cf = np.column_stack([flfp_values, flfp_sq_values, resid_first, X_controls, np.ones(n)])
    col_names_cf = ['flfp', 'flfp_sq', 'v_hat'] + control_vars + ['const']
else:
    X_cf = np.column_stack([flfp_values, flfp_sq_values, resid_first, np.ones(n)])
    col_names_cf = ['flfp', 'flfp_sq', 'v_hat', 'const']

cf_model = OLS(y, X_cf).fit(cov_type='HC3')

print("\n--- Control Function Second Stage ---")
print("Femicide = β₀ + β₁·FLFP + β₂·FLFP² + γ·ν̂ + δ·Controls + ε")
print(f"\n  FLFP coefficient (β₁):     {cf_model.params[0]:.4f} (SE = {cf_model.bse[0]:.4f}, p = {cf_model.pvalues[0]:.4f})")
print(f"  FLFP² coefficient (β₂):    {cf_model.params[1]:.6f} (SE = {cf_model.bse[1]:.6f}, p = {cf_model.pvalues[1]:.4f})")
print(f"  Residual coefficient (γ):  {cf_model.params[2]:.4f} (SE = {cf_model.bse[2]:.4f}, p = {cf_model.pvalues[2]:.4f})")

# Test for inverted-U
if cf_model.params[1] < 0:
    peak_cf = -cf_model.params[0] / (2 * cf_model.params[1])
    print(f"\n  Implied peak FLFP:         {peak_cf:.1f}%")

    # Check if peak is within data range
    flfp_min, flfp_max = df_analysis['flfp'].min(), df_analysis['flfp'].max()
    if flfp_min <= peak_cf <= flfp_max:
        print(f"  Peak is WITHIN data range ({flfp_min:.1f}% - {flfp_max:.1f}%)")
    else:
        print(f"  WARNING: Peak is OUTSIDE data range ({flfp_min:.1f}% - {flfp_max:.1f}%)")
else:
    peak_cf = np.nan
    print("\n  WARNING: FLFP² coefficient is positive - no inverted-U!")

print(f"\n  R²:                        {cf_model.rsquared:.4f}")
print(f"  N:                         {n}")

# Endogeneity test
print("\n--- Endogeneity Test ---")
if cf_model.pvalues[2] < 0.05:
    print(f"  ν̂ coefficient is significant (p = {cf_model.pvalues[2]:.4f})")
    print("  → FLFP IS endogenous, control function correction is needed")
else:
    print(f"  ν̂ coefficient is NOT significant (p = {cf_model.pvalues[2]:.4f})")
    print("  → Cannot reject exogeneity of FLFP, OLS may be consistent")

# ============================================================================
# 6. ALTERNATIVE: TWO-STAGE RESIDUAL INCLUSION (2SRI)
# ============================================================================
print("\n" + "=" * 80)
print("[6] ROBUSTNESS: Extended Control Function with ν̂²")
print("=" * 80)

# Include squared residual for better nonlinear control
if len(control_vars) > 0:
    X_cf2 = np.column_stack([flfp_values, flfp_sq_values, resid_first, resid_first_sq, X_controls, np.ones(n)])
else:
    X_cf2 = np.column_stack([flfp_values, flfp_sq_values, resid_first, resid_first_sq, np.ones(n)])

cf_model2 = OLS(y, X_cf2).fit(cov_type='HC3')

print("Femicide = β₀ + β₁·FLFP + β₂·FLFP² + γ₁·ν̂ + γ₂·ν̂² + δ·Controls + ε")
print(f"\n  FLFP coefficient (β₁):     {cf_model2.params[0]:.4f} (p = {cf_model2.pvalues[0]:.4f})")
print(f"  FLFP² coefficient (β₂):    {cf_model2.params[1]:.6f} (p = {cf_model2.pvalues[1]:.4f})")
print(f"  ν̂ coefficient (γ₁):        {cf_model2.params[2]:.4f} (p = {cf_model2.pvalues[2]:.4f})")
print(f"  ν̂² coefficient (γ₂):       {cf_model2.params[3]:.6f} (p = {cf_model2.pvalues[3]:.4f})")

if cf_model2.params[1] < 0:
    peak_cf2 = -cf_model2.params[0] / (2 * cf_model2.params[1])
    print(f"\n  Implied peak FLFP:         {peak_cf2:.1f}%")
else:
    peak_cf2 = np.nan

# ============================================================================
# 7. BOOTSTRAP STANDARD ERRORS FOR CONTROL FUNCTION
# ============================================================================
print("\n" + "=" * 80)
print("[7] BOOTSTRAP CONFIDENCE INTERVALS")
print("=" * 80)

np.random.seed(42)
n_boot = 1000
boot_beta1 = []
boot_beta2 = []
boot_peaks = []

print(f"Running {n_boot} bootstrap replications...")

for b in range(n_boot):
    idx = np.random.choice(n, size=n, replace=True)

    y_b = y[idx]
    Z_b = Z_both[idx]
    flfp_b = flfp_values[idx]
    flfp_sq_b = flfp_sq_values[idx]

    if len(control_vars) > 0:
        ctrl_b = X_controls[idx]
        X_first_b = np.column_stack([Z_b, ctrl_b, np.ones(n)])
    else:
        X_first_b = np.column_stack([Z_b, np.ones(n)])

    # First stage
    try:
        first_b = OLS(flfp_b, X_first_b).fit()
        resid_b = first_b.resid

        # Second stage
        if len(control_vars) > 0:
            X_cf_b = np.column_stack([flfp_b, flfp_sq_b, resid_b, ctrl_b, np.ones(n)])
        else:
            X_cf_b = np.column_stack([flfp_b, flfp_sq_b, resid_b, np.ones(n)])

        cf_b = OLS(y_b, X_cf_b).fit()
        boot_beta1.append(cf_b.params[0])
        boot_beta2.append(cf_b.params[1])

        if cf_b.params[1] < 0:
            peak_b = -cf_b.params[0] / (2 * cf_b.params[1])
            if 0 < peak_b < 100:  # Reasonable range
                boot_peaks.append(peak_b)
    except:
        continue

boot_beta1 = np.array(boot_beta1)
boot_beta2 = np.array(boot_beta2)
boot_peaks = np.array(boot_peaks)

print(f"\nBootstrap results ({len(boot_beta1)} successful replications):")
print(f"\n  FLFP coefficient (β₁):")
print(f"    Mean:   {np.mean(boot_beta1):.4f}")
print(f"    95% CI: [{np.percentile(boot_beta1, 2.5):.4f}, {np.percentile(boot_beta1, 97.5):.4f}]")

print(f"\n  FLFP² coefficient (β₂):")
print(f"    Mean:   {np.mean(boot_beta2):.6f}")
print(f"    95% CI: [{np.percentile(boot_beta2, 2.5):.6f}, {np.percentile(boot_beta2, 97.5):.6f}]")

if len(boot_peaks) > 100:
    print(f"\n  Peak FLFP:")
    print(f"    Mean:   {np.mean(boot_peaks):.1f}%")
    print(f"    95% CI: [{np.percentile(boot_peaks, 2.5):.1f}%, {np.percentile(boot_peaks, 97.5):.1f}%]")

# Is the inverted-U significant?
pct_negative = 100 * np.mean(boot_beta2 < 0)
print(f"\n  Proportion of bootstrap β₂ < 0: {pct_negative:.1f}%")

# ============================================================================
# 8. OVERIDENTIFICATION TEST (Hansen J)
# ============================================================================
print("\n" + "=" * 80)
print("[8] OVERIDENTIFICATION TEST")
print("=" * 80)

# Get residuals from control function model
cf_resid = y - cf_model.predict(X_cf)

# Regress residuals on all exogenous variables (instruments + controls)
hansen_reg = OLS(cf_resid, X_first_both).fit()
hansen_j = n * hansen_reg.rsquared
df_hansen = 2 - 1  # 2 instruments - 1 endogenous variable
p_hansen = 1 - stats.chi2.cdf(hansen_j, df_hansen)

print(f"Hansen J statistic: {hansen_j:.4f}")
print(f"p-value:           {p_hansen:.4f}")
print(f"Degrees of freedom: {df_hansen}")

if p_hansen > 0.05:
    print("→ Cannot reject null: instruments are valid (exogenous)")
else:
    print("→ REJECT null: potential instrument invalidity")

# ============================================================================
# 9. SAVE ALL RESULTS
# ============================================================================
print("\n" + "=" * 80)
print("[9] SAVING RESULTS")
print("=" * 80)

# Main IV results
iv_results = pd.DataFrame({
    'Analysis': ['OLS Linear', 'OLS Quadratic', 'IV Linear', 'Control Function'],
    'FLFP_coef': [
        ols_model.params['flfp'] - 2*ols_model.params['flfp_sq']*df_analysis['flfp'].mean(),  # Avg marginal effect
        ols_model.params['flfp'],
        beta_flfp_iv,
        cf_model.params[0]
    ],
    'FLFP_sq_coef': [np.nan, ols_model.params['flfp_sq'], np.nan, cf_model.params[1]],
    'FLFP_pvalue': [
        ols_model.pvalues['flfp'],
        ols_model.pvalues['flfp'],
        p_flfp_iv,
        cf_model.pvalues[0]
    ],
    'FLFP_sq_pvalue': [np.nan, ols_model.pvalues['flfp_sq'], np.nan, cf_model.pvalues[1]],
    'Peak_FLFP': [np.nan, peak_ols, np.nan, peak_cf if not np.isnan(peak_cf) else np.nan],
    'First_stage_F': [np.nan, np.nan, F_stat_linear, F_stat_cf],
    'Endogeneity_pvalue': [np.nan, np.nan, np.nan, cf_model.pvalues[2]],
    'Hansen_J_pvalue': [np.nan, np.nan, np.nan, p_hansen],
    'N': [n, n, n, n],
    'R_squared': [ols_model.rsquared, ols_model.rsquared, second_stage.rsquared, cf_model.rsquared]
})
iv_results.to_csv('output/results/IV_FLFP_Results.csv', index=False)
print("Saved: IV_FLFP_Results.csv")

# Bootstrap results
boot_results = pd.DataFrame({
    'Parameter': ['FLFP (β₁)', 'FLFP² (β₂)', 'Peak FLFP'],
    'Point_Estimate': [cf_model.params[0], cf_model.params[1], peak_cf],
    'Boot_Mean': [np.mean(boot_beta1), np.mean(boot_beta2), np.mean(boot_peaks) if len(boot_peaks) > 100 else np.nan],
    'Boot_CI_Lower': [np.percentile(boot_beta1, 2.5), np.percentile(boot_beta2, 2.5),
                       np.percentile(boot_peaks, 2.5) if len(boot_peaks) > 100 else np.nan],
    'Boot_CI_Upper': [np.percentile(boot_beta1, 97.5), np.percentile(boot_beta2, 97.5),
                       np.percentile(boot_peaks, 97.5) if len(boot_peaks) > 100 else np.nan],
    'Pct_Expected_Sign': [100*np.mean(boot_beta1 > 0), pct_negative, np.nan]
})
boot_results.to_csv('output/results/IV_Bootstrap_Results.csv', index=False)
print("Saved: IV_Bootstrap_Results.csv")

# Comparison table: OLS vs IV
comparison = pd.DataFrame({
    'Method': ['OLS (naive)', 'Control Function (IV)'],
    'FLFP_coef': [ols_model.params['flfp'], cf_model.params[0]],
    'FLFP_sq_coef': [ols_model.params['flfp_sq'], cf_model.params[1]],
    'Peak_FLFP': [peak_ols, peak_cf],
    'FLFP_sq_significant': [ols_model.pvalues['flfp_sq'] < 0.05, cf_model.pvalues[1] < 0.05],
    'Interpretation': [
        'Potentially biased (endogeneity)',
        'Causal estimate (corrected for endogeneity)'
    ]
})
comparison.to_csv('output/results/OLS_vs_IV_Comparison.csv', index=False)
print("Saved: OLS_vs_IV_Comparison.csv")

# ============================================================================
# 10. GENERATE FIGURES
# ============================================================================
print("\n" + "=" * 80)
print("[10] GENERATING FIGURES")
print("=" * 80)

# Figure 1: OLS vs Control Function Comparison
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

flfp_range = np.linspace(df_analysis['flfp'].min(), df_analysis['flfp'].max(), 100)

# Panel A: OLS
ax = axes[0]
ax.scatter(df_analysis['flfp'], df_analysis['fem_rate_tot'], alpha=0.5, s=40, c='gray')
fitted_ols = (ols_model.params['const'] +
              ols_model.params['flfp'] * flfp_range +
              ols_model.params['flfp_sq'] * flfp_range**2)
ax.plot(flfp_range, fitted_ols, 'b-', linewidth=2.5, label='OLS fit')
if not np.isnan(peak_ols):
    ax.axvline(peak_ols, color='blue', linestyle='--', alpha=0.7, label=f'Peak: {peak_ols:.1f}%')
ax.set_xlabel('FLFP (%)', fontsize=12)
ax.set_ylabel('Femicide Rate (per 100,000)', fontsize=12)
ax.set_title(f'(A) OLS Estimate (Potentially Biased)\nβ₂ = {ols_model.params["flfp_sq"]:.5f}, p = {ols_model.pvalues["flfp_sq"]:.3f}', fontsize=11)
ax.legend(loc='upper right')
ax.grid(True, alpha=0.3)

# Panel B: Control Function
ax = axes[1]
ax.scatter(df_analysis['flfp'], df_analysis['fem_rate_tot'], alpha=0.5, s=40, c='gray')
# For CF, we need to predict at mean residual (=0)
if len(control_vars) > 0:
    ctrl_means = X_controls.mean(axis=0)
    fitted_cf = (cf_model.params[-1] +  # constant
                 cf_model.params[0] * flfp_range +
                 cf_model.params[1] * flfp_range**2 +
                 cf_model.params[2] * 0 +  # v_hat = 0 (exogenous case)
                 np.sum(cf_model.params[3:-1] * ctrl_means))
else:
    fitted_cf = (cf_model.params[-1] +
                 cf_model.params[0] * flfp_range +
                 cf_model.params[1] * flfp_range**2 +
                 cf_model.params[2] * 0)

ax.plot(flfp_range, fitted_cf, 'r-', linewidth=2.5, label='Control Function fit')
if not np.isnan(peak_cf):
    ax.axvline(peak_cf, color='red', linestyle='--', alpha=0.7, label=f'Peak: {peak_cf:.1f}%')
ax.set_xlabel('FLFP (%)', fontsize=12)
ax.set_ylabel('Femicide Rate (per 100,000)', fontsize=12)
ax.set_title(f'(B) Control Function (Causal Estimate)\nβ₂ = {cf_model.params[1]:.5f}, p = {cf_model.pvalues[1]:.3f}', fontsize=11)
ax.legend(loc='upper right')
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('output/figures/Figure_OLS_vs_ControlFunction.png', dpi=300, bbox_inches='tight')
plt.close()
print("Saved: Figure_OLS_vs_ControlFunction.png")

# Figure 2: Bootstrap distribution
fig, axes = plt.subplots(1, 3, figsize=(15, 5))

ax = axes[0]
ax.hist(boot_beta1, bins=50, density=True, alpha=0.7, color='steelblue')
ax.axvline(cf_model.params[0], color='red', linewidth=2, label=f'Point estimate: {cf_model.params[0]:.3f}')
ax.axvline(0, color='black', linestyle='--', linewidth=1)
ax.set_xlabel('FLFP coefficient (β₁)', fontsize=11)
ax.set_ylabel('Density', fontsize=11)
ax.set_title('Bootstrap Distribution: β₁', fontsize=12)
ax.legend()

ax = axes[1]
ax.hist(boot_beta2, bins=50, density=True, alpha=0.7, color='steelblue')
ax.axvline(cf_model.params[1], color='red', linewidth=2, label=f'Point estimate: {cf_model.params[1]:.5f}')
ax.axvline(0, color='black', linestyle='--', linewidth=1)
ax.set_xlabel('FLFP² coefficient (β₂)', fontsize=11)
ax.set_ylabel('Density', fontsize=11)
ax.set_title(f'Bootstrap Distribution: β₂\n({pct_negative:.0f}% < 0)', fontsize=12)
ax.legend()

if len(boot_peaks) > 100:
    ax = axes[2]
    ax.hist(boot_peaks, bins=50, density=True, alpha=0.7, color='steelblue')
    ax.axvline(peak_cf, color='red', linewidth=2, label=f'Point estimate: {peak_cf:.1f}%')
    ax.set_xlabel('Peak FLFP (%)', fontsize=11)
    ax.set_ylabel('Density', fontsize=11)
    ax.set_title('Bootstrap Distribution: Peak', fontsize=12)
    ax.legend()
else:
    axes[2].text(0.5, 0.5, 'Insufficient valid\nbootstrap peaks', ha='center', va='center', fontsize=12)
    axes[2].set_title('Peak FLFP', fontsize=12)

plt.tight_layout()
plt.savefig('output/figures/Figure_Bootstrap_Distributions.png', dpi=300, bbox_inches='tight')
plt.close()
print("Saved: Figure_Bootstrap_Distributions.png")

# Figure 3: First Stage Visualization
fig, ax = plt.subplots(figsize=(10, 7))

# Partial residual plot (FLFP vs Plow, controlling for other variables)
if len(control_vars) > 0:
    # Residualize FLFP and Plow
    flfp_resid = OLS(flfp_values, np.column_stack([X_controls, np.ones(n)])).fit().resid
    plow_resid = OLS(df_analysis['plow'].values, np.column_stack([X_controls, np.ones(n)])).fit().resid
else:
    flfp_resid = flfp_values - flfp_values.mean()
    plow_resid = df_analysis['plow'].values - df_analysis['plow'].mean()

ax.scatter(plow_resid, flfp_resid, alpha=0.6, s=50)

# Regression line
slope, intercept = np.polyfit(plow_resid, flfp_resid, 1)
x_line = np.linspace(plow_resid.min(), plow_resid.max(), 100)
ax.plot(x_line, slope * x_line + intercept, 'r-', linewidth=2,
        label=f'Slope = {first_stage.params[0]:.2f}, F = {F_stat_linear:.1f}')

ax.set_xlabel('Plow (residualized)', fontsize=12)
ax.set_ylabel('FLFP (residualized)', fontsize=12)
ax.set_title('First Stage: Plow → FLFP\n(Partial Residual Plot)', fontsize=14)
ax.legend()
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('output/figures/Figure_First_Stage.png', dpi=300, bbox_inches='tight')
plt.close()
print("Saved: Figure_First_Stage.png")

# ============================================================================
# 11. FINAL SUMMARY
# ============================================================================
print("\n" + "=" * 80)
print("FINAL SUMMARY: CORRECTED IV ANALYSIS")
print("=" * 80)

print("""
METHODOLOGY:
- Used Control Function approach to instrument FLFP with historical plow agriculture
- This is the standard approach for nonlinear IV (Wooldridge 2015, Ch. 21)
- Allows testing the inverted-U relationship causally

KEY RESULTS:
""")

print(f"First Stage (Plow → FLFP):")
print(f"  F-statistic: {F_stat_cf:.2f} {'(STRONG)' if F_stat_cf > 10 else '(WEAK)'}")

print(f"\nEndogeneity Test:")
print(f"  ν̂ coefficient p-value: {cf_model.pvalues[2]:.4f}")
print(f"  {'FLFP IS endogenous - IV correction needed' if cf_model.pvalues[2] < 0.05 else 'Cannot reject exogeneity - OLS may be consistent'}")

print(f"\nInverted-U Test (Control Function):")
print(f"  FLFP coefficient:  {cf_model.params[0]:.4f} (p = {cf_model.pvalues[0]:.4f})")
print(f"  FLFP² coefficient: {cf_model.params[1]:.6f} (p = {cf_model.pvalues[1]:.4f})")
if not np.isnan(peak_cf):
    print(f"  Peak FLFP:         {peak_cf:.1f}%")
    print(f"  Bootstrap 95% CI:  [{np.percentile(boot_peaks, 2.5):.1f}%, {np.percentile(boot_peaks, 97.5):.1f}%]" if len(boot_peaks) > 100 else "  (insufficient bootstrap samples)")

print(f"\nComparison OLS vs IV:")
print(f"  OLS FLFP²:  {ols_model.params['flfp_sq']:.6f} (p = {ols_model.pvalues['flfp_sq']:.4f})")
print(f"  IV FLFP²:   {cf_model.params[1]:.6f} (p = {cf_model.pvalues[1]:.4f})")

print(f"\nOveridentification Test:")
print(f"  Hansen J p-value: {p_hansen:.4f}")
print(f"  {'Instruments appear valid' if p_hansen > 0.05 else 'WARNING: Potential instrument invalidity'}")

print("\n" + "=" * 80)
print("OUTPUT FILES:")
print("  - IV_FLFP_Results.csv (main results)")
print("  - IV_Bootstrap_Results.csv (confidence intervals)")
print("  - OLS_vs_IV_Comparison.csv (method comparison)")
print("  - Figure_OLS_vs_ControlFunction.png")
print("  - Figure_Bootstrap_Distributions.png")
print("  - Figure_First_Stage.png")
print("=" * 80)
