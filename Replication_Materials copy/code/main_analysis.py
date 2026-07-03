"""
MAIN ANALYSIS: FLFP and Femicide (Correct AGN Methodology)
==========================================================

Following Alesina, Giuliano & Nunn (2013) exactly:
- Instruments Z = soil propensity (plow_negative_crops, plow_positive_crops)
- These instrument the BINARY PLOW variable (not FLFP directly)

METHODOLOGY 1: Direct Effect of Plow on Femicide
    First stage:  Plow = f(Z)  → get Plow_hat
    Second stage: Femicide = f(Plow_hat)

METHODOLOGY 2: Effect Through FLFP (Fitted Values)
    First stage:  Plow = f(Z)  → get Plow_hat
    Second stage: FLFP = f(Plow_hat)  → get FLFP_hat
    Third stage:  Femicide = f(FLFP_hat)
"""

import pandas as pd
import numpy as np
from scipy import stats
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
import warnings
warnings.filterwarnings('ignore')

import os
os.chdir("/Users/Alessandro/Desktop/ESS/2nd semester/crime group project/Replication_Materials copy")

print("=" * 80)
print("FLFP AND FEMICIDE: CORRECT AGN METHODOLOGY")
print("=" * 80)

# ============================================================================
# 1. LOAD AND PREPARE DATA
# ============================================================================
print("\n" + "=" * 80)
print("[1] DATA PREPARATION")
print("=" * 80)

df = pd.read_excel('data/analysis/df_nat_merged.xlsx')
print(f"Loaded: {len(df)} countries")

# Convert to numeric
numeric_cols = ['fem_rate_tot', 'flfp2000', 'plow', 'plow_positive_crops',
                'plow_negative_crops', 'agricultural_suitability', 'tropical_climate',
                'large_animals', 'political_hierarchies', 'economic_complexity']
for col in numeric_cols:
    if col in df.columns:
        df[col] = pd.to_numeric(df[col], errors='coerce')

# Analysis sample
required = ['fem_rate_tot', 'flfp2000', 'plow', 'plow_positive_crops', 'plow_negative_crops']
df_analysis = df.dropna(subset=required).copy()
n = len(df_analysis)
print(f"Analysis sample: N = {n}")

# Variables
y = df_analysis['fem_rate_tot'].values
flfp = df_analysis['flfp2000'].values
plow = df_analysis['plow'].values  # Binary 0/1
Z = df_analysis[['plow_positive_crops', 'plow_negative_crops']].values

# Controls
ctrl_vars = ['agricultural_suitability', 'tropical_climate', 'large_animals',
             'political_hierarchies', 'economic_complexity']
X_ctrl = df_analysis[ctrl_vars].fillna(df_analysis[ctrl_vars].mean()).values

print(f"\nPlow variable: min={plow.min():.2f}, max={plow.max():.2f}, mean={plow.mean():.2f}")

# ============================================================================
# 2. FIRST STAGE: Z → Plow (Common to Both Methodologies)
# ============================================================================
print("\n" + "=" * 80)
print("[2] FIRST STAGE: Soil Propensity (Z) → Plow")
print("    This is the AGN first stage")
print("=" * 80)

X_first = np.column_stack([Z, X_ctrl, np.ones(n)])
first_stage_plow = OLS(plow, X_first).fit()

# F-statistic for instruments
X_restr = np.column_stack([X_ctrl, np.ones(n)])
restr = OLS(plow, X_restr).fit()
SSR_full = np.sum(first_stage_plow.resid**2)
SSR_restr = np.sum(restr.resid**2)
k_full = X_first.shape[1]
F_stat_plow = ((SSR_restr - SSR_full) / 2) / (SSR_full / (n - k_full))

print(f"\nplow_positive_crops: {first_stage_plow.params[0]:.4f} (p = {first_stage_plow.pvalues[0]:.6f})")
print(f"plow_negative_crops: {first_stage_plow.params[1]:.4f} (p = {first_stage_plow.pvalues[1]:.6f})")
print(f"R² = {first_stage_plow.rsquared:.3f}")
print(f"F-statistic = {F_stat_plow:.2f}")

if F_stat_plow >= 10:
    print("→ STRONG instruments")
else:
    print("→ Check instrument strength")

# Get Plow_hat (fitted values)
plow_hat = first_stage_plow.fittedvalues
print(f"\nPlow_hat: min={plow_hat.min():.2f}, max={plow_hat.max():.2f}, mean={plow_hat.mean():.2f}")

# ============================================================================
# 3. METHODOLOGY 1: Plow_hat → Femicide (Direct Effect)
# ============================================================================
print("\n" + "=" * 80)
print("[3] METHODOLOGY 1: Plow_hat → Femicide")
print("    Question: Does historical plow agriculture affect femicide?")
print("=" * 80)

# Second stage: Femicide = f(Plow_hat)
X_m1 = np.column_stack([plow_hat, X_ctrl, np.ones(n)])
model_m1 = OLS(y, X_m1).fit()

# Correct 2SLS standard errors
resid_m1 = y - model_m1.predict(X_m1)
sigma2_m1 = np.sum(resid_m1**2) / (n - k_full)

X_endog_m1 = np.column_stack([plow, X_ctrl, np.ones(n)])
PZ = X_first @ np.linalg.inv(X_first.T @ X_first) @ X_first.T
XPZX_m1 = X_endog_m1.T @ PZ @ X_endog_m1
var_beta_m1 = sigma2_m1 * np.linalg.inv(XPZX_m1)
se_m1 = np.sqrt(np.diag(var_beta_m1))

beta_m1 = model_m1.params[0]
se_beta_m1 = se_m1[0]
t_m1 = beta_m1 / se_beta_m1
p_m1 = 2 * (1 - stats.t.cdf(abs(t_m1), n - k_full))

print(f"\nPlow_hat coefficient: {beta_m1:.4f}")
print(f"Standard error:       {se_beta_m1:.4f}")
print(f"t-statistic:          {t_m1:.2f}")
print(f"p-value:              {p_m1:.6f}")

# OLS comparison
ols_m1 = OLS(y, X_endog_m1).fit(cov_type='HC3')
print(f"\nComparison - OLS Plow coefficient: {ols_m1.params[0]:.4f} (p = {ols_m1.pvalues[0]:.4f})")

# Hansen J test
hansen_m1 = OLS(resid_m1, X_first).fit()
J_m1 = n * hansen_m1.rsquared
p_J_m1 = 1 - stats.chi2.cdf(J_m1, 1)
print(f"\nHansen J: {J_m1:.3f} (p = {p_J_m1:.4f})")

print(f"\nInterpretation:")
if beta_m1 < 0:
    print(f"  Historical plow societies have LOWER femicide by {abs(beta_m1):.2f} per 100,000")
else:
    print(f"  Historical plow societies have HIGHER femicide by {beta_m1:.2f} per 100,000")

# ============================================================================
# 4. METHODOLOGY 2: Standard 2SLS - Z → FLFP → Femicide
# ============================================================================
print("\n" + "=" * 80)
print("[4] METHODOLOGY 2: Standard 2SLS (Z → FLFP → Femicide)")
print("    Direct IV: Use soil instruments Z to predict FLFP, then FLFP_hat → Femicide")
print("=" * 80)

# STANDARD 2SLS APPROACH:
# First stage: FLFP = Z + Controls → get FLFP_hat
# Second stage: Femicide = FLFP_hat + Controls

print("\n--- First Stage: Z → FLFP (with controls) ---")
X_flfp_first = np.column_stack([Z, X_ctrl, np.ones(n)])  # Z + Controls
model_flfp_first = OLS(flfp, X_flfp_first).fit()

# F-statistic for instruments on FLFP
X_flfp_restr = np.column_stack([X_ctrl, np.ones(n)])
flfp_restr = OLS(flfp, X_flfp_restr).fit()
SSR_flfp_full = np.sum(model_flfp_first.resid**2)
SSR_flfp_restr = np.sum(flfp_restr.resid**2)
k_flfp = X_flfp_first.shape[1]
F_stat_flfp = ((SSR_flfp_restr - SSR_flfp_full) / 2) / (SSR_flfp_full / (n - k_flfp))

print(f"plow_positive_crops on FLFP: {model_flfp_first.params[0]:.4f} (p = {model_flfp_first.pvalues[0]:.6f})")
print(f"plow_negative_crops on FLFP: {model_flfp_first.params[1]:.4f} (p = {model_flfp_first.pvalues[1]:.6f})")
print(f"R² = {model_flfp_first.rsquared:.3f}")
print(f"F-statistic (Z → FLFP) = {F_stat_flfp:.2f}")

# Get FLFP_hat (full fitted values from first stage)
flfp_hat = model_flfp_first.fittedvalues
print(f"FLFP_hat: min={flfp_hat.min():.1f}, max={flfp_hat.max():.1f}, mean={flfp_hat.mean():.1f}")

# Step 2: Femicide = f(FLFP_hat)
print("\n--- Step 2: FLFP_hat → Femicide ---")
X_m2 = np.column_stack([flfp_hat, X_ctrl, np.ones(n)])
model_m2 = OLS(y, X_m2).fit()

# For correct 2SLS SEs, we use bootstrap
print("\nBootstrapping for correct standard errors (1000 reps)...")
np.random.seed(42)
n_boot = 1000
boot_beta_m2 = []

for b in range(n_boot):
    idx = np.random.choice(n, size=n, replace=True)
    y_b, flfp_b = y[idx], flfp[idx]
    Z_b, ctrl_b = Z[idx], X_ctrl[idx]

    try:
        # First stage: Z → FLFP (with controls)
        X1_b = np.column_stack([Z_b, ctrl_b, np.ones(n)])
        fs1 = OLS(flfp_b, X1_b).fit()
        flfp_hat_b = fs1.fittedvalues

        # Second stage: FLFP_hat → Femicide (with controls)
        X2_b = np.column_stack([flfp_hat_b, ctrl_b, np.ones(n)])
        m2 = OLS(y_b, X2_b).fit()
        boot_beta_m2.append(m2.params[0])
    except:
        continue

boot_beta_m2 = np.array(boot_beta_m2)
se_m2 = np.std(boot_beta_m2)
beta_m2 = model_m2.params[0]
t_m2 = beta_m2 / se_m2
p_m2 = 2 * (1 - stats.t.cdf(abs(t_m2), n - k_full))

print(f"\nFLFP_hat coefficient: {beta_m2:.4f}")
print(f"Bootstrap SE:         {se_m2:.4f}")
print(f"t-statistic:          {t_m2:.2f}")
print(f"p-value:              {p_m2:.6f}")
print(f"95% CI: [{np.percentile(boot_beta_m2, 2.5):.4f}, {np.percentile(boot_beta_m2, 97.5):.4f}]")

# OLS comparison
X_ols_flfp = np.column_stack([flfp, X_ctrl, np.ones(n)])
ols_flfp = OLS(y, X_ols_flfp).fit(cov_type='HC3')
print(f"\nComparison - OLS FLFP coefficient: {ols_flfp.params[0]:.4f} (p = {ols_flfp.pvalues[0]:.4f})")

print(f"\nInterpretation:")
if beta_m2 > 0:
    print(f"  Each 1% increase in FLFP (predicted by plow) increases femicide by {beta_m2:.3f}")
else:
    print(f"  Each 1% increase in FLFP (predicted by plow) decreases femicide by {abs(beta_m2):.3f}")

# ============================================================================
# 5. METHODOLOGY 2 EXTENDED: Quadratic with Control Function
# ============================================================================
print("\n" + "=" * 80)
print("[5] METHODOLOGY 2 EXTENDED: Quadratic (Control Function)")
print("    Testing for inverted-U relationship")
print("=" * 80)

# For quadratic, we use control function approach
# First stage: FLFP = f(Plow_hat) → get residual
resid_flfp = flfp - flfp_hat
flfp_sq = flfp ** 2

# Second stage: Femicide = f(FLFP, FLFP², residual)
X_cf = np.column_stack([flfp, flfp_sq, resid_flfp, X_ctrl, np.ones(n)])
model_cf = OLS(y, X_cf).fit(cov_type='HC3')

beta1_cf = model_cf.params[0]
beta2_cf = model_cf.params[1]
gamma_cf = model_cf.params[2]

print(f"\nFLFP (β₁):      {beta1_cf:.4f} (p = {model_cf.pvalues[0]:.4f})")
print(f"FLFP² (β₂):     {beta2_cf:.6f} (p = {model_cf.pvalues[1]:.4f})")
print(f"Residual (γ):   {gamma_cf:.4f} (p = {model_cf.pvalues[2]:.4f})")

if beta2_cf < 0:
    peak_cf = -beta1_cf / (2 * beta2_cf)
    print(f"Implied Peak:   {peak_cf:.1f}%")
else:
    peak_cf = np.nan

print(f"\nEndogeneity test: γ p-value = {model_cf.pvalues[2]:.4f}")
if model_cf.pvalues[2] < 0.05:
    print("→ FLFP IS endogenous, control function correction needed")

# ============================================================================
# 6. SUMMARY TABLE
# ============================================================================
print("\n" + "=" * 80)
print("[6] SUMMARY OF ALL RESULTS")
print("=" * 80)

print("""
╔══════════════════════════════════════════════════════════════════════════════╗
║                              MAIN RESULTS                                     ║
╠══════════════════════════════════════════════════════════════════════════════╣
║ FIRST STAGE: Z (soil propensity) → Plow                                       ║
║   F-statistic = {:.2f}   (Instruments are {})                         ║
║   Hansen J p-value = {:.3f}                                                   ║
╠══════════════════════════════════════════════════════════════════════════════╣
║ METHODOLOGY 1: Plow_hat → Femicide                                            ║
║   Plow_hat coefficient: {:.4f} (p = {:.6f})                                  ║
║   Interpretation: Plow societies have {} femicide                    ║
╠══════════════════════════════════════════════════════════════════════════════╣
║ METHODOLOGY 2: Standard 2SLS (Z → FLFP → Femicide)                            ║
║   First stage F (Z → FLFP): {:.2f}                                           ║
║   FLFP_hat coefficient: {:.4f} (p = {:.6f})                                  ║
║   Interpretation: Each 1% FLFP increase → {:.3f} femicide change             ║
╠══════════════════════════════════════════════════════════════════════════════╣
║ METHODOLOGY 2 EXTENDED: Quadratic (Control Function)                          ║
║   FLFP² coefficient: {:.6f} (p = {:.4f})                                     ║
║   Implied peak: {:.1f}%                                                       ║
╚══════════════════════════════════════════════════════════════════════════════╝
""".format(
    F_stat_plow, "STRONG" if F_stat_plow >= 10 else "moderate",
    p_J_m1,
    beta_m1, p_m1,
    "LOWER" if beta_m1 < 0 else "HIGHER",
    F_stat_flfp,
    beta_m2, p_m2,
    beta_m2,
    beta2_cf, model_cf.pvalues[1],
    peak_cf if not np.isnan(peak_cf) else 0
))

# ============================================================================
# 7. SAVE RESULTS
# ============================================================================
print("\n" + "=" * 80)
print("[7] SAVING RESULTS")
print("=" * 80)

results = pd.DataFrame({
    'Methodology': [
        'M1: Plow_hat → Femicide',
        'M2: FLFP_hat → Femicide (linear)',
        'M2: Control Function (quadratic)'
    ],
    'Key_Variable': ['Plow_hat', 'FLFP_hat', 'FLFP²'],
    'Coefficient': [beta_m1, beta_m2, beta2_cf],
    'SE': [se_beta_m1, se_m2, model_cf.bse[1]],
    'p_value': [p_m1, p_m2, model_cf.pvalues[1]],
    'First_Stage_F': [F_stat_plow, F_stat_flfp, F_stat_flfp],
    'Hansen_J_pvalue': [p_J_m1, np.nan, np.nan],
    'N': [n, n, n]
})
results.to_csv('output/results/Main_Results_All_Methods.csv', index=False)
print("Saved: Main_Results_All_Methods.csv")

# ============================================================================
# 8. GENERATE FIGURES
# ============================================================================
print("\n" + "=" * 80)
print("[8] GENERATING FIGURES")
print("=" * 80)

fig, axes = plt.subplots(2, 2, figsize=(14, 12))

# Panel A: First Stage (Z → Plow)
ax = axes[0, 0]
# Partial residual plot
plow_resid = OLS(plow, np.column_stack([X_ctrl, np.ones(n)])).fit().resid
z_resid = OLS(Z[:, 0], np.column_stack([X_ctrl, np.ones(n)])).fit().resid
ax.scatter(z_resid, plow_resid, alpha=0.6, s=50)
slope = np.polyfit(z_resid, plow_resid, 1)[0]
x_line = np.linspace(z_resid.min(), z_resid.max(), 100)
ax.plot(x_line, slope * x_line, 'r-', lw=2)
ax.set_xlabel('Plow Positive Crops (residualized)', fontsize=11)
ax.set_ylabel('Plow (residualized)', fontsize=11)
ax.set_title(f'(A) First Stage: Z → Plow\nF = {F_stat_plow:.1f}', fontsize=12)
ax.grid(True, alpha=0.3)

# Panel B: Methodology 1 (Plow_hat → Femicide)
ax = axes[0, 1]
ax.scatter(plow_hat, y, alpha=0.6, s=50, c='gray')
# Fitted line
x_range = np.linspace(plow_hat.min(), plow_hat.max(), 100)
y_fit = model_m1.params[-1] + model_m1.params[0] * x_range + np.sum(model_m1.params[1:-1] * X_ctrl.mean(axis=0))
ax.plot(x_range, y_fit, 'b-', lw=2.5, label=f'β = {beta_m1:.2f}')
ax.set_xlabel('Plow_hat (fitted from Z)', fontsize=11)
ax.set_ylabel('Femicide Rate', fontsize=11)
ax.set_title(f'(B) Methodology 1: Plow_hat → Femicide\np = {p_m1:.4f}', fontsize=12)
ax.legend()
ax.grid(True, alpha=0.3)

# Panel C: Z → FLFP (first stage for M2)
ax = axes[1, 0]
ax.scatter(Z[:, 0], flfp, alpha=0.6, s=50, c='gray')
slope_z_flfp = np.polyfit(Z[:, 0], flfp, 1)[0]
x_z = np.linspace(Z[:, 0].min(), Z[:, 0].max(), 100)
ax.plot(x_z, np.polyval(np.polyfit(Z[:, 0], flfp, 1), x_z), 'g-', lw=2.5, label=f'β = {model_flfp_first.params[0]:.1f}')
ax.set_xlabel('Plow Positive Crops (Z)', fontsize=11)
ax.set_ylabel('FLFP (%)', fontsize=11)
ax.set_title(f'(C) Z → FLFP (First Stage M2)\nF = {F_stat_flfp:.1f}', fontsize=12)
ax.legend()
ax.grid(True, alpha=0.3)

# Panel D: Methodology 2 (FLFP_hat → Femicide)
ax = axes[1, 1]
ax.scatter(flfp_hat, y, alpha=0.6, s=50, c='gray')
flfp_range = np.linspace(flfp_hat.min(), flfp_hat.max(), 100)
y_fit = model_m2.params[-1] + model_m2.params[0] * flfp_range + np.sum(model_m2.params[1:-1] * X_ctrl.mean(axis=0))
ax.plot(flfp_range, y_fit, 'r-', lw=2.5, label=f'β = {beta_m2:.3f}')
ax.set_xlabel('FLFP_hat (fitted from Plow_hat)', fontsize=11)
ax.set_ylabel('Femicide Rate', fontsize=11)
ax.set_title(f'(D) Methodology 2: FLFP_hat → Femicide\np = {p_m2:.4f}', fontsize=12)
ax.legend()
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('output/figures/Figure_All_Methodologies.png', dpi=300, bbox_inches='tight')
plt.close()
print("Saved: Figure_All_Methodologies.png")

# Figure 2: Quadratic relationship
fig, ax = plt.subplots(figsize=(10, 7))
ax.scatter(flfp, y, alpha=0.5, s=50, c='gray', label='Data')

flfp_range = np.linspace(flfp.min(), flfp.max(), 100)
# Fitted curve at mean residual = 0
fitted_cf = (model_cf.params[-1] + model_cf.params[0]*flfp_range +
             model_cf.params[1]*flfp_range**2 + model_cf.params[2]*0 +
             np.sum(model_cf.params[3:-1] * X_ctrl.mean(axis=0)))
ax.plot(flfp_range, fitted_cf, 'r-', lw=2.5, label='Control Function fit')

if not np.isnan(peak_cf) and flfp.min() < peak_cf < 150:
    ax.axvline(peak_cf, color='red', ls='--', alpha=0.7, label=f'Peak: {peak_cf:.0f}%')

ax.set_xlabel('FLFP (%)', fontsize=12)
ax.set_ylabel('Femicide Rate (per 100,000)', fontsize=12)
ax.set_title(f'Methodology 2 Extended: Quadratic (Control Function)\nβ₂ = {beta2_cf:.5f}, p = {model_cf.pvalues[1]:.3f}', fontsize=12)
ax.legend()
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('output/figures/Figure_Quadratic_CF.png', dpi=300, bbox_inches='tight')
plt.close()
print("Saved: Figure_Quadratic_CF.png")

print("\n" + "=" * 80)
print("ANALYSIS COMPLETE")
print("=" * 80)
print("\nOutput files:")
print("  - output/results/Main_Results_All_Methods.csv")
print("  - output/figures/Figure_All_Methodologies.png")
print("  - output/figures/Figure_Quadratic_CF.png")
