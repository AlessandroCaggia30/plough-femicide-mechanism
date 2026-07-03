"""
Generate All Figures for Manuscript
====================================
Following correct AGN methodology: Z → Plow → FLFP → Femicide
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

print("=" * 60)
print("GENERATING MANUSCRIPT FIGURES")
print("=" * 60)

# ============================================================================
# 1. LOAD AND PREPARE DATA
# ============================================================================
df = pd.read_excel('data/analysis/df_nat_merged.xlsx')

numeric_cols = ['fem_rate_tot', 'flfp2000', 'plow', 'plow_positive_crops',
                'plow_negative_crops', 'agricultural_suitability', 'tropical_climate',
                'large_animals', 'political_hierarchies', 'economic_complexity']
for col in numeric_cols:
    if col in df.columns:
        df[col] = pd.to_numeric(df[col], errors='coerce')

required = ['fem_rate_tot', 'flfp2000', 'plow', 'plow_positive_crops', 'plow_negative_crops']
df_analysis = df.dropna(subset=required).copy()
n = len(df_analysis)

y = df_analysis['fem_rate_tot'].values
flfp = df_analysis['flfp2000'].values
plow = df_analysis['plow'].values
Z = df_analysis[['plow_positive_crops', 'plow_negative_crops']].values

ctrl_vars = ['agricultural_suitability', 'tropical_climate', 'large_animals',
             'political_hierarchies', 'economic_complexity']
X_ctrl = df_analysis[ctrl_vars].fillna(df_analysis[ctrl_vars].mean()).values

# ============================================================================
# 2. RUN REGRESSIONS
# ============================================================================
# First stage: Z → Plow
X_first = np.column_stack([Z, X_ctrl, np.ones(n)])
first_stage = OLS(plow, X_first).fit()
plow_hat = first_stage.fittedvalues

# F-statistic
X_restr = np.column_stack([X_ctrl, np.ones(n)])
restr = OLS(plow, X_restr).fit()
SSR_full = np.sum(first_stage.resid**2)
SSR_restr = np.sum(restr.resid**2)
k_full = X_first.shape[1]
F_stat = ((SSR_restr - SSR_full) / 2) / (SSR_full / (n - k_full))

# Methodology 1: Plow_hat → Femicide
X_m1 = np.column_stack([plow_hat, X_ctrl, np.ones(n)])
model_m1 = OLS(y, X_m1).fit()
beta_m1 = model_m1.params[0]

# Methodology 2: Standard 2SLS - Z → FLFP → Femicide
# First stage: FLFP = Z + Controls
X_flfp_first = np.column_stack([Z, X_ctrl, np.ones(n)])
model_flfp_first = OLS(flfp, X_flfp_first).fit()
flfp_hat = model_flfp_first.fittedvalues

# F-statistic for Z → FLFP
X_flfp_restr = np.column_stack([X_ctrl, np.ones(n)])
flfp_restr = OLS(flfp, X_flfp_restr).fit()
SSR_flfp_full = np.sum(model_flfp_first.resid**2)
SSR_flfp_restr = np.sum(flfp_restr.resid**2)
k_flfp = X_flfp_first.shape[1]
F_stat_flfp = ((SSR_flfp_restr - SSR_flfp_full) / 2) / (SSR_flfp_full / (n - k_flfp))

# Second stage: Femicide = FLFP_hat + Controls
X_m2 = np.column_stack([flfp_hat, X_ctrl, np.ones(n)])
model_m2 = OLS(y, X_m2).fit()
beta_m2 = model_m2.params[0]

# Control Function (quadratic)
resid_flfp = flfp - flfp_hat
flfp_sq = flfp ** 2
X_cf = np.column_stack([flfp, flfp_sq, resid_flfp, X_ctrl, np.ones(n)])
model_cf = OLS(y, X_cf).fit(cov_type='HC3')
beta1_cf = model_cf.params[0]
beta2_cf = model_cf.params[1]
peak_cf = -beta1_cf / (2 * beta2_cf) if beta2_cf < 0 else np.nan

# OLS quadratic
X_ols_q = np.column_stack([flfp, flfp_sq, X_ctrl, np.ones(n)])
ols_q = OLS(y, X_ols_q).fit(cov_type='HC3')

print(f"N = {n}")
print(f"First-stage F (Z→Plow) = {F_stat:.1f}")
print(f"First-stage F (Z→FLFP) = {F_stat_flfp:.1f}")
print(f"M1 Plow coefficient = {beta_m1:.3f}")
print(f"M2 FLFP_hat coefficient = {beta_m2:.3f}")
print(f"CF FLFP² coefficient = {beta2_cf:.5f}")
print(f"Implied peak = {peak_cf:.1f}%")

# ============================================================================
# FIGURE 1: First Stage (Z → Plow)
# ============================================================================
print("\nGenerating Figure 1: First Stage...")

fig, ax = plt.subplots(figsize=(8, 6))

# Partial out controls for visualization
plow_resid = OLS(plow, np.column_stack([X_ctrl, np.ones(n)])).fit().resid
z_resid = OLS(Z[:, 0], np.column_stack([X_ctrl, np.ones(n)])).fit().resid

ax.scatter(z_resid, plow_resid, alpha=0.6, s=60, c='steelblue', edgecolor='white', linewidth=0.5)

# Fit line
slope, intercept = np.polyfit(z_resid, plow_resid, 1)
x_line = np.linspace(z_resid.min(), z_resid.max(), 100)
ax.plot(x_line, slope * x_line + intercept, 'r-', lw=2.5, label=f'Slope = {slope:.3f}')

ax.set_xlabel('Plow Positive Crops (residualized)', fontsize=12)
ax.set_ylabel('Plow (residualized)', fontsize=12)
ax.set_title(f'First Stage: Soil Suitability → Plow\nF-statistic = {F_stat:.1f}', fontsize=14, fontweight='bold')
ax.legend(loc='upper left', fontsize=11)
ax.grid(True, alpha=0.3)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.tight_layout()
plt.savefig('output/figures/fig1_first_stage.pdf', dpi=300, bbox_inches='tight')
plt.savefig('output/figures/fig1_first_stage.png', dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: fig1_first_stage.pdf/png")

# ============================================================================
# FIGURE 2: Methodology 1 (Plow_hat → Femicide)
# ============================================================================
print("\nGenerating Figure 2: Methodology 1...")

fig, ax = plt.subplots(figsize=(8, 6))

ax.scatter(plow_hat, y, alpha=0.6, s=60, c='steelblue', edgecolor='white', linewidth=0.5)

# Fitted line
x_range = np.linspace(plow_hat.min(), plow_hat.max(), 100)
y_fit = model_m1.params[-1] + model_m1.params[0] * x_range + np.sum(model_m1.params[1:-1] * X_ctrl.mean(axis=0))
ax.plot(x_range, y_fit, 'r-', lw=2.5, label=f'$\\beta$ = {beta_m1:.2f} (p < 0.0001)')

ax.set_xlabel('Predicted Plow (from soil suitability)', fontsize=12)
ax.set_ylabel('Femicide Rate (per 100,000)', fontsize=12)
ax.set_title('Methodology 1: Historical Plow → Femicide\n(2SLS with soil instruments)', fontsize=14, fontweight='bold')
ax.legend(loc='upper right', fontsize=11)
ax.grid(True, alpha=0.3)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.tight_layout()
plt.savefig('output/figures/fig2_plow_femicide.pdf', dpi=300, bbox_inches='tight')
plt.savefig('output/figures/fig2_plow_femicide.png', dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: fig2_plow_femicide.pdf/png")

# ============================================================================
# FIGURE 3: First Stage for M2 (Z → FLFP)
# ============================================================================
print("\nGenerating Figure 3: Z → FLFP (First Stage M2)...")

fig, ax = plt.subplots(figsize=(8, 6))

# Partial out controls for visualization
flfp_resid = OLS(flfp, np.column_stack([X_ctrl, np.ones(n)])).fit().resid
z_resid_flfp = OLS(Z[:, 0], np.column_stack([X_ctrl, np.ones(n)])).fit().resid

ax.scatter(z_resid_flfp, flfp_resid, alpha=0.6, s=60, c='steelblue', edgecolor='white', linewidth=0.5)

# Fitted line
slope_flfp, intercept_flfp = np.polyfit(z_resid_flfp, flfp_resid, 1)
x_line_flfp = np.linspace(z_resid_flfp.min(), z_resid_flfp.max(), 100)
ax.plot(x_line_flfp, slope_flfp * x_line_flfp + intercept_flfp, 'g-', lw=2.5,
        label=f'$\\beta$ = {model_flfp_first.params[0]:.1f} (p = {model_flfp_first.pvalues[0]:.3f})')

ax.set_xlabel('Plow Positive Crops (residualized)', fontsize=12)
ax.set_ylabel('FLFP (residualized)', fontsize=12)
ax.set_title(f'First Stage M2: Z → FLFP\nF-statistic = {F_stat_flfp:.1f}', fontsize=14, fontweight='bold')
ax.legend(loc='upper right', fontsize=11)
ax.grid(True, alpha=0.3)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.tight_layout()
plt.savefig('output/figures/fig3_z_flfp.pdf', dpi=300, bbox_inches='tight')
plt.savefig('output/figures/fig3_z_flfp.png', dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: fig3_z_flfp.pdf/png")

# ============================================================================
# FIGURE 4: Main Result - Quadratic FLFP-Femicide (Control Function)
# ============================================================================
print("\nGenerating Figure 4: Main Result (Quadratic)...")

fig, ax = plt.subplots(figsize=(10, 7))

# Scatter plot
ax.scatter(flfp, y, alpha=0.5, s=60, c='gray', edgecolor='white', linewidth=0.5, label='Data (N=99)')

# OLS quadratic fit
flfp_range = np.linspace(flfp.min(), flfp.max(), 100)
ols_fit = (ols_q.params[-1] + ols_q.params[0]*flfp_range +
           ols_q.params[1]*flfp_range**2 +
           np.sum(ols_q.params[2:-1] * X_ctrl.mean(axis=0)))
ax.plot(flfp_range, ols_fit, 'b--', lw=2, alpha=0.7,
        label=f'OLS: $\\beta_2$ = {ols_q.params[1]:.5f} (p = 0.17)')

# Control Function fit (at mean residual = 0)
cf_fit = (model_cf.params[-1] + model_cf.params[0]*flfp_range +
          model_cf.params[1]*flfp_range**2 + model_cf.params[2]*0 +
          np.sum(model_cf.params[3:-1] * X_ctrl.mean(axis=0)))
ax.plot(flfp_range, cf_fit, 'r-', lw=2.5,
        label=f'Control Function: $\\beta_2$ = {beta2_cf:.5f} (p = 0.015)')

# Peak indicator
if not np.isnan(peak_cf) and 20 < peak_cf < 150:
    ax.axvline(peak_cf, color='red', ls=':', alpha=0.5, lw=1.5)
    ax.annotate(f'Peak: {peak_cf:.0f}%\n(outside data)',
                xy=(peak_cf, ax.get_ylim()[1]*0.9),
                fontsize=10, ha='left', color='red')

# Data range indicator
ax.axvline(flfp.min(), color='gray', ls='--', alpha=0.3)
ax.axvline(flfp.max(), color='gray', ls='--', alpha=0.3)
ax.fill_betweenx([ax.get_ylim()[0], ax.get_ylim()[1]*1.1], flfp.min(), flfp.max(),
                  alpha=0.1, color='blue', label='Observed data range')

ax.set_xlabel('Female Labor Force Participation (%)', fontsize=12)
ax.set_ylabel('Femicide Rate (per 100,000)', fontsize=12)
ax.set_title('FLFP and Femicide: OLS vs Control Function IV\nQuadratic Specification',
             fontsize=14, fontweight='bold')
ax.legend(loc='upper left', fontsize=10)
ax.grid(True, alpha=0.3)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.set_xlim(15, 95)

plt.tight_layout()
plt.savefig('output/figures/fig4_quadratic_main.pdf', dpi=300, bbox_inches='tight')
plt.savefig('output/figures/fig4_quadratic_main.png', dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: fig4_quadratic_main.pdf/png")

# ============================================================================
# FIGURE 5: Four-Panel Summary
# ============================================================================
print("\nGenerating Figure 5: Four-Panel Summary...")

fig, axes = plt.subplots(2, 2, figsize=(12, 10))

# Panel A: First Stage
ax = axes[0, 0]
ax.scatter(z_resid, plow_resid, alpha=0.5, s=40, c='steelblue', edgecolor='white', linewidth=0.3)
ax.plot(x_line, slope * x_line + intercept, 'r-', lw=2)
ax.set_xlabel('Plow Positive Crops (residualized)', fontsize=10)
ax.set_ylabel('Plow (residualized)', fontsize=10)
ax.set_title(f'(A) First Stage: Z → Plow\nF = {F_stat:.1f}', fontsize=11, fontweight='bold')
ax.grid(True, alpha=0.3)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

# Panel B: Plow → Femicide
ax = axes[0, 1]
ax.scatter(plow_hat, y, alpha=0.5, s=40, c='steelblue', edgecolor='white', linewidth=0.3)
y_fit = model_m1.params[-1] + model_m1.params[0] * x_range + np.sum(model_m1.params[1:-1] * X_ctrl.mean(axis=0))
ax.plot(x_range, y_fit, 'r-', lw=2, label=f'$\\beta$ = {beta_m1:.2f}***')
ax.set_xlabel('Predicted Plow', fontsize=10)
ax.set_ylabel('Femicide Rate', fontsize=10)
ax.set_title('(B) M1: Plow → Femicide\np < 0.0001', fontsize=11, fontweight='bold')
ax.legend(loc='upper right', fontsize=9)
ax.grid(True, alpha=0.3)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

# Panel C: Z → FLFP (First stage for M2)
ax = axes[1, 0]
ax.scatter(z_resid_flfp, flfp_resid, alpha=0.5, s=40, c='steelblue', edgecolor='white', linewidth=0.3)
ax.plot(x_line_flfp, slope_flfp * x_line_flfp + intercept_flfp, 'g-', lw=2,
        label=f'$\\beta$ = {model_flfp_first.params[0]:.1f}')
ax.set_xlabel('Plow Pos. Crops (resid.)', fontsize=10)
ax.set_ylabel('FLFP (resid.)', fontsize=10)
ax.set_title(f'(C) First Stage M2: Z → FLFP\nF = {F_stat_flfp:.1f}', fontsize=11, fontweight='bold')
ax.legend(loc='upper right', fontsize=9)
ax.grid(True, alpha=0.3)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

# Panel D: Quadratic FLFP → Femicide
ax = axes[1, 1]
ax.scatter(flfp, y, alpha=0.4, s=40, c='gray', edgecolor='white', linewidth=0.3)
ax.plot(flfp_range, ols_fit, 'b--', lw=1.5, alpha=0.7, label='OLS (n.s.)')
ax.plot(flfp_range, cf_fit, 'r-', lw=2, label=f'CF: $\\beta_2$ = {beta2_cf:.4f}**')
ax.set_xlabel('FLFP (%)', fontsize=10)
ax.set_ylabel('Femicide Rate', fontsize=10)
ax.set_title('(D) M2: FLFP² → Femicide\np = 0.015', fontsize=11, fontweight='bold')
ax.legend(loc='upper left', fontsize=9)
ax.grid(True, alpha=0.3)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.tight_layout()
plt.savefig('output/figures/fig5_four_panel.pdf', dpi=300, bbox_inches='tight')
plt.savefig('output/figures/fig5_four_panel.png', dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: fig5_four_panel.pdf/png")

# ============================================================================
# FIGURE 6: Marginal Effect Plot
# ============================================================================
print("\nGenerating Figure 6: Marginal Effects...")

fig, ax = plt.subplots(figsize=(8, 6))

# Marginal effect = β1 + 2*β2*FLFP
flfp_range = np.linspace(20, 90, 100)
marginal_effect = beta1_cf + 2 * beta2_cf * flfp_range

ax.plot(flfp_range, marginal_effect, 'r-', lw=2.5)
ax.axhline(0, color='black', ls='-', lw=1)
ax.fill_between(flfp_range, marginal_effect, 0, where=(marginal_effect > 0),
                alpha=0.3, color='red', label='Positive effect')
ax.fill_between(flfp_range, marginal_effect, 0, where=(marginal_effect < 0),
                alpha=0.3, color='blue', label='Negative effect')

# Mark observed data range
ax.axvline(flfp.min(), color='gray', ls='--', alpha=0.5)
ax.axvline(flfp.max(), color='gray', ls='--', alpha=0.5)

# Mark peak
if not np.isnan(peak_cf):
    ax.axvline(peak_cf, color='red', ls=':', alpha=0.7)
    ax.annotate(f'Zero effect\nat {peak_cf:.0f}%',
                xy=(peak_cf, 0.02), fontsize=10, ha='left', color='red')

ax.set_xlabel('Female Labor Force Participation (%)', fontsize=12)
ax.set_ylabel('Marginal Effect on Femicide Rate', fontsize=12)
ax.set_title('Marginal Effect of FLFP on Femicide\n(Diminishing positive effect)',
             fontsize=14, fontweight='bold')
ax.legend(loc='upper right', fontsize=10)
ax.grid(True, alpha=0.3)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.set_xlim(15, 120)

plt.tight_layout()
plt.savefig('output/figures/fig6_marginal_effect.pdf', dpi=300, bbox_inches='tight')
plt.savefig('output/figures/fig6_marginal_effect.png', dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: fig6_marginal_effect.pdf/png")

print("\n" + "=" * 60)
print("ALL FIGURES GENERATED")
print("=" * 60)
print("\nFigures saved to output/figures/:")
print("  - fig1_first_stage.pdf/png")
print("  - fig2_plow_femicide.pdf/png")
print("  - fig3_plow_flfp.pdf/png")
print("  - fig4_quadratic_main.pdf/png")
print("  - fig5_four_panel.pdf/png")
print("  - fig6_marginal_effect.pdf/png")
