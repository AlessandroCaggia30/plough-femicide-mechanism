# Project Overview: FLFP, Gender Norms, and Femicide

## What We Are Doing

We extend **Alesina, Giuliano & Nunn's (2013)** paper "On the Origins of Gender Roles: Women and the Plough" to study the causal relationship between **female labor force participation (FLFP)** and **femicide rates** across countries.

AGN showed that historical plow agriculture (determined by geography) shaped gender norms that persist today. We use their identification strategy to ask: **Does FLFP causally affect violence against women?**

---

## Identification Strategy (Exact AGN Methodology)

Following AGN exactly, the **soil propensity instruments (Z)** predict the **binary Plow variable**, not FLFP directly:

```
Z (soil propensity) → Plow (binary 0/1) → FLFP → Femicide
```

Where:
- Z = plow_positive_crops, plow_negative_crops (geographic instruments)
- Plow = binary variable indicating historical plow agriculture

---

## Two Methodological Approaches

### METHODOLOGY 1: Direct Effect of Plow on Femicide

**Purpose**: Test if historical plow agriculture directly affects femicide

**Method**:
```
First stage:  Plow = π₀ + π₁·Z + Controls + ν  → get Plow_hat
Second stage: Femicide = β₀ + β₁·Plow_hat + Controls + ε
```

### METHODOLOGY 2: Effect Through FLFP (Sequential IV)

**Purpose**: Test if FLFP (predicted by plow history) affects femicide

**Method**:
```
First stage:  Plow = π₀ + π₁·Z + Controls  → get Plow_hat
Second stage: FLFP = α₀ + α₁·Plow_hat + Controls  → get FLFP_hat
Third stage:  Femicide = β₀ + β₁·FLFP_hat + Controls + ε
```

### METHODOLOGY 2 EXTENDED: Quadratic (Control Function)

**Purpose**: Test for nonlinear (inverted-U) FLFP-femicide relationship

**Method**: Use control function approach because (FLFP_hat)² is 99% correlated with FLFP_hat

```
First stage:  FLFP = α₀ + α₁·Plow_hat + Controls + ν
Second stage: Femicide = β₀ + β₁·FLFP + β₂·FLFP² + γ·ν̂ + Controls + ε
```

Where ν̂ = residual from first stage (controls for endogeneity)

---

## Main Results

### First Stage: Z → Plow
| Statistic | Value |
|-----------|-------|
| plow_positive_crops | 0.833*** (p < 0.0001) |
| R² | 0.829 |
| **F-statistic** | **70.51** (STRONG) |
| Hansen J p-value | 0.109 ✓ |

### METHODOLOGY 1: Plow_hat → Femicide
| Parameter | Estimate | p-value |
|-----------|----------|---------|
| Plow_hat | -3.563*** | 0.00003 |

**Interpretation**: Historical plow societies have **3.56 lower femicide** per 100,000

### METHODOLOGY 2: FLFP_hat → Femicide (Linear)
| Parameter | Estimate | p-value | 95% CI |
|-----------|----------|---------|--------|
| FLFP_hat | 0.232* | 0.082 | [0.09, 0.54] |
| First-stage F (Z→FLFP) | 6.8 | | |

**Interpretation**: Marginally significant positive effect (p < 0.10). Each 1% increase in FLFP increases femicide by 0.23 per 100,000.

### METHODOLOGY 2 EXTENDED: Quadratic (Control Function)
| Parameter | Estimate | p-value |
|-----------|----------|---------|
| FLFP (β₁) | 0.392*** | 0.0009 |
| FLFP² (β₂) | -0.00185** | 0.0148 |
| Residual (γ) | -0.232*** | 0.0016 |
| **Implied Peak** | **105.9%** | |

**Interpretation**:
- FLFP IS endogenous (γ p = 0.0016) → IV correction needed
- Significant concave relationship (β₂ < 0, p = 0.015)
- Peak outside observed data range → positive but DIMINISHING effect within observed FLFP

### Summary: OLS vs IV
| Method | Coefficient | p-value |
|--------|-------------|---------|
| OLS Linear FLFP | 0.010 | 0.595 |
| **IV Linear FLFP_hat** | **0.226** | **0.313** |
| **IV Quadratic FLFP²** | **-0.00185** | **0.015** |

OLS is biased toward zero due to reverse causality/omitted variables. The quadratic IV specification reveals the significant relationship.

---

## Folder Structure

```
project/
├── code/
│   ├── main_analysis.py      # PRIMARY - runs both methodologies
│   └── CRIME.Rmd             # Original R analysis (reference)
│
├── data/
│   ├── analysis/
│   │   └── df_nat_merged.xlsx     # PRIMARY dataset
│   ├── external/                   # Downloaded data
│   └── original_AGN/              # AGN replication data
│
├── manuscript/
│   └── Final_Manuscript.tex       # LaTeX paper
│
├── output/
│   ├── figures/
│   │   ├── Figure_All_Methodologies.png
│   │   └── Figure_Quadratic_CF.png
│   └── results/
│       └── Main_Results_All_Methods.csv
│
└── docs/
    └── PROJECT_OVERVIEW.md        # This file
```

---

## Key Files

| Purpose | File |
|---------|------|
| **Run analysis** | `code/main_analysis.py` |
| **Main data** | `data/analysis/df_nat_merged.xlsx` |
| **Results** | `output/results/Main_Results_All_Methods.csv` |
| **Paper** | `manuscript/Final_Manuscript.tex` |

---

## Workflow

1. Run `python code/main_analysis.py`
2. Results saved to `output/results/` and `output/figures/`
3. Update `manuscript/Final_Manuscript.tex` as needed

---

## Why Control Function for Quadratic?

Standard 2SLS fails for quadratic specifications:
- When we compute FLFP_hat = f(Plow_hat)
- Then (FLFP_hat)² has 99% correlation with FLFP_hat
- Cannot separately identify linear and quadratic effects

Control Function solves this:
- Use actual FLFP and FLFP² (not fitted values)
- Include first-stage residual to control for endogeneity
- The residual coefficient γ captures the endogeneity bias

---

## Key References

- **Alesina, Giuliano, Nunn (2013)**: "On the Origins of Gender Roles" - QJE
- **Wooldridge (2015)**: "Control Function Methods" - JHR
- **Aizer (2010)**: "The Gender Wage Gap and Domestic Violence" - AER

---

## Current Status (January 2025)

- [x] Methodology 1 (Plow → Femicide): COMPLETE
- [x] Methodology 2 Linear (FLFP_hat → Femicide): COMPLETE
- [x] Methodology 2 Extended Quadratic (Control Function): COMPLETE
- [x] Hansen J tests: PASSED
- [x] Figures generated
- [ ] Manuscript: UPDATING
