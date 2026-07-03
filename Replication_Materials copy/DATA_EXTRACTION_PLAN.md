# Data Extraction Plan — Femicide, FLFP, and Covariates

## Motivation

The current analysis panel (`data/analysis/Panel_Full_1990_2020.csv`) reports 2,728 country-year observations for `fem_rate_tot`, but the outcome is **constant within country over time** — an 88-country cross-section replicated across 31 years. We cannot exploit within-country variation, cannot use country + year FE meaningfully, and cannot detect any temporal shift in femicide. This plan lists every reasonable source and executes the ones accessible from this environment.

## Sources — ranked by ROI

| # | Source | What it gives | Coverage | Access | Priority |
|---|--------|---------------|----------|--------|----------|
| 1 | UNODC Intentional Homicide 2024 (local) | Female victim rate; intimate-partner + family-member rate | 209 countries, 1990–2024 | **Local file already present** | **Execute first** |
| 2 | World Bank WDI (public API) | FLFP, GDP pc, education, urban share, life expectancy | 200+ countries, 1960–2024 | Public REST API (no auth) | Execute |
| 3 | WHO Mortality Database | ICD-10 X85–Y09 (assault deaths) by sex/age | ~120 countries, 1979–2020 | Public CSV downloads | Attempt via WebFetch |
| 4 | IHME / GBD 2021 | Cause-specific mortality (interpersonal violence) by sex | All countries, 1990–2021 | Requires account; GHDx API | Skip unless critical |
| 5 | Eurostat crime | EU homicide by sex; some IPV indicators | ~35 European countries, 2008–2023 | Public REST/SDMX API | Attempt |
| 6 | UN Women Global Database on Violence Against Women | Attitudes and prevalence | ~100 countries, 2000+ | Curated dashboards, no bulk API | Skip |
| 7 | V-Dem v14 | Women political empowerment, exclusion indices | 200 countries, 1789–2023 | Bulk CSV | Attempt if time |
| 8 | Alesina-Giuliano-Nunn (local) | Plough measure (time-invariant) | 172 ancestral societies | **Local** | Merge as country-level |

## Execution order

1. **Parse UNODC** → build `data/external/UNODC_Female_Homicide_Panel.csv` (country × year × measure).
2. **Pull World Bank WDI** → build `data/external/WB_WDI_Covariates.csv`.
3. **Attempt WHO Mortality + Eurostat** via `WebFetch`. Document what works.
4. **Merge** into `data/analysis/Panel_Extended.csv`: outer join on (iso3, year), keep AGN plough as time-invariant country attribute.
5. **Rerun**: `final_panel_shape.py` and `panel_shape_by_plough.py` on the new panel; add country-FE and country+year-FE models now that the outcome truly varies over time.

## Deliverables

- `data/external/UNODC_Female_Homicide_Panel.csv` — clean UNODC extract
- `data/external/WB_WDI_Covariates.csv` — WB covariates
- `data/analysis/Panel_Extended.csv` — merged analysis panel
- `output/figures/Figure_Panel_Shape.png` (rerun)
- `output/figures/Figure_Panel_Shape_By_Plough.png` (rerun)
- `output/results/DevStage_Plough_CrossTab_Extended.csv`
