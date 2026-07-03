# Plough, Gender Norms, and Femicide

Working paper on historical plough adoption and contemporary femicide rates. We extend the Alesina-Giuliano-Nunn (2013) IV strategy from gender norms to lethal violence against women, add a chained-IV mechanism test, a mediator sweep across candidate empowerment channels, and a descriptive replication on an extended country-year panel (UNODC 1990-2024).

## Repo layout

- `main.tex` — the working paper (LaTeX source)
- `Figure_Chain_IV.png`, `Figure_FLFP_By_Plough.png` — figures referenced by `main.tex`
- `INTEGRATION_LIST.tex` / `.pdf` — feature list summarising what was integrated relative to earlier drafts
- `Replication_Materials copy/` — all reproducible materials
  - `code/` — Python scripts (mechanism test, mediator sweep, panel builder, figure generators)
  - `data/` — data (AGN replication package under `original_AGN/`, UNODC 2024, WB WDI, Eurostat, merged analysis panels)
  - `output/figures/` — regenerated figures
  - `output/results/` — regression tables and result CSVs
  - `DATA_EXTRACTION_PLAN.md` — data-source plan and execution notes

Legacy R/Stata/PowerPoint files at the repo root (e.g. `CRIME.Rmd`, `Data crime.R`, `crime_project.do`, `CRIME.pdf`) are from earlier drafts and are kept for reference.

## Reproducing the main results

From `Replication_Materials copy/`:

1. `python code/build_unodc_panel.py` — extract UNODC female-victim panel
2. `python code/pull_worldbank.py` — pull WB WDI covariates via public API
3. `python code/pull_eurostat.py` — pull Eurostat crime stats via public API
4. `python code/build_extended_panel.py` — merge into `data/analysis/Panel_Extended.csv`
5. `python code/chain_iv_mechanism.py` — chained IV for the gender-empowerment index (Table \ref{tab:mech-chain} in the paper)
6. `python code/mediator_sweep.py` — chained IV separately for FLFP, female ownership, women in politics, Polity2 (Table \ref{tab:mediator-sweep})
7. `python code/rerun_extended.py` — regenerate descriptive panel figures on the extended panel
8. `python code/flfp_by_plough.py` — Figure \ref{fig:flfp-by-plough} (FLFP by plough class)

## Data sources

| Source | Coverage | Access |
|---|---|---|
| Alesina, Giuliano, Nunn (2013) | Country cross-section, historical plough measure + geographies | Local (`data/original_AGN/`), from AER replication package |
| UNODC Intentional Homicide 2024 | 209 countries, 1990-2024, sex-disaggregated victim rates | Local Excel (`data/external/UNODC_Intentional_Homicide_2024.xlsx`); source: UNODC public release |
| World Bank WDI | 260 countries, 1990-2024, seven indicators | Public REST API, no auth |
| Eurostat `crim_hom_soff` | EU, 2008-2024, sex-disaggregated victim rates | Public REST API, no auth |

## Environment

- Python 3.11 with `pandas`, `numpy`, `scipy`, `statsmodels`, `linearmodels`, `matplotlib`, `openpyxl`, `requests`
- LaTeX with the packages loaded in `main.tex`'s preamble
