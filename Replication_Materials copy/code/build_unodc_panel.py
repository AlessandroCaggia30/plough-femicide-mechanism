"""
Parse UNODC 2024 Intentional Homicide file and produce a clean country-year
panel of female homicide indicators.

Two indicators kept:
  - fem_rate_total  : all female victims, rate per 100k female (or total) pop
  - fem_rate_ipfm   : female victims killed by intimate partner or family member
                      (the "femicide" definition used by UN Women / UNODC),
                      rate per 100k

Output: data/external/UNODC_Female_Homicide_Panel.csv
"""

import os
import warnings
import pandas as pd

warnings.filterwarnings("ignore")
BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)

SRC = "data/external/UNODC_Intentional_Homicide_2024.xlsx"
u = pd.read_excel(SRC, sheet_name="data_cts_intentional_homicide", header=2)

# Only victims
u = u[u["Indicator"] == "Victims of intentional homicide"].copy()
# Only rates
u = u[u["Unit of measurement"] == "Rate per 100,000 population"].copy()
# Only female victims
u = u[u["Sex"] == "Female"].copy()

# Two slices:
# (A) TOTAL female victim rate: Dimension == "Total"
tot = u[u["Dimension"] == "Total"].copy()
tot = tot.rename(columns={"Iso3_code": "iso3", "Country": "country",
                          "Year": "year", "VALUE": "fem_rate_total"})
tot = tot[["iso3", "country", "year", "fem_rate_total"]].dropna(subset=["iso3", "year"])

# Duplicate check (should not be any after these filters, but be defensive)
tot = tot.groupby(["iso3", "country", "year"], as_index=False)["fem_rate_total"].mean()

# (B) IPFM rate: Dimension == "by relationship to perpetrator" &
#     Category == "Intimate partner or family member"
ipfm = u[(u["Dimension"] == "by relationship to perpetrator") &
         (u["Category"] == "Intimate partner or family member")].copy()
ipfm = ipfm.rename(columns={"Iso3_code": "iso3", "Country": "country",
                            "Year": "year", "VALUE": "fem_rate_ipfm"})
ipfm = ipfm[["iso3", "country", "year", "fem_rate_ipfm"]].dropna(subset=["iso3", "year"])
ipfm = ipfm.groupby(["iso3", "country", "year"], as_index=False)["fem_rate_ipfm"].mean()

# Merge on the country-year universe from the total set
panel = tot.merge(ipfm[["iso3", "year", "fem_rate_ipfm"]], on=["iso3", "year"], how="outer")
# If country name got dropped for pure-IPFM rows, recover from ipfm
panel["country"] = panel["country"].fillna(panel["iso3"].map(
    ipfm.drop_duplicates("iso3").set_index("iso3")["country"]))

panel = panel.sort_values(["iso3", "year"]).reset_index(drop=True)

os.makedirs("data/external", exist_ok=True)
out = "data/external/UNODC_Female_Homicide_Panel.csv"
panel.to_csv(out, index=False)

print(f"Saved: {out}")
print(f"  Country-year rows: {len(panel):,}")
print(f"  Countries (iso3): {panel['iso3'].nunique()}")
print(f"  Year range: {int(panel['year'].min())}-{int(panel['year'].max())}")
print(f"  Non-null fem_rate_total: {panel['fem_rate_total'].notna().sum():,}")
print(f"  Non-null fem_rate_ipfm : {panel['fem_rate_ipfm'].notna().sum():,}")
print()
print("Coverage by year (first & last 5):")
by_year = panel.groupby("year")[["fem_rate_total", "fem_rate_ipfm"]].apply(
    lambda d: pd.Series({"n_tot": d["fem_rate_total"].notna().sum(),
                          "n_ipfm": d["fem_rate_ipfm"].notna().sum()}))
print(by_year.head().to_string())
print("...")
print(by_year.tail().to_string())

# Check within-country time variation (this was the whole point)
tvar = panel.dropna(subset=["fem_rate_total"]).groupby("iso3")["fem_rate_total"].std().fillna(0)
print()
print(f"Countries with real time variation in fem_rate_total: {(tvar > 0).sum()} of {tvar.size}")
