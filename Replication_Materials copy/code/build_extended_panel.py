"""
Build the extended country-year analysis panel by outer-joining:
  - UNODC female-victim rates (iso3, year)
  - UNODC total-victim rate  (iso3, year)  [overall-violence covariate]
  - World Bank WDI covariates (iso3, year)
  - AGN historical plough measure + geographies (iso3, constant)

Output: data/analysis/Panel_Extended.csv
"""

import os
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)

# ---- (1) UNODC female outcomes (already built) ----
unodc = pd.read_csv("data/external/UNODC_Female_Homicide_Panel.csv")
print(f"UNODC female panel: {len(unodc):,} rows, {unodc['iso3'].nunique()} iso3")

# ---- (2) UNODC total-population rate (overall violence covariate) ----
u = pd.read_excel("data/external/UNODC_Intentional_Homicide_2024.xlsx",
                  sheet_name="data_cts_intentional_homicide", header=2)
hom = u[(u["Indicator"] == "Victims of intentional homicide") &
        (u["Sex"] == "Total") & (u["Dimension"] == "Total") &
        (u["Unit of measurement"] == "Rate per 100,000 population")].copy()
hom = hom.rename(columns={"Iso3_code": "iso3", "Year": "year", "VALUE": "hom_rate_tot"})
hom = hom[["iso3", "year", "hom_rate_tot"]].dropna()
hom = hom.groupby(["iso3", "year"], as_index=False)["hom_rate_tot"].mean()
print(f"UNODC total rate: {len(hom):,} rows, {hom['iso3'].nunique()} iso3")

# ---- (3) World Bank WDI ----
wb = pd.read_csv("data/external/WB_WDI_Covariates.csv")
print(f"WB WDI: {len(wb):,} rows, {wb['iso3'].nunique()} iso3")

# ---- (4) AGN attributes from the original panel (country-name keyed) ----
old = pd.read_csv("data/analysis/Panel_Full_1990_2020.csv")
agn_cols = ["country", "plow", "agricultural_suitability", "tropical_climate",
            "large_animals", "political_hierarchies", "economic_complexity",
            "plow_negative_crops", "plow_positive_crops"]
agn = old.groupby("country", as_index=False)[agn_cols[1:]].first()
print(f"AGN country attrs: {len(agn):,} country names, plow non-null: "
      f"{agn['plow'].notna().sum()}")

# ---- (5) country name -> iso3 mapping so we can attach AGN by iso3 ----
# Build from UNODC (has both) plus a few overrides for AGN naming quirks.
name_to_iso3 = unodc.dropna(subset=["country"]).drop_duplicates("country") \
                    .set_index("country")["iso3"].to_dict()
# WB also carries names for anything UNODC misses; use its API metadata via wb['iso3'] alone.
# Overrides for AGN-panel names that differ from UNODC labels.
AGN_OVERRIDES = {
    "United States": "USA", "Russia": "RUS", "Korea, Rep.": "KOR",
    "Iran": "IRN", "Venezuela": "VEN", "Bolivia": "BOL",
    "Tanzania": "TZA", "Moldova": "MDA", "Vietnam": "VNM",
    "Syria": "SYR", "Laos": "LAO",
    "Congo, Dem. Rep.": "COD", "Congo, Rep.": "COG",
    "Czech Republic": "CZE", "Turkey": "TUR", "Cape Verde": "CPV",
    "Kyrgyz Republic": "KGZ", "Slovak Republic": "SVK",
    "United Kingdom": "GBR", "Palestine": "PSE",
    "Brunei": "BRN", "Macedonia": "MKD",
    "Egypt, Arab Rep.": "EGY", "Yemen, Rep.": "YEM",
    "Gambia, The": "GMB", "Bahamas, The": "BHS",
    "Ivory Coast": "CIV", "Cote d'Ivoire": "CIV",
    "Yugoslavia": "SRB", "Serbia and Montenegro": "SRB",
    "East Timor": "TLS", "Timor-Leste": "TLS",
    "Micronesia, Fed. Sts.": "FSM",
    "Sao Tome and Principe": "STP", "Guinea-Bissau": "GNB",
    "Antigua and Barbuda": "ATG", "Trinidad and Tobago": "TTO",
    "Saint Vincent and the Grenadines": "VCT",
    "Saint Kitts and Nevis": "KNA", "Saint Lucia": "LCA",
    "Papua New Guinea": "PNG", "Solomon Islands": "SLB",
    "New Zealand": "NZL", "South Africa": "ZAF",
    "United Arab Emirates": "ARE", "Sri Lanka": "LKA",
    "Saudi Arabia": "SAU", "New Guinea": "PNG",
    "Central African Republic": "CAF", "Equatorial Guinea": "GNQ",
    "Sierra Leone": "SLE", "Burkina Faso": "BFA",
    "Costa Rica": "CRI", "Dominican Republic": "DOM",
    "El Salvador": "SLV",
    "Malawi": "MWI", "Mauritania": "MRT", "Mozambique": "MOZ",
    "Nicaragua": "NIC", "Puerto Rico": "PRI",
    # Additional AGN names that UNODC labels use unchanged but were missed
    "Angola": "AGO", "Bangladesh": "BGD", "Benin": "BEN", "Cambodia": "KHM",
    "Chad": "TCD", "China": "CHN", "Comoros": "COM", "Djibouti": "DJI",
    "Eswatini": "SWZ", "Swaziland": "SWZ", "Ethiopia": "ETH", "Gabon": "GAB",
    "Guinea": "GIN", "Lesotho": "LSO", "Liberia": "LBR", "Madagascar": "MDG",
    "Malaysia": "MYS", "Maldives": "MDV", "Mali": "MLI", "Nepal": "NPL",
    "Netherlands": "NLD", "Niger": "NER", "Nigeria": "NGA", "Pakistan": "PAK",
    "Panama": "PAN", "Paraguay": "PRY", "Peru": "PER", "Philippines": "PHL",
    "Poland": "POL", "Portugal": "PRT", "Rwanda": "RWA", "Senegal": "SEN",
    "Singapore": "SGP", "Somalia": "SOM", "Sudan": "SDN", "Suriname": "SUR",
    "Sweden": "SWE", "Switzerland": "CHE", "Tajikistan": "TJK",
    "Thailand": "THA", "Togo": "TGO", "Tunisia": "TUN", "Turkmenistan": "TKM",
    "Uganda": "UGA", "Ukraine": "UKR", "Uruguay": "URY", "Uzbekistan": "UZB",
    "Yemen": "YEM", "Zambia": "ZMB", "Zimbabwe": "ZWE",
    "Cameroon": "CMR", "Kenya": "KEN", "Ghana": "GHA", "Botswana": "BWA",
    "Colombia": "COL", "Ecuador": "ECU", "Guatemala": "GTM", "Guyana": "GUY",
    "Honduras": "HND", "Jamaica": "JAM", "Mexico": "MEX",
    "Indonesia": "IDN", "India": "IND", "Japan": "JPN",
    "Mongolia": "MNG", "Myanmar": "MMR", "Kazakhstan": "KAZ",
    "Iraq": "IRQ", "Israel": "ISR", "Jordan": "JOR", "Lebanon": "LBN",
    "Australia": "AUS", "Austria": "AUT", "Bulgaria": "BGR", "Belarus": "BLR",
    "Belgium": "BEL", "Canada": "CAN", "Denmark": "DNK", "Estonia": "EST",
    "Finland": "FIN", "France": "FRA", "Germany": "DEU", "Greece": "GRC",
    "Hungary": "HUN", "Iceland": "ISL", "Ireland": "IRL", "Italy": "ITA",
    "Latvia": "LVA", "Lithuania": "LTU", "Luxembourg": "LUX", "Malta": "MLT",
    "Netherlands": "NLD", "Norway": "NOR", "Spain": "ESP",
    "Romania": "ROU", "Slovenia": "SVN", "Croatia": "HRV", "Cyprus": "CYP",
    "Fiji": "FJI", "Bhutan": "BTN", "Afghanistan": "AFG", "Albania": "ALB",
    "Algeria": "DZA", "Argentina": "ARG", "Armenia": "ARM", "Azerbaijan": "AZE",
    "Bahrain": "BHR", "Barbados": "BRB", "Belize": "BLZ", "Brazil": "BRA",
    "Bosnia and Herzegovina": "BIH", "Chile": "CHL", "Cuba": "CUB",
    "Dominica": "DMA", "Georgia": "GEO", "Grenada": "GRD",
    "Haiti": "HTI", "Kuwait": "KWT", "Libya": "LBY", "Mauritius": "MUS",
    "Montenegro": "MNE", "Morocco": "MAR", "Namibia": "NAM", "Oman": "OMN",
    "Qatar": "QAT", "Samoa": "WSM", "Tonga": "TON", "Vanuatu": "VUT",
    "Serbia": "SRB",
}
def map_iso3(name):
    if name in AGN_OVERRIDES:
        return AGN_OVERRIDES[name]
    return name_to_iso3.get(name, np.nan)

agn["iso3"] = agn["country"].apply(map_iso3)
matched = agn["iso3"].notna().sum()
missing = agn.loc[agn["iso3"].isna(), "country"].tolist()
print(f"AGN -> iso3: matched {matched} of {len(agn)}. Missing (first 20): {missing[:20]}")

agn_by_iso3 = agn.dropna(subset=["iso3"]).drop_duplicates("iso3") \
                 .drop(columns=["country"])

# ---- (6) MERGE: start from a full universe of (iso3, year) present in UNODC or WB ----
uni = pd.concat([
    unodc[["iso3", "year"]],
    wb[["iso3", "year"]],
    hom[["iso3", "year"]],
], ignore_index=True).drop_duplicates()
print(f"Universe (iso3, year): {len(uni):,} rows, {uni['iso3'].nunique()} iso3, "
      f"years {int(uni['year'].min())}-{int(uni['year'].max())}")

panel = (uni
         .merge(unodc.drop(columns=["country"]), on=["iso3", "year"], how="left")
         .merge(hom, on=["iso3", "year"], how="left")
         .merge(wb, on=["iso3", "year"], how="left")
         .merge(agn_by_iso3, on="iso3", how="left"))

# Derived variables
panel["ln_gdp_pc"] = np.log(panel["gdp_pc_const"].replace(0, np.nan))
panel["ln_hom"] = np.log1p(panel["hom_rate_tot"])
panel["flfp_sq"] = panel["flfp_wb"] ** 2

# Keep only rows with iso3
panel = panel.dropna(subset=["iso3"]).sort_values(["iso3", "year"]).reset_index(drop=True)

# ---- (7) Save ----
os.makedirs("data/analysis", exist_ok=True)
out = "data/analysis/Panel_Extended.csv"
panel.to_csv(out, index=False)

print()
print(f"Saved: {out}")
print(f"  Rows: {len(panel):,}")
print(f"  Countries (iso3): {panel['iso3'].nunique()}")
print(f"  Years: {int(panel['year'].min())}-{int(panel['year'].max())}")
print(f"  Non-null fem_rate_total : {panel['fem_rate_total'].notna().sum():,}")
print(f"  Non-null fem_rate_ipfm  : {panel['fem_rate_ipfm'].notna().sum():,}")
print(f"  Non-null hom_rate_tot   : {panel['hom_rate_tot'].notna().sum():,}")
print(f"  Non-null flfp_wb        : {panel['flfp_wb'].notna().sum():,}")
print(f"  Non-null plow           : {panel['plow'].notna().sum():,}")
print(f"  Fully-observed core row (fem_rate_total, flfp_wb, plow, hom_rate_tot): "
      f"{panel.dropna(subset=['fem_rate_total','flfp_wb','plow','hom_rate_tot']).shape[0]:,}")
