"""
Pull World Bank WDI indicators via the public JSON API (no auth).

Indicators:
  SL.TLF.CACT.FE.ZS  FLFP (15+)
  NY.GDP.PCAP.KD     GDP per capita, constant 2015 USD
  NY.GDP.PCAP.PP.KD  GDP per capita, PPP, constant 2021 international $
  SP.URB.TOTL.IN.ZS  Urban population (% of total)
  SE.SEC.CUAT.LO.FE.ZS  Female pop 25+ with lower secondary+
  SP.DYN.TFRT.IN     Fertility rate
  SP.POP.TOTL        Total population

Output: data/external/WB_WDI_Covariates.csv (long-to-wide by indicator)
"""

import os
import time
import warnings
import requests
import pandas as pd

warnings.filterwarnings("ignore")
BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)

INDICATORS = {
    "SL.TLF.CACT.FE.ZS": "flfp_wb",
    "NY.GDP.PCAP.KD": "gdp_pc_const",
    "NY.GDP.PCAP.PP.KD": "gdp_pc_ppp",
    "SP.URB.TOTL.IN.ZS": "urban_share",
    "SE.SEC.CUAT.LO.FE.ZS": "fem_lower_sec_plus",
    "SP.DYN.TFRT.IN": "fertility",
    "SP.POP.TOTL": "pop_total",
}

def fetch(indicator, per_page=20000, retries=3):
    """Fetch all country-year rows for one WB indicator."""
    url = f"https://api.worldbank.org/v2/country/all/indicator/{indicator}"
    params = {"format": "json", "per_page": per_page, "date": "1990:2024"}
    for attempt in range(retries):
        try:
            r = requests.get(url, params=params, timeout=60)
            r.raise_for_status()
            data = r.json()
            if not isinstance(data, list) or len(data) < 2:
                print(f"  {indicator}: unexpected response")
                return pd.DataFrame()
            meta, rows = data[0], data[1]
            df = pd.DataFrame(rows)
            if df.empty:
                return df
            df["iso3"] = df["countryiso3code"]
            df["year"] = df["date"].astype(int)
            df = df[["iso3", "year", "value"]].dropna(subset=["iso3", "value"])
            # WB API returns iso3 as empty string for aggregates — drop those
            df = df[df["iso3"].str.len() == 3]
            print(f"  {indicator}: {len(df):,} rows, {df['iso3'].nunique()} countries "
                  f"(pages reported: {meta.get('pages', '?')})")
            return df
        except Exception as e:
            print(f"  {indicator}: attempt {attempt+1} failed ({e}); retrying...")
            time.sleep(3)
    return pd.DataFrame()


frames = []
print("Pulling from World Bank WDI:")
for code, name in INDICATORS.items():
    df = fetch(code)
    if df.empty:
        continue
    df = df.rename(columns={"value": name})
    frames.append(df)

if not frames:
    raise SystemExit("No indicators fetched — WB API unreachable?")

# Merge indicators on (iso3, year)
merged = frames[0]
for df in frames[1:]:
    merged = merged.merge(df, on=["iso3", "year"], how="outer")

# Ensure numeric
for col in merged.columns:
    if col in ("iso3", "year"):
        continue
    merged[col] = pd.to_numeric(merged[col], errors="coerce")

merged = merged.sort_values(["iso3", "year"]).reset_index(drop=True)

os.makedirs("data/external", exist_ok=True)
out = "data/external/WB_WDI_Covariates.csv"
merged.to_csv(out, index=False)
print()
print(f"Saved: {out}")
print(f"  Rows: {len(merged):,}, Countries: {merged['iso3'].nunique()}, "
      f"Years: {int(merged['year'].min())}-{int(merged['year'].max())}")
print("  Non-null counts per indicator:")
for col in merged.columns:
    if col in ("iso3", "year"):
        continue
    print(f"    {col}: {merged[col].notna().sum():,}")
