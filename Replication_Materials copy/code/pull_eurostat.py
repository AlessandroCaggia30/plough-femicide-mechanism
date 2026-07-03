"""
Pull Eurostat crim_hom_soff (intentional homicide victims) filtered to:
  iccs   = ICCS0101 (intentional homicide)
  leg_stat = VICT   (victims)
  sex    = F
  unit   = P_HTHAB  (per 100,000 inhabitants)  -- fallback: NR (counts)

Output: data/external/Eurostat_Female_Homicide.csv
"""

import os
import warnings
import requests
import pandas as pd

warnings.filterwarnings("ignore")
BASE = "/Users/Alessandro/Desktop/people/Alessandro/website/Working paper - crime/code/crime group project/Replication_Materials copy"
os.chdir(BASE)


def fetch_jsonstat(dataset, filters):
    q = "&".join([f"{k}={v}" for k, v in filters.items()])
    url = (f"https://ec.europa.eu/eurostat/api/dissemination/statistics/1.0/data/"
           f"{dataset}?format=JSON&lang=EN&{q}")
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    return r.json()


def jsonstat_to_df(j):
    """Decode JSON-stat 2.0 to long DataFrame."""
    dims = j["id"]
    sizes = j["size"]
    values = j["value"]  # dict {index: value}
    dim_meta = {d: j["dimension"][d]["category"] for d in dims}

    # Build index → coordinate mapping
    # JSON-stat linearises with the LAST dim varying fastest
    strides = [1]
    for s in reversed(sizes[1:]):
        strides.append(strides[-1] * s)
    strides = list(reversed(strides))

    # Map each dimension index to its ordered list of labels
    ordered_labels = []
    for d in dims:
        idx = dim_meta[d]["index"]
        # idx can be dict {code: order} or list [codes]
        if isinstance(idx, dict):
            labels = [None] * len(idx)
            for code, pos in idx.items():
                labels[pos] = code
        else:
            labels = idx
        ordered_labels.append(labels)

    records = []
    for k, v in values.items():
        i = int(k)
        coords = []
        for d, stride, labels in zip(dims, strides, ordered_labels):
            pos = i // stride
            i = i % stride
            coords.append(labels[pos])
        records.append(dict(zip(dims, coords)) | {"value": v})
    return pd.DataFrame(records)


# Pull rates first
print("Fetching Eurostat crim_hom_soff (rates per 100k, victims, female)...")
try:
    j = fetch_jsonstat("crim_hom_soff", {
        "iccs": "ICCS0101", "leg_stat": "PER_VICT", "sex": "F", "unit": "P_HTHAB",
    })
    df = jsonstat_to_df(j)
    df = df.rename(columns={"geo": "eurostat_geo", "time": "year", "value": "fem_hom_rate_eurostat"})
    df["year"] = df["year"].astype(int)
    # Keep only what we need
    df = df[["eurostat_geo", "year", "fem_hom_rate_eurostat"]]
    df = df.dropna(subset=["fem_hom_rate_eurostat"])
    print(f"  Rows: {len(df):,}, geo codes: {df['eurostat_geo'].nunique()}, "
          f"years: {df['year'].min()}-{df['year'].max()}")
except Exception as e:
    print(f"Error: {e}")
    df = pd.DataFrame()

# Map Eurostat geo (mostly ISO2, with UK/EL exceptions) to ISO3
GEO_TO_ISO3 = {
    "AT": "AUT", "BE": "BEL", "BG": "BGR", "HR": "HRV", "CY": "CYP", "CZ": "CZE",
    "DK": "DNK", "EE": "EST", "FI": "FIN", "FR": "FRA", "DE": "DEU", "EL": "GRC",
    "HU": "HUN", "IE": "IRL", "IT": "ITA", "LV": "LVA", "LT": "LTU", "LU": "LUX",
    "MT": "MLT", "NL": "NLD", "PL": "POL", "PT": "PRT", "RO": "ROU", "SK": "SVK",
    "SI": "SVN", "ES": "ESP", "SE": "SWE", "UK": "GBR", "IS": "ISL", "LI": "LIE",
    "NO": "NOR", "CH": "CHE", "TR": "TUR", "AL": "ALB", "BA": "BIH", "MK": "MKD",
    "ME": "MNE", "RS": "SRB", "XK": "XKX", "GE": "GEO", "MD": "MDA", "UA": "UKR",
}
if not df.empty:
    df["iso3"] = df["eurostat_geo"].map(GEO_TO_ISO3)
    kept = df.dropna(subset=["iso3"]).copy()
    kept = kept.groupby(["iso3", "year"], as_index=False)["fem_hom_rate_eurostat"].mean()
    os.makedirs("data/external", exist_ok=True)
    out = "data/external/Eurostat_Female_Homicide.csv"
    kept.to_csv(out, index=False)
    print(f"Saved: {out} ({len(kept):,} rows, {kept['iso3'].nunique()} countries)")
