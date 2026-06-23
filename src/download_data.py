"""Download EPA AQS annual concentration files and Census ACS 5-year estimates.

Outputs are cached under ``raw_data/aqs/`` and ``raw_data/acs/``. Idempotent:
files already present on disk are not re-downloaded.
"""
from __future__ import annotations

import io
import zipfile
from pathlib import Path

import pandas as pd
import requests

from paths import RAW_DIR

AQS_BASE = "https://aqs.epa.gov/aqsweb/airdata"
CENSUS_API = "https://api.census.gov/data"

YEARS = range(2000, 2024)
PARAM_CODES = {
    "PM2.5": "88101",
    "O3": "44201",
    "NO2": "42602",
    "SO2": "42401",
    "CO": "42101",
}
# B19013 = direct median household income (income axis); B03002 = race x
# Hispanic/Latino origin (population + non-White share for the race axis).
ACS_TABLES = ("B19013", "B03002")


def download_aqs(year: int, out_dir: Path) -> Path:
    fname = f"annual_conc_by_monitor_{year}.zip"
    out = out_dir / fname
    if out.exists():
        return out
    url = f"{AQS_BASE}/{fname}"
    resp = requests.get(url, timeout=120)
    resp.raise_for_status()
    out.write_bytes(resp.content)
    return out


def parse_aqs_zip(path: Path) -> pd.DataFrame:
    with zipfile.ZipFile(path) as zf:
        name = next(n for n in zf.namelist() if n.endswith(".csv"))
        with zf.open(name) as fh:
            return pd.read_csv(fh, low_memory=False)


def download_acs_year(year: int, table: str, api_key: str | None) -> pd.DataFrame:
    params = {"get": f"group({table})", "for": "county:*"}
    if api_key:
        params["key"] = api_key
    url = f"{CENSUS_API}/{year}/acs/acs5"
    resp = requests.get(url, params=params, timeout=180)
    resp.raise_for_status()
    rows = resp.json()
    return pd.DataFrame(rows[1:], columns=rows[0])


def main() -> None:
    aqs_dir = RAW_DIR / "aqs"
    acs_dir = RAW_DIR / "acs"
    aqs_dir.mkdir(parents=True, exist_ok=True)
    acs_dir.mkdir(parents=True, exist_ok=True)

    for year in YEARS:
        download_aqs(year, aqs_dir)

    import os
    api_key = os.environ.get("CENSUS_API_KEY")
    for year in (2009, 2014, 2019, 2023):
        for table in ACS_TABLES:
            out = acs_dir / f"acs5_{year}_{table}.csv"
            if out.exists():
                continue
            df = download_acs_year(year, table, api_key)
            df.to_csv(out, index=False)


if __name__ == "__main__":
    main()
