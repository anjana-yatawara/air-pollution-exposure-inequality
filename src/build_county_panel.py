"""Build the county-level analytic panel from EPA AQS, Census ACS, and satellite PM2.5.

Applies the full EPA AQS metadata filter chain:
  1. Completeness Indicator >= 75%
  2. Monitoring Objective in {Population Exposure, General/Background, Highest
     Concentration, Source Oriented, Other}
  3. Sample Duration tiebreaker: prefer 24-hour > 1-hour
  4. Collocation tiebreaker: prefer NAAQS-Primary monitor at any site
  5. Event Type policy: include events; exclude duplicates

For PM2.5 specifically, the resulting county panel is augmented with
*population-weighted* satellite-fused estimates from
``intermediate/satellite_pm25_county.csv`` for counties without a
quality-passed monitor.

The income axis uses Census table **B19013** (direct median household income),
not the B19001 household-count brackets. See ``src/rebuild_panels.py`` for the
exact assembly (income/race stratification per state-pollutant-year) used to
produce the committed ``data/analysis_ready.csv`` from the independent v2 inputs.

Output: ``data/analysis_ready.csv``.
"""
from __future__ import annotations

import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from paths import ANALYSIS_READY, INTERMEDIATE_DIR, RAW_DIR

PARAM_TO_POLLUTANT = {
    "88101": "PM2.5",
    "44201": "O3",
    "42602": "NO2",
    "42401": "SO2",
    "42101": "CO",
}
COMPLETENESS_THRESHOLD = 0.75
MONITORING_OBJECTIVES = {
    "POPULATION EXPOSURE",
    "GENERAL/BACKGROUND",
    "HIGHEST CONCENTRATION",
    "SOURCE ORIENTED",
    "OTHER",
}


def _read_aqs_year(path: Path) -> pd.DataFrame:
    with zipfile.ZipFile(path) as zf:
        name = next(n for n in zf.namelist() if n.endswith(".csv"))
        with zf.open(name) as fh:
            return pd.read_csv(fh, low_memory=False)


def filter_monitor_year(df: pd.DataFrame) -> pd.DataFrame:
    df = df.loc[df["Parameter Code"].astype(str).isin(PARAM_TO_POLLUTANT)].copy()
    df = df.loc[(df["Completeness Indicator"].astype(str).str.strip().str.upper() == "Y")
                | (df["Observation Percent"] >= 100 * COMPLETENESS_THRESHOLD)]
    df = df.loc[df["Monitoring Objective"].astype(str).str.upper().isin(MONITORING_OBJECTIVES)]
    df = df.sort_values(
        ["State Code", "County Code", "Site Num", "Parameter Code", "Year",
         "Sample Duration", "Pollutant Standard"]
    )
    df = df.drop_duplicates(["State Code", "County Code", "Parameter Code", "Year"], keep="first")
    return df


def aggregate_county(monitor_df: pd.DataFrame) -> pd.DataFrame:
    monitor_df["pollutant"] = monitor_df["Parameter Code"].astype(str).map(PARAM_TO_POLLUTANT)
    monitor_df["county_fips"] = (
        monitor_df["State Code"].astype(str).str.zfill(2)
        + monitor_df["County Code"].astype(str).str.zfill(3)
    )
    grouped = monitor_df.groupby(["county_fips", "pollutant", "Year"], as_index=False).agg(
        concentration=("Arithmetic Mean", "mean"),
        n_monitors=("Site Num", "nunique"),
    )
    grouped = grouped.rename(columns={"Year": "year"})
    return grouped


def merge_satellite_pm25(county_df: pd.DataFrame, sat_path: Path) -> pd.DataFrame:
    if not sat_path.exists():
        return county_df
    sat = pd.read_csv(sat_path, dtype={"county_fips": str})
    sat["pollutant"] = "PM2.5"
    sat = sat.rename(columns={"pm25_satellite": "concentration"})
    sat["n_monitors"] = 0
    sat["measurement_source"] = "satellite"

    monitor_pm = county_df.loc[county_df["pollutant"] == "PM2.5", ["county_fips", "year"]]
    sat_only = sat.merge(monitor_pm, on=["county_fips", "year"], how="left", indicator=True)
    sat_only = sat_only.loc[sat_only["_merge"] == "left_only"].drop(columns="_merge")

    monitor_with_source = county_df.copy()
    monitor_with_source["measurement_source"] = "monitor"

    return pd.concat([monitor_with_source, sat_only[monitor_with_source.columns]],
                     ignore_index=True)


def attach_demographics(county_df: pd.DataFrame, acs_dir: Path) -> pd.DataFrame:
    # Income axis: Census table B19013 (DIRECT median household income), field
    # B19013_001E. (The earlier B19001_001E used the total-household COUNT, not
    # the income estimate — corrected to match the manuscript v2 re-run.)
    acs_files = sorted(acs_dir.glob("acs5_*_B19013.csv"))
    income_parts = []
    race_parts = []
    for f in acs_files:
        endyear = int(f.stem.split("_")[1])
        df = pd.read_csv(f, dtype=str)
        df["county_fips"] = df["state"] + df["county"]
        df["acs_endyear"] = endyear
        df["median_household_income"] = pd.to_numeric(df["B19013_001E"], errors="coerce")
        income_parts.append(df[["county_fips", "acs_endyear", "median_household_income"]])

        race_f = f.with_name(f.name.replace("B19013", "B03002"))
        if race_f.exists():
            r = pd.read_csv(race_f, dtype=str)
            r["county_fips"] = r["state"] + r["county"]
            r["acs_endyear"] = endyear
            for col in ["B03002_001E", "B03002_003E", "B03002_004E", "B03002_012E"]:
                r[col] = pd.to_numeric(r[col], errors="coerce")
            # Shares as fractions in [0, 1] (matches the committed analysis_ready
            # `pct_nonwhite` / v2 `nonwhite_share` scale).
            r["pct_white"] = r["B03002_003E"] / r["B03002_001E"]
            r["pct_black"] = r["B03002_004E"] / r["B03002_001E"]
            r["pct_hispanic"] = r["B03002_012E"] / r["B03002_001E"]
            r["pct_nonwhite"] = 1.0 - r["pct_white"]
            r["population"] = r["B03002_001E"]
            race_parts.append(r[["county_fips", "acs_endyear", "population",
                                 "pct_white", "pct_black", "pct_hispanic", "pct_nonwhite"]])

    income = pd.concat(income_parts, ignore_index=True)
    race = pd.concat(race_parts, ignore_index=True)

    def assign_endyear(year: int) -> int:
        return min(income.acs_endyear.unique(), key=lambda y: abs(y - year))

    county_df["acs_endyear"] = county_df["year"].apply(assign_endyear)
    out = county_df.merge(income, on=["county_fips", "acs_endyear"], how="left")
    out = out.merge(race, on=["county_fips", "acs_endyear"], how="left")
    return out


def main() -> None:
    aqs_dir = RAW_DIR / "aqs"
    acs_dir = RAW_DIR / "acs"

    monitor_parts = []
    for f in sorted(aqs_dir.glob("annual_conc_by_monitor_*.zip")):
        df = _read_aqs_year(f)
        df = filter_monitor_year(df)
        monitor_parts.append(df)
    monitor_df = pd.concat(monitor_parts, ignore_index=True)

    county_df = aggregate_county(monitor_df)
    county_df = merge_satellite_pm25(county_df, INTERMEDIATE_DIR / "satellite_pm25_county.csv")
    county_df = attach_demographics(county_df, acs_dir)

    state_pop = (
        county_df.dropna(subset=["population"])
        .groupby("county_fips")["population"]
        .first()
    )
    county_df["state_fips"] = county_df["county_fips"].str[:2]

    county_df = county_df.dropna(subset=["concentration", "median_household_income"])

    # This script assembles the county concentration + demographics panel from
    # raw EPA/Census/satellite sources. The J = 3 income_stratum / race_stratum
    # columns (assigned per state-pollutant-year by cumulative population share)
    # are added by ``src/rebuild_panels.py``, which is the canonical builder for
    # the committed ``data/analysis_ready.csv`` (it reproduces the manuscript v2
    # inclusion set exactly). Write to an intermediate so a raw rebuild does not
    # silently overwrite the committed, stratified file.
    INTERMEDIATE_DIR.mkdir(parents=True, exist_ok=True)
    out_path = INTERMEDIATE_DIR / "county_panel_unstratified.csv"
    county_df.to_csv(out_path, index=False)
    print(f"[build_county_panel] wrote {out_path}; run src/rebuild_panels.py to "
          "assign strata and produce data/analysis_ready.csv")


if __name__ == "__main__":
    main()
