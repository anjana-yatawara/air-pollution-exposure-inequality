"""Aggregate the WUSTL ACAG V6.GL.03 satellite-fused PM2.5 raster to county.

Reads NetCDF rasters from ``raw_data/satellite/`` and produces a CSV of
population-weighted county annual mean PM2.5 for 2000-2023.

The satellite product is downloaded separately from the NASA AWS Open Data
registry (``s3://surface-pm2-5-v6gl/``).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from paths import INTERMEDIATE_DIR, RAW_DIR

SATELLITE_DIR = RAW_DIR / "satellite"
COUNTY_GRID_FILE = RAW_DIR / "county_grid.parquet"


def aggregate_year(year: int, county_grid: pd.DataFrame) -> pd.DataFrame:
    import xarray as xr

    f = SATELLITE_DIR / f"V6GL03.HybridPM25.NorthAmerica.{year}01-{year}12.nc"
    ds = xr.open_dataset(f)
    raster = ds["PM25"].values

    rows = []
    for fips, group in county_grid.groupby("county_fips"):
        idx = (group["row"].values, group["col"].values)
        weights = group["population"].values
        values = raster[idx]
        valid = ~np.isnan(values) & (weights > 0)
        if valid.sum() == 0:
            continue
        mean = float(np.average(values[valid], weights=weights[valid]))
        rows.append({"county_fips": fips, "year": year, "pm25_satellite": mean})

    return pd.DataFrame(rows)


def main() -> None:
    INTERMEDIATE_DIR.mkdir(parents=True, exist_ok=True)
    county_grid = pd.read_parquet(COUNTY_GRID_FILE)

    parts = []
    for year in range(2000, 2024):
        parts.append(aggregate_year(year, county_grid))

    out = pd.concat(parts, ignore_index=True)
    out.to_csv(INTERMEDIATE_DIR / "satellite_pm25_county.csv", index=False)


if __name__ == "__main__":
    main()
