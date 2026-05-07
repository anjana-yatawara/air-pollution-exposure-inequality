"""Compute the Within-Stratum Slope Heterogeneity (WSSH) on each state-pollutant-year.

Reads ``data/analysis_ready.csv``, restricts to monitor-equipped county
observations (PM2.5 included only where measurement_source == "monitor")
because WSSH measures within-stratum gradient heterogeneity that is most
meaningful when concentrations come from independent point measurements
rather than from spatially smoothed satellite estimates. For each
state-pollutant-year with at least three counties in two or more strata,
computes:

  - within-stratum Spearman rank correlations of concentration with income
  - the standard deviation of those correlations across the partition

Appends WSSH and the within-stratum sign-flip indicator to the existing
``data/primary_panel.csv``.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from compute_metrics import J
from paths import ANALYSIS_READY, POLLUTANTS, PRIMARY_PANEL

MIN_COUNTIES_PER_STRATUM_FOR_RHO = 3


def wssh_for_panel(c: np.ndarray, inc: np.ndarray, strata: np.ndarray) -> tuple:
    rhos = []
    for k in range(J):
        idx = strata == (k + 1)
        if idx.sum() < MIN_COUNTIES_PER_STRATUM_FOR_RHO:
            continue
        sub_c, sub_inc = c[idx], inc[idx]
        if len(set(sub_c)) < 2 or len(set(sub_inc)) < 2:
            continue
        rho, _ = spearmanr(sub_inc, sub_c)
        if not np.isnan(rho):
            rhos.append(rho)
    if len(rhos) < 2:
        return float("nan"), False
    rhos = np.asarray(rhos)
    wssh = float(np.std(rhos, ddof=0))
    sign_flip = bool((rhos.max() > 0) and (rhos.min() < 0))
    return wssh, sign_flip


def main() -> None:
    df = pd.read_csv(ANALYSIS_READY, dtype={"state_fips": str, "county_fips": str})
    primary = pd.read_csv(PRIMARY_PANEL, dtype={"state_fips": str})
    if "WSSH" in primary.columns:
        primary = primary.drop(columns=["WSSH", "sign_flip"], errors="ignore")

    rows = []
    for pollutant in POLLUTANTS:
        sub = df.loc[df["pollutant"] == pollutant].dropna(
            subset=["concentration", "median_household_income", "income_stratum"])
        if "measurement_source" in sub.columns:
            sub = sub.loc[sub["measurement_source"] == "monitor"]
        for (state_fips, year), state_year in sub.groupby(["state_fips", "year"]):
            c = state_year["concentration"].to_numpy(dtype=float)
            inc = state_year["median_household_income"].to_numpy(dtype=float)
            s = state_year["income_stratum"].to_numpy(dtype=int)
            valid = ~np.isnan(c) & ~np.isnan(inc)
            if valid.sum() < 6:
                continue
            wssh, sign_flip = wssh_for_panel(c[valid], inc[valid], s[valid])
            if np.isnan(wssh):
                continue
            rows.append({
                "state_fips": state_fips,
                "year": int(year),
                "pollutant": pollutant,
                "WSSH": wssh,
                "sign_flip": sign_flip,
            })

    wssh_df = pd.DataFrame(rows)
    merged = primary.merge(wssh_df, on=["state_fips", "year", "pollutant"], how="left")
    merged.to_csv(PRIMARY_PANEL, index=False)


if __name__ == "__main__":
    main()
