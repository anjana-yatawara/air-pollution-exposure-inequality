"""Build the race-stratified replication panel.

Uses the precomputed ``race_stratum`` column (counties stratified at the
state level by cumulative population share of county non-White population
share, 30/70 partition, J = 3). Writes ``data/race_stratified_panel.csv``.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from compute_metrics import (
    J,
    MIN_COUNTIES_TOTAL,
    bootstrap_ci,
    metrics_from_strata,
    stratum_means,
)
from paths import ANALYSIS_READY, POLLUTANTS, RACE_PANEL


def main() -> None:
    df = pd.read_csv(ANALYSIS_READY, dtype={"state_fips": str, "county_fips": str})

    rows = []
    for pollutant in POLLUTANTS:
        sub = df.loc[df["pollutant"] == pollutant].dropna(subset=["concentration", "race_stratum"])
        if pollutant != "PM2.5" and "measurement_source" in sub.columns:
            sub = sub.loc[sub["measurement_source"] == "monitor"]
        for (state_fips, year), state_year in sub.groupby(["state_fips", "year"]):
            c = state_year["concentration"].to_numpy(dtype=float)
            w = state_year["population"].to_numpy(dtype=float)
            s = state_year["race_stratum"].to_numpy(dtype=int)
            valid = ~np.isnan(c) & ~np.isnan(w) & (w > 0)
            if valid.sum() < MIN_COUNTIES_TOTAL:
                continue
            c, w, s = c[valid], w[valid], s[valid]
            if any((s == k + 1).sum() < 1 for k in range(J)):
                continue
            pi, mu, nc = stratum_means(c, w, s)
            # Drop only when the overall population-weighted mean is non-positive
            # (matches the manuscript inclusion rule); a single stratum may carry
            # a slightly negative mean at very low concentrations.
            if float(np.sum(pi * mu)) <= 0:
                continue
            metrics = metrics_from_strata(pi, mu)
            cis = bootstrap_ci(c, w, s)
            rows.append({
                "state_fips": state_fips,
                "year": int(year),
                "pollutant": pollutant,
                "n_counties": int(valid.sum()),
                "min_nc": int(nc.min()),
                **{f"pi_{k+1}": pi[k] for k in range(J)},
                **{f"mu_{k+1}": mu[k] for k in range(J)},
                **{f"nc_{k+1}": int(nc[k]) for k in range(J)},
                **metrics, **cis,
            })

    pd.DataFrame(rows).to_csv(RACE_PANEL, index=False)


if __name__ == "__main__":
    main()
