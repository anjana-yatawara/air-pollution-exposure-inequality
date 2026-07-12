"""Cross-state mean RII and |MGR| temporal trends with Newey-West HAC standard errors.

Reads ``data/primary_panel.csv``; for each pollutant computes the cross-state
mean RII and mean |MGR| in each calendar year; fits an OLS slope on year with
Newey-West HAC standard errors at lag 3. Outputs the slope, HAC standard error,
HAC p-value, and the period means for 2000-2005 and 2018-2023.

Also computes the monitor-equipped PM2.5 subset trends (series
``PM2.5_monitor``, from ``data/monitor_only_panel.csv``) and the signed
full-county PM2.5 MGR trend (series ``PM2.5_signed_MGR``), both quoted in the
manuscript.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.api as sm

from paths import MONITOR_ONLY_PANEL, POLLUTANTS, PRIMARY_PANEL, TEMPORAL_TRENDS

HAC_LAG = 3


def trend_with_hac(years: np.ndarray, values: np.ndarray) -> dict:
    valid = ~np.isnan(values)
    if valid.sum() < 5:
        return {"slope": np.nan, "se_hac": np.nan, "p_hac": np.nan,
                "n_years": int(valid.sum())}
    X = sm.add_constant(years[valid].astype(float))
    model = sm.OLS(values[valid], X).fit(cov_type="HAC", cov_kwds={"maxlags": HAC_LAG})
    return {
        "slope": float(model.params[1]),
        "se_hac": float(model.bse[1]),
        "p_hac": float(model.pvalues[1]),
        "n_years": int(valid.sum()),
    }


def main() -> None:
    df = pd.read_csv(PRIMARY_PANEL, dtype={"state_fips": str})
    df["abs_MGR"] = df["MGR"].abs()
    mon = pd.read_csv(MONITOR_ONLY_PANEL, dtype={"state_fips": str})
    mon["abs_MGR"] = mon["MGR"].abs()
    mon["pollutant"] = "PM2.5_monitor"

    rows = []
    subsets = [(p, df.loc[df["pollutant"] == p], ("RII", "abs_MGR")) for p in POLLUTANTS]
    subsets.append(("PM2.5_monitor", mon, ("RII", "abs_MGR")))
    subsets.append(("PM2.5_signed_MGR", df.loc[df["pollutant"] == "PM2.5"], ("MGR",)))
    for pollutant, sub, outcomes in subsets:
        for outcome in outcomes:
            yearly = sub.groupby("year")[outcome].mean().sort_index()
            years = yearly.index.to_numpy()
            values = yearly.to_numpy(dtype=float)
            res = trend_with_hac(years, values)
            p1 = float(yearly.loc[2000:2005].mean()) if (yearly.index >= 2000).any() else np.nan
            p2 = float(yearly.loc[2018:2023].mean()) if (yearly.index >= 2018).any() else np.nan
            rows.append({
                "pollutant": pollutant,
                "outcome": outcome,
                **res,
                "period_mean_2000_2005": p1,
                "period_mean_2018_2023": p2,
            })

    pd.DataFrame(rows).to_csv(TEMPORAL_TRENDS, index=False)


if __name__ == "__main__":
    main()
