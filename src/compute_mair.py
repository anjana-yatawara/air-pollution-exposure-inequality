"""Verify the J = 3 row of ``data/mair_generalization.csv``.

At J = 3 the Mean Absolute Interior Residual (MAIR) reduces to |MGR|, which is
already in ``data/primary_panel.csv``. This script regenerates the J = 3
row of ``data/mair_generalization.csv`` from the primary panel and merges it
with the precomputed J = 4 and J = 5 rows.

The J = 4 and J = 5 rows are taken as-is from the committed CSV: those
partitions (25/50/75 and 20/40/60/80) require a separate stratification of
the full state county set that is not part of the J = 3 ``analysis_ready.csv``
schema. Reproducing them from raw data requires running ``download_data.py``
followed by the partition-resolution sensitivity step described in
``docs/metric_definitions.md``.
"""
from __future__ import annotations

import pandas as pd

from paths import MAIR_TABLE, POLLUTANTS, PRIMARY_PANEL

THRESHOLD = 0.02


def main() -> None:
    primary = pd.read_csv(PRIMARY_PANEL, dtype={"state_fips": str})
    primary["abs_MGR"] = primary["MGR"].abs()

    j3_rows = []
    for pollutant in POLLUTANTS:
        sub = primary.loc[primary["pollutant"] == pollutant, "abs_MGR"].dropna()
        if sub.empty:
            continue
        j3_rows.append({
            "pollutant": pollutant,
            "J": 3,
            "n_panels": int(len(sub)),
            "mean_MAIR": float(sub.mean()),
            "frac_exceeding_threshold": float((sub > THRESHOLD).mean()),
        })

    if MAIR_TABLE.exists():
        existing = pd.read_csv(MAIR_TABLE)
        higher_J = existing.loc[existing["J"].isin([4, 5])]
        out = pd.concat([pd.DataFrame(j3_rows), higher_J], ignore_index=True)
    else:
        out = pd.DataFrame(j3_rows)

    out = out.sort_values(["pollutant", "J"]).reset_index(drop=True)
    out.to_csv(MAIR_TABLE, index=False)


if __name__ == "__main__":
    main()
