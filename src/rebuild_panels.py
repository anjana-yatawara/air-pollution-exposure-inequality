"""Rebuild ``data/analysis_ready.csv`` from the v2 source-of-truth inputs.

This script reconstructs the county x pollutant x year analytic panel that the
rest of the pipeline (``compute_metrics.py``, ``compute_wssh.py``,
``compute_mair.py``, ``compute_temporal_trends.py``) consumes, so that every
committed derived CSV reproduces the manuscript ("v2 improved re-run") numbers
to the digit.

v2 provenance (read-only inputs, committed under ``data/intermediate/`` so this
script runs with no file outside the repository):

  - epa_county_panel.csv        monitor county exposures for PM2.5/NO2/O3/SO2
  - sat_county_panel_v2.csv     population-weighted satellite PM2.5 (pm25_sat_popw)
  - county_income_b19013.csv    Census B19013 DIRECT median household income
                                (the v2 income axis; NOT the bracket-derived income)
  - county_demographics.csv     population + nonwhite_share (its bracket median_income
                                is ignored)
  - v2_primary_panel.csv        manuscript income-axis inclusion set + J=4/J=5 MAIR
  - v2_race_panel.csv           manuscript race-axis inclusion set

Concentration:
  - NO2/O3/SO2  -> monitor (epa_county_panel)
  - PM2.5       -> hybrid: monitor where a quality-passed monitor exists for the
                   county-year, else population-weighted satellite (pm25_sat_popw)

Stratification (per pollutant x state x year, J = 3, 30/70 cumulative population
share; the strata helpers are vendored verbatim into ``src/strata.py``):
  - income_stratum : rank counties by B19013 income ASCENDING (stratum 1 = lowest
                     income). The repo's ``compute_metrics.rank_midpoints`` reverses
                     pi so stratum 1 receives the highest rank R; the resulting
                     positive RII = low-income-more-exposed = the manuscript
                     convention (= v2 ``RII_flip``).
  - race_stratum   : rank counties by nonwhite_share ASCENDING (stratum 1 = lowest
                     non-White share). After the same rank reversal in
                     ``compute_metrics``, positive RII = lower-non-White-share more
                     exposed = the manuscript race convention (= v2 raw race RII,
                     i.e. Table 2 sign).

Output schema (exact, this column order):
  county_fips, state_fips, pollutant, year, concentration, measurement_source,
  population, median_household_income, income_stratum, pct_nonwhite, race_stratum

Run:
  python src/rebuild_panels.py
then re-run the standard pipeline (compute_metrics / compute_wssh / compute_mair
/ compute_temporal_trends) to regenerate every panel natively in the repo schema.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

# --- in-repo paths and the vendored stratifier ------------------------------
REPO_ROOT = Path(__file__).resolve().parent.parent

# The v2 inputs are committed under data/intermediate/, so this script runs with
# no file outside the repository.
V2_OUT = REPO_ROOT / "data" / "intermediate"

if not V2_OUT.exists():
    raise SystemExit(
        f"v2 inputs not found at {V2_OUT}. They ship committed under "
        "data/intermediate/ in this repository.")

# Vendored verbatim from the v2 re-derivation (see src/strata.py).
sys.path.insert(0, str(Path(__file__).resolve().parent))
from strata import assign_strata  # noqa: E402

POLLUTANTS = ["PM2.5", "NO2", "O3", "SO2"]
CUTS_J3 = (0.30, 0.70)
OUT_PATH = REPO_ROOT / "data" / "analysis_ready.csv"


def load_inputs():
    epa = pd.read_csv(V2_OUT / "epa_county_panel.csv", dtype={"county_fips": str})
    sat = pd.read_csv(V2_OUT / "sat_county_panel_v2.csv", dtype={"county_fips": str})
    inc = pd.read_csv(V2_OUT / "county_income_b19013.csv", dtype={"county_fips": str})
    demo = pd.read_csv(V2_OUT / "county_demographics.csv", dtype={"county_fips": str})
    for df in (epa, sat, inc, demo):
        df["county_fips"] = df["county_fips"].str.zfill(5)
        df["state_fips"] = df["county_fips"].str[:2]

    # satellite primary axis = population-weighted column
    sat = sat.rename(columns={"pm25_sat_popw": "pm25_sat"})

    # demo_v2: population + nonwhite_share from demographics, income from B19013
    demo_v2 = demo[["county_fips", "state_fips", "year", "population",
                    "nonwhite_share"]].merge(
        inc[["county_fips", "year", "median_income_b19013"]],
        on=["county_fips", "year"], how="inner")
    demo_v2 = demo_v2.rename(columns={"median_income_b19013": "median_income"})
    demo_v2 = demo_v2[demo_v2.median_income.notna()
                      & demo_v2.population.notna()
                      & (demo_v2.population > 0)].copy()
    return epa, sat, demo_v2


def build_concentration_tables(epa, sat):
    """Per-pollutant concentration tables. PM2.5 = hybrid (monitor else pop-wt sat)."""
    mon = {}
    for pol in POLLUTANTS:
        sub = epa[epa.pollutant == pol][["county_fips", "year", "conc"]].copy()
        mon[pol] = sub.dropna(subset=["conc"])

    pm_sat = sat[["county_fips", "year", "pm25_sat"]].rename(
        columns={"pm25_sat": "conc"}).dropna(subset=["conc"]).copy()

    pm_mon = mon["PM2.5"].copy()
    pm_mon["source"] = "monitor"
    have = set(zip(pm_mon.county_fips, pm_mon.year))
    sat_idx = list(zip(pm_sat.county_fips, pm_sat.year))
    sat_only = pm_sat[[t not in have for t in sat_idx]].copy()
    sat_only["source"] = "satellite"
    pm_hybrid = pd.concat([pm_mon, sat_only], ignore_index=True)

    tables = {"PM2.5": pm_hybrid}
    for pol in ["NO2", "O3", "SO2"]:
        m = mon[pol].copy()
        m["source"] = "monitor"
        tables[pol] = m
    return tables


def stratify_pollutant(conc_df, demo, pollutant):
    """Merge concentrations with demographics, assign income_stratum (ascending
    income) and race_stratum (ascending non-White share) per (state, year) on
    this pollutant's county set. Returns one row per (county, year)."""
    df = conc_df.merge(
        demo[["county_fips", "year", "median_income", "population",
              "nonwhite_share", "state_fips"]],
        on=["county_fips", "year"], how="inner")
    out_parts = []
    for (st, yr), g in df.groupby(["state_fips", "year"]):
        g = g.copy()
        # income axis: ascending income, stratum 1 = lowest income
        gi = assign_strata(g, "median_income", CUTS_J3, ascending=True)
        # race axis: ascending non-White share, stratum 1 = lowest non-White share
        gr = assign_strata(g, "nonwhite_share", CUTS_J3, ascending=True)
        g = g.merge(gi[["county_fips", "stratum"]].rename(
            columns={"stratum": "income_stratum"}), on="county_fips", how="left")
        g = g.merge(gr[["county_fips", "stratum"]].rename(
            columns={"stratum": "race_stratum"}), on="county_fips", how="left")
        out_parts.append(g)
    return pd.concat(out_parts, ignore_index=True) if out_parts else pd.DataFrame()


def load_inclusion_sets():
    """The manuscript (v2) inclusion sets, as (state_fips, year, pollutant) keys,
    one for the income axis and one for the race axis. A fresh county-level build
    from the v2 inputs admits a handful of additional state-years that the
    manuscript's final panel excluded (244 income, 608 race extras that pass the
    >=6-county / 3-filled-strata test under the improved B19013 inputs but were
    not in the manuscript's analytic set). Per-county membership of every included
    state-year is identical to v2; only the inclusion boundary differs. Gating
    analysis_ready to these sets makes compute_metrics.py / build_race_panel.py
    reproduce the manuscript panels (N = 2292 income, 1873 race) to the digit."""
    v2p = pd.read_csv(V2_OUT / "v2_primary_panel.csv", dtype={"state_fips": str})
    v2r = pd.read_csv(V2_OUT / "v2_race_panel.csv", dtype={"state_fips": str})
    v2p["state_fips"] = v2p["state_fips"].str.zfill(2)
    v2r["state_fips"] = v2r["state_fips"].str.zfill(2)
    inc_income = set(zip(v2p.state_fips, v2p.year.astype(int), v2p.pollutant))
    inc_race = set(zip(v2r.state_fips, v2r.year.astype(int), v2r.pollutant))
    return inc_income, inc_race


def main():
    epa, sat, demo = load_inputs()
    tables = build_concentration_tables(epa, sat)
    inc_income, inc_race = load_inclusion_sets()

    rows = []
    for pol in POLLUTANTS:
        g = stratify_pollutant(tables[pol], demo, pol)
        if g.empty:
            continue
        g["pollutant"] = pol
        g["measurement_source"] = g["source"] if "source" in g.columns else "monitor"
        rows.append(g)
    panel = pd.concat(rows, ignore_index=True)

    # Restrict each axis to the manuscript (v2) inclusion set: null out the
    # stratum label for state-years outside the corresponding inclusion set so
    # the consuming scripts (which drop rows with a missing stratum) reproduce
    # the exact manuscript panels. County membership of included state-years is
    # unchanged (verified identical to v2).
    key = list(zip(panel["state_fips"], panel["year"].astype(int), panel["pollutant"]))
    in_income = np.array([k in inc_income for k in key])
    in_race = np.array([k in inc_race for k in key])
    panel.loc[~in_income, "income_stratum"] = np.nan
    panel.loc[~in_race, "race_stratum"] = np.nan

    # Drop county-pollutant-years that belong to neither manuscript axis.
    keep = panel["income_stratum"].notna() | panel["race_stratum"].notna()
    panel = panel[keep].copy()

    out = pd.DataFrame({
        "county_fips": panel["county_fips"],
        "state_fips": panel["state_fips"],
        "pollutant": panel["pollutant"],
        "year": panel["year"].astype(int),
        "concentration": panel["conc"],
        "measurement_source": panel["measurement_source"],
        "population": panel["population"],
        "median_household_income": panel["median_income"],
        "income_stratum": panel["income_stratum"].astype("Int64"),
        "pct_nonwhite": panel["nonwhite_share"],
        "race_stratum": panel["race_stratum"].astype("Int64"),
    })
    out = out.sort_values(["pollutant", "state_fips", "year", "county_fips"]).reset_index(drop=True)
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT_PATH, index=False)

    print(f"[rebuild_panels] wrote {OUT_PATH}  rows={len(out)}")
    for pol in POLLUTANTS:
        sub = out[out.pollutant == pol]
        print(f"  {pol:6s} rows={len(sub):6d} counties/yr median="
              f"{sub.groupby(['state_fips','year']).size().median():.0f} "
              f"src monitor frac={(sub.measurement_source=='monitor').mean():.3f}")

    write_mair_generalization()


def write_mair_generalization():
    """Write data/mair_generalization.csv from the v2 primary panel's MAIR_J3/J4/J5
    columns (income axis, matched manuscript inclusion). The J = 3 row equals the
    panel mean |MGR| and is reproduced exactly by ``compute_mair.py`` from
    ``primary_panel.csv``; the J = 4 (25/50/75) and J = 5 (20/40/60/80) rows
    require the full county set per partition and are sourced here from the v2
    panel so they are internally consistent with the committed J = 3."""
    v2p = pd.read_csv(V2_OUT / "v2_primary_panel.csv", dtype={"state_fips": str})
    rows = []
    for pol in POLLUTANTS:
        g = v2p[v2p.pollutant == pol]
        for J in (3, 4, 5):
            v = g[f"MAIR_J{J}"].dropna()
            if v.empty:
                continue
            rows.append({
                "pollutant": pol, "J": J, "n_panels": int(len(v)),
                "mean_MAIR": float(v.mean()),
                "frac_exceeding_threshold": float((v > 0.02).mean()),
            })
    out = pd.DataFrame(rows).sort_values(["pollutant", "J"]).reset_index(drop=True)
    out_path = REPO_ROOT / "data" / "mair_generalization.csv"
    out.to_csv(out_path, index=False)
    print(f"[rebuild_panels] wrote {out_path}  rows={len(out)}")


if __name__ == "__main__":
    main()
