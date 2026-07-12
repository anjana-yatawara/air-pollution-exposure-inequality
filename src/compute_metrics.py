"""Compute the six between-stratum inequality metrics, the MGR, and bootstrap CIs.

Reads ``data/analysis_ready.csv``; uses the precomputed ``income_stratum``
column (counties stratified at the state level by cumulative population share
of county median household income, 30/70 partition, J = 3); computes
population-weighted stratum means; and computes:

  - SII, RII, RCI, between-group variance, the Theil T index, mean log
    deviation
  - the Middle-Group Residual (MGR)
  - the linear R-squared of the SII fit
  - 95% percentile bootstrap intervals for SII, RII, MGR by within-stratum
    county resampling with B = 1000 replicates
  - the Within-Stratum Slope Heterogeneity (WSSH) and its sign-flip indicator,
    computed on each panel's own county set (Spearman rho per stratum with at
    least 2 counties; population standard deviation across strata)

The PM2.5 monitor-only panel re-stratifies counties WITHIN the monitored
subset (30/70 cuts on median household income), matching the manuscript's
construction; see ``compute_panel(restratify=True)``.

Outputs:
  - ``data/primary_panel.csv``        the satellite-augmented PM2.5 panel and
                                      the monitor-equipped panels for NO2, O3, SO2
  - ``data/monitor_only_panel.csv``   the monitor-equipped PM2.5 counterpart
  - ``data/coverage.csv``             state coverage by pollutant
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from strata import assign_strata
from paths import (
    ANALYSIS_READY,
    COVERAGE_TABLE,
    MONITOR_ONLY_PANEL,
    POLLUTANTS,
    PRIMARY_PANEL,
)

J = 3
N_BOOT = 1000
MIN_COUNTIES_TOTAL = 6
MIN_BOOT_COUNTIES = 3
MIN_RHO_N = 2          # minimum counties in a stratum to compute its Spearman rho
CUTS_J3 = (0.30, 0.70)  # cumulative population-share cut points (30/70 partition)


def wssh_from_counties(conc: np.ndarray, income: np.ndarray, strata: np.ndarray) -> tuple:
    """Within-Stratum Slope Heterogeneity, manuscript construction.

    rho_g = Spearman correlation of county concentration with county income
    inside stratum g, computed when the stratum has at least MIN_RHO_N
    counties; WSSH = population standard deviation (ddof = 0) of the available
    rho_g; sign_flip is True when the rhos span both signs.
    """
    rhos = []
    for g in np.unique(strata):
        mask = strata == g
        if mask.sum() < MIN_RHO_N:
            continue
        sub_c, sub_i = conc[mask], income[mask]
        ok = ~np.isnan(sub_c) & ~np.isnan(sub_i)
        if ok.sum() < MIN_RHO_N or len(set(sub_c[ok])) < 2 or len(set(sub_i[ok])) < 2:
            continue
        rho, _ = spearmanr(sub_c[ok], sub_i[ok])
        if not np.isnan(rho):
            rhos.append(float(rho))
    if not rhos:
        return float("nan"), False
    vals = np.asarray(rhos, dtype=float)
    return float(np.std(vals, ddof=0)), bool(vals.min() < 0 and vals.max() > 0)


def rank_midpoints(pi: np.ndarray) -> np.ndarray:
    pi_rev = pi[::-1]
    R_rev = np.empty_like(pi_rev)
    cum = 0.0
    for g in range(len(pi_rev)):
        R_rev[g] = cum + pi_rev[g] / 2.0
        cum += pi_rev[g]
    return R_rev[::-1]


def stratum_means(
    concentrations: np.ndarray,
    weights: np.ndarray,
    strata: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    pi = np.zeros(J)
    mu = np.zeros(J)
    nc = np.zeros(J, dtype=int)
    total_w = weights.sum()
    for k in range(J):
        mask = strata == (k + 1)
        nc[k] = int(mask.sum())
        if mask.sum() > 0:
            pi[k] = weights[mask].sum() / total_w
            mu[k] = float(np.average(concentrations[mask], weights=weights[mask]))
    return pi, mu, nc


def metrics_from_strata(pi: np.ndarray, mu: np.ndarray) -> dict:
    mu_bar = float(np.sum(pi * mu))
    R = rank_midpoints(pi)
    R_bar = float(np.sum(pi * R))
    R_tilde = R - R_bar
    mu_tilde = mu - mu_bar
    var_R = float(np.sum(pi * R_tilde ** 2))
    if var_R <= 0:
        return {"mu_bar": mu_bar, "SII": np.nan, "RII": np.nan, "RCI": np.nan,
                "BGV": np.nan, "BGSD": np.nan, "Theil": np.nan, "MLD": np.nan,
                "MGR": np.nan, "R2_linear": np.nan, "Var_R": var_R}
    sii = float(np.sum(pi * R_tilde * mu_tilde) / var_R)
    rii = sii / mu_bar if mu_bar > 0 else np.nan

    rci = (2.0 / mu_bar) * float(np.sum(pi * (2 * R - 1) * mu)) if mu_bar > 0 else np.nan
    bgv = float(np.sum(pi * mu_tilde ** 2))
    theil = float(np.sum(pi * (mu / mu_bar) * np.log(mu / mu_bar))) if (mu > 0).all() and mu_bar > 0 else np.nan
    mld = float(np.sum(pi * np.log(mu_bar / mu))) if (mu > 0).all() and mu_bar > 0 else np.nan

    mgr = np.nan
    if J == 3 and mu_bar > 0:
        mu_M_pred = mu_bar + sii * (R[1] - 0.5)
        mgr = float((mu[1] - mu_M_pred) / mu_bar)

    r2 = np.nan
    if bgv > 1e-15:
        intercept = mu_bar - sii * R_bar
        fitted = intercept + sii * R
        rss = float(np.sum(pi * (mu - fitted) ** 2))
        r2 = 1.0 - rss / bgv

    return {
        "mu_bar": mu_bar, "SII": sii, "RII": rii, "RCI": rci,
        "BGV": bgv, "BGSD": np.sqrt(bgv) if bgv >= 0 else np.nan,
        "Theil": theil, "MLD": mld, "MGR": mgr,
        "R2_linear": r2, "Var_R": var_R,
    }


def bootstrap_ci(
    concentrations: np.ndarray,
    weights: np.ndarray,
    strata: np.ndarray,
    n_boot: int = N_BOOT,
    seed: int = 0,
) -> dict:
    rng = np.random.default_rng(seed)

    if any((strata == (k + 1)).sum() < MIN_BOOT_COUNTIES for k in range(J)):
        return {"SII_lo": np.nan, "SII_hi": np.nan,
                "RII_lo": np.nan, "RII_hi": np.nan,
                "MGR_lo": np.nan, "MGR_hi": np.nan,
                "bootstrap_valid": False}

    sii_boot = np.empty(n_boot)
    rii_boot = np.empty(n_boot)
    mgr_boot = np.empty(n_boot)
    by_stratum = [(np.where(strata == (k + 1))[0]) for k in range(J)]

    for b in range(n_boot):
        pi_b = np.zeros(J)
        mu_b = np.zeros(J)
        for k in range(J):
            idx = by_stratum[k]
            sample = rng.integers(0, len(idx), size=len(idx))
            sw = weights[idx[sample]]
            sc = concentrations[idx[sample]]
            if sw.sum() <= 0:
                pi_b[k] = np.nan
                mu_b[k] = np.nan
                continue
            pi_b[k] = sw.sum()
            mu_b[k] = float(np.average(sc, weights=sw))
        if np.any(np.isnan(pi_b)):
            sii_boot[b] = rii_boot[b] = mgr_boot[b] = np.nan
            continue
        pi_b = pi_b / pi_b.sum()
        m = metrics_from_strata(pi_b, mu_b)
        sii_boot[b] = m["SII"]
        rii_boot[b] = m["RII"]
        mgr_boot[b] = m["MGR"] if not np.isnan(m["MGR"]) else 0.0

    return {
        "SII_lo": float(np.nanpercentile(sii_boot, 2.5)),
        "SII_hi": float(np.nanpercentile(sii_boot, 97.5)),
        "RII_lo": float(np.nanpercentile(rii_boot, 2.5)),
        "RII_hi": float(np.nanpercentile(rii_boot, 97.5)),
        "MGR_lo": float(np.nanpercentile(mgr_boot, 2.5)),
        "MGR_hi": float(np.nanpercentile(mgr_boot, 97.5)),
        "bootstrap_valid": True,
    }


def compute_panel(df: pd.DataFrame, pollutant: str, monitor_only: bool = False,
                  restratify: bool = False) -> pd.DataFrame:
    """When ``restratify`` is True (the PM2.5 monitor-only panel), counties are
    re-stratified WITHIN the monitored subset per state-year (30/70 cuts on
    median household income), matching the manuscript's construction of the
    monitor-equipped panel; the minimum panel size is then J counties. When
    False, the precomputed full-sample ``income_stratum`` is used with the
    MIN_COUNTIES_TOTAL threshold."""
    if monitor_only and "measurement_source" in df.columns:
        df = df.loc[df["measurement_source"] == "monitor"]
    need = ["concentration", "median_household_income"] if restratify else ["concentration", "income_stratum"]
    df = df.loc[df["pollutant"] == pollutant].dropna(subset=need)
    min_total = J if restratify else MIN_COUNTIES_TOTAL
    rows = []

    for (state_fips, year), state_year in df.groupby(["state_fips", "year"]):
        if len(state_year) < min_total:
            continue

        c = state_year["concentration"].to_numpy(dtype=float)
        w = state_year["population"].to_numpy(dtype=float)
        inc = state_year["median_household_income"].to_numpy(dtype=float)
        valid = ~np.isnan(c) & ~np.isnan(w) & (w > 0)
        if valid.sum() < min_total:
            continue

        if restratify:
            g_clean = state_year.loc[valid].copy()
            g_clean = assign_strata(g_clean, "median_household_income", CUTS_J3, ascending=True)
            s = g_clean["stratum"].to_numpy(dtype=int)
            c, w, inc = (g_clean["concentration"].to_numpy(dtype=float),
                         g_clean["population"].to_numpy(dtype=float),
                         g_clean["median_household_income"].to_numpy(dtype=float))
        else:
            s = state_year["income_stratum"].to_numpy(dtype=int)
            c, w, s, inc = c[valid], w[valid], s[valid], inc[valid]
        if any((s == k + 1).sum() < 1 for k in range(J)):
            continue

        pi, mu, nc = stratum_means(c, w, s)
        # Inclusion rule (matches the manuscript): drop only when the overall
        # population-weighted mean is non-positive. A single stratum may carry a
        # slightly negative mean at very low concentrations (e.g. SO2 annual
        # monitor means near zero); the scale-dependent metrics (Theil, MLD) are
        # NaN in that case but SII/RII/MGR/RCI/BGV remain well defined.
        if float(np.sum(pi * mu)) <= 0:
            continue
        metrics = metrics_from_strata(pi, mu)
        cis = bootstrap_ci(c, w, s)
        wssh, sign_flip = wssh_from_counties(c, inc, s)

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
            "WSSH": wssh, "sign_flip": sign_flip,
        })

    return pd.DataFrame(rows)


def main() -> None:
    df = pd.read_csv(ANALYSIS_READY, dtype={"state_fips": str, "county_fips": str})

    primary_parts, monitor_parts = [], []
    for pollutant in POLLUTANTS:
        if pollutant == "PM2.5":
            primary_parts.append(compute_panel(df, pollutant, monitor_only=False))
            monitor_parts.append(compute_panel(df, pollutant, monitor_only=True,
                                               restratify=True))
        else:
            primary_parts.append(compute_panel(df, pollutant, monitor_only=True))

    primary = pd.concat(primary_parts, ignore_index=True)
    monitor = pd.concat(monitor_parts, ignore_index=True) if monitor_parts else pd.DataFrame()

    primary.to_csv(PRIMARY_PANEL, index=False)
    if not monitor.empty:
        monitor.to_csv(MONITOR_ONLY_PANEL, index=False)

    coverage = (
        primary.groupby("pollutant")
        .agg(states=("state_fips", "nunique"), state_years=("state_fips", "size"))
        .reset_index()
    )
    coverage.to_csv(COVERAGE_TABLE, index=False)


if __name__ == "__main__":
    main()
