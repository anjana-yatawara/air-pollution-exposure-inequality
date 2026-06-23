"""Stratification helpers, vendored verbatim from the v2 independent
re-derivation (``assemble_compute.py``) so that ``rebuild_panels.py`` is fully
self-contained inside this repository and needs no file outside it.

The logic is byte-identical to the v2 source:

  - ``assign_strata`` sorts a state-pollutant-year's counties by a rank column
    (income ASCENDING, or non-White share — the caller passes ``ascending``),
    then assigns stratum 1..J by the cumulative population-share cut points
    (30/70 for J = 3). Stratum 1 is the lowest end of the sort axis.
  - ``stratum_aggregate`` collapses county rows with a ``stratum`` label into the
    population-share vector ``pi``, the population-weighted stratum-mean vector
    ``mu``, and the rank-midpoint coordinate ``R``.

``stratum_aggregate`` (and its ``rank_midpoints`` helper) are vendored for
completeness and parity with the v2 source; ``rebuild_panels.py`` only uses
``assign_strata``. The repo's own metric library (``compute_metrics.py``)
re-ranks pi for the manuscript RII sign convention; nothing here changes that.
"""
from __future__ import annotations

import numpy as np


def rank_midpoints(pi):
    """Rank-midpoint coordinate R_g = sum_{h<g} pi_h + 0.5 pi_g.

    Assumes strata are already ordered (e.g. increasing income / rank axis).
    Vendored verbatim from the v2 independent metric library ``metrics_indep.py``.
    """
    pi = np.asarray(pi, dtype=float)
    pi = pi / pi.sum()
    cum_below = np.concatenate([[0.0], np.cumsum(pi)[:-1]])
    return cum_below + 0.5 * pi


def assign_strata(g, rank_col, cuts, ascending=True):
    """g: DataFrame of one state-year-pollutant with columns
    [county_fips, conc, population, rank_col]. Sort by rank_col (ascending or
    descending), assign stratum 1..J by cumulative population-share cut points.
    cuts e.g. (0.30,0.70) for J=3. Returns g with 'stratum' col (1-indexed).

    For the RACE axis we sort DESCENDING by non-White share so that stratum 1 =
    highest non-White share and increasing rank R = decreasing non-White share.
    Then a positive SII/RII means LOWER-non-White-share counties are more
    exposed, matching the METHOD_SPEC sign convention."""
    g = g.sort_values(rank_col, ascending=ascending,
                      kind="mergesort").reset_index(drop=True).copy()
    totpop = g["population"].sum()
    if totpop <= 0:
        g["stratum"] = np.nan
        return g
    cum = g["population"].cumsum() / totpop
    # cumulative share at the TOP of each county; assign by where the county
    # crosses. Standard approach: stratum index = number of cut points the
    # cumulative-share-to-county-midpoint exceeds.
    midcum = (cum.shift(1).fillna(0.0) + cum) / 2.0  # midpoint pop-share of county
    strat = np.ones(len(g), dtype=int)
    for c in cuts:
        strat += (midcum.values > c).astype(int)
    g["stratum"] = strat
    return g


def stratum_aggregate(g, J):
    """Given county rows with 'stratum' in 1..J, return arrays pi, mu, R
    (population-weighted) ordered by stratum. Returns None if not all J strata
    populated."""
    labels = list(range(1, J + 1))
    pis, mus = [], []
    totpop = g["population"].sum()
    for lab in labels:
        sub = g[g.stratum == lab]
        if len(sub) == 0:
            return None
        wp = sub["population"].sum()
        if wp <= 0:
            return None
        pis.append(wp / totpop)
        mus.append(float((sub["conc"] * sub["population"]).sum() / wp))
    pi = np.array(pis, dtype=float)
    mu = np.array(mus, dtype=float)
    R = rank_midpoints(pi)
    return pi, mu, R
