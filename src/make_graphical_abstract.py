"""Render the two-panel graphical abstract.

Left panel: state-level PM2.5 RII under monitor-only versus satellite-augmented
samples (the monitor-network selection-bias signature). Right panel: cross-state
mean SO2 RII trajectory 2000-2023 with the post-2010 sign reversal annotated.
"""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from paths import FIG_DIR, MONITOR_ONLY_PANEL, PRIMARY_PANEL

CM = 1 / 2.54


def main() -> None:
    primary = pd.read_csv(PRIMARY_PANEL, dtype={"state_fips": str})
    monitor = pd.read_csv(MONITOR_ONLY_PANEL, dtype={"state_fips": str})

    pm_h = primary.loc[primary["pollutant"] == "PM2.5"]
    pm_m = monitor.loc[monitor["pollutant"] == "PM2.5"]
    so2 = primary.loc[primary["pollutant"] == "SO2"]

    state = (
        pm_m.groupby("state_fips").agg(monitor=("RII", "mean")).reset_index()
        .merge(pm_h.groupby("state_fips").agg(hybrid=("RII", "mean")).reset_index(),
               on="state_fips", how="inner").dropna()
    )

    so2_yr = so2.groupby("year").RII.mean().sort_index()

    fig = plt.figure(figsize=(18.0 * CM, 5.5 * CM))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.3], wspace=0.32,
                          left=0.07, right=0.985, top=0.86, bottom=0.20)

    ax1 = fig.add_subplot(gs[0, 0])
    ax1.scatter(state["monitor"], state["hybrid"], s=22, alpha=0.85, color="#2ca02c",
                edgecolor="black", linewidth=0.4, zorder=3)
    lim = max(np.abs(state[["monitor", "hybrid"]]).values.max() * 1.1, 0.12)
    ax1.plot([-lim, lim], [-lim, lim], "--", color="#888", lw=0.7, zorder=2)
    ax1.axhline(0, color="#bbb", lw=0.4, zorder=1)
    ax1.axvline(0, color="#bbb", lw=0.4, zorder=1)
    ax1.set_xlim(-lim, lim)
    ax1.set_ylim(-lim, lim)
    ax1.set_xlabel("Monitor-only mean RII", fontsize=7)
    ax1.set_ylabel("Hybrid (full county) mean RII", fontsize=7)
    ax1.tick_params(labelsize=6)
    ax1.set_title(r"PM$_{2.5}$ income gradient flips with full-county coverage",
                  fontsize=7.5, loc="left", pad=4)
    n_below = int(((state["hybrid"] < state["monitor"])).sum())
    ax1.text(0.04, 0.96,
             f"+{pm_m.RII.mean():.3f} (monitor) -> {pm_h.RII.mean():+.3f} (hybrid)\n"
             f"{n_below}/{len(state)} states below y=x",
             transform=ax1.transAxes, fontsize=6.2, va="top",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                       edgecolor="#bbb", linewidth=0.4))

    ax2 = fig.add_subplot(gs[0, 1])
    yrs = so2_yr.index.values
    vals = so2_yr.values
    ax2.fill_between(yrs, vals, 0, where=(vals < 0), color="#c62828", alpha=0.18)
    ax2.fill_between(yrs, vals, 0, where=(vals >= 0), color="#1565c0", alpha=0.18)
    ax2.plot(yrs, vals, "o-", color="#222", lw=1.0, markersize=3.4,
             markerfacecolor="#222", zorder=4)
    ax2.axhline(0, color="black", lw=0.6, ls=":")

    p1 = float(so2_yr.loc[2000:2005].mean())
    p2 = float(so2_yr.loc[2018:2023].mean())
    ax2.annotate("", xy=(2020.5, p2), xytext=(2002.5, p1),
                 arrowprops=dict(arrowstyle="->", color="#222", lw=0.8,
                                 connectionstyle="arc3,rad=-0.18"))
    ax2.text(2011.5, 0.62,
             f"2000-2005 mean: {p1:+.2f}\n2018-2023 mean: {p2:+.2f}\n"
             r"$p_{\mathrm{HAC}} < 0.0001$",
             ha="center", fontsize=6.2,
             bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                       edgecolor="#bbb", linewidth=0.4))
    ax2.set_xlim(1999.5, 2023.5)
    ax2.set_ylim(-0.55, 1.05)
    ax2.set_xlabel("Year", fontsize=7)
    ax2.set_ylabel("Cross-state mean RII", fontsize=7)
    ax2.tick_params(labelsize=6)
    ax2.set_title(r"SO$_2$ income gradient reversed during coal-utility phaseout",
                  fontsize=7.5, loc="left", pad=4)

    fig.suptitle("Two-axis surveillance: monitor-network bias and a temporal sign reversal",
                 fontsize=9, y=0.985, weight="bold")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "graphical_abstract.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "graphical_abstract.png", bbox_inches="tight", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
