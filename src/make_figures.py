"""Generate the seven main-text figures from ``data/primary_panel.csv``.

Outputs PDF and PNG copies of each figure to ``figures/``.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from paths import (
    COVERAGE_TABLE,
    FIG_DIR,
    MONITOR_ONLY_PANEL,
    POLLUTANTS,
    PRIMARY_PANEL,
)

POLLUTANT_COLORS = {"PM2.5": "#1565c0", "NO2": "#c62828", "O3": "#2e7d32", "SO2": "#6a1b9a"}
POLLUTANT_LABELS = {
    "PM2.5": r"PM$_{2.5}$",
    "NO2": r"NO$_2$",
    "O3": r"O$_3$",
    "SO2": r"SO$_2$",
}


def _save(fig, name: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{name}.png", bbox_inches="tight", dpi=300)
    plt.close(fig)


def figure_national_temporal(df: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True)
    for ax, pollutant in zip(axes.ravel(), POLLUTANTS):
        sub = df.loc[df["pollutant"] == pollutant].copy()
        sub["abs_MGR"] = sub["MGR"].abs()
        years = sorted(sub["year"].unique())
        rii_mean = [sub.loc[sub.year == y, "RII"].mean() for y in years]
        rii_lo = [sub.loc[sub.year == y, "RII"].quantile(0.025) for y in years]
        rii_hi = [sub.loc[sub.year == y, "RII"].quantile(0.975) for y in years]
        mgr_mean = [sub.loc[sub.year == y, "abs_MGR"].mean() for y in years]

        color = POLLUTANT_COLORS[pollutant]
        ax.fill_between(years, rii_lo, rii_hi, color=color, alpha=0.18)
        ax.plot(years, rii_mean, color=color, lw=2, label="Mean RII")
        ax.axhline(0, color="gray", lw=0.6, ls=":")
        ax.set_title(POLLUTANT_LABELS[pollutant], fontsize=11)
        ax.set_ylabel("RII", fontsize=9)

        ax2 = ax.twinx()
        ax2.plot(years, mgr_mean, color="#444", ls="--", lw=1.2, label=r"Mean $|MGR|$")
        ax2.set_ylabel(r"$|MGR|$", fontsize=9)

    for ax in axes[1]:
        ax.set_xlabel("Year")
    fig.suptitle("Cross-state mean RII and $|MGR|$, 2000-2023", fontsize=12, y=1.02)
    fig.tight_layout()
    _save(fig, "fig1_national_temporal")


def figure_state_rankings_pm25(df: pd.DataFrame) -> None:
    pm = df.loc[df["pollutant"] == "PM2.5"]
    state = (
        pm.groupby("state_fips").agg(mean_rii=("RII", "mean"), n=("year", "count"))
        .reset_index().sort_values("mean_rii", ascending=True)
    )
    fig, ax = plt.subplots(figsize=(7, 10))
    colors = ["#c62828" if r < 0 else "#1565c0" for r in state.mean_rii]
    ax.barh(state.state_fips, state.mean_rii, color=colors, edgecolor="none")
    ax.axvline(0, color="black", lw=0.6)
    ax.set_xlabel("Mean RII (PM$_{2.5}$, 2000-2023)")
    ax.set_ylabel("State FIPS")
    fig.tight_layout()
    _save(fig, "fig2_state_rankings_pm25")


def figure_heatmap(df: pd.DataFrame) -> None:
    agg = (
        df.groupby(["state_fips", "pollutant"]).agg(mean_RII=("RII", "mean"),
                                                     mean_abs_MGR=("MGR", lambda s: s.abs().mean()))
        .reset_index()
    )
    rii_pivot = agg.pivot(index="state_fips", columns="pollutant", values="mean_RII")
    rii_pivot = rii_pivot.reindex(columns=list(POLLUTANTS))
    mgr_pivot = agg.pivot(index="state_fips", columns="pollutant", values="mean_abs_MGR")
    mgr_pivot = mgr_pivot.reindex(columns=list(POLLUTANTS))

    fig, ax = plt.subplots(figsize=(7, 11))
    vmax = float(rii_pivot.abs().max().max())
    im = ax.imshow(rii_pivot.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(POLLUTANTS)))
    ax.set_xticklabels([POLLUTANT_LABELS[p] for p in POLLUTANTS])
    ax.set_yticks(range(len(rii_pivot)))
    ax.set_yticklabels(rii_pivot.index, fontsize=7)
    for i in range(rii_pivot.shape[0]):
        for j in range(rii_pivot.shape[1]):
            v = mgr_pivot.iat[i, j]
            if pd.notna(v) and v > 0.02:
                ax.text(j, i, "*", ha="center", va="center", fontsize=8, color="black")
    cbar = fig.colorbar(im, ax=ax, shrink=0.6)
    cbar.set_label("Mean RII (2000-2023)")
    fig.tight_layout()
    _save(fig, "fig3_heatmap")


def figure_mgr_vs_sii(df: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 4, figsize=(15, 4))
    for ax, pollutant in zip(axes, POLLUTANTS):
        sub = df.loc[df["pollutant"] == pollutant].dropna(subset=["SII", "MGR"])
        x = sub["SII"].abs().to_numpy()
        y = sub["MGR"].abs().to_numpy()
        if len(x) == 0:
            continue
        r = float(np.corrcoef(x, y)[0, 1])
        ax.scatter(x, y, s=10, alpha=0.5, color=POLLUTANT_COLORS[pollutant])
        ax.axhline(0.02, ls=":", color="gray", lw=0.7)
        ax.set_xlabel(r"$|SII|$")
        ax.set_ylabel(r"$|MGR|$")
        ax.set_title(f"{POLLUTANT_LABELS[pollutant]} (r = {r:.2f})", fontsize=10)
    fig.tight_layout()
    _save(fig, "fig4_mgr_vs_sii")


def figure_profile_examples(df: pd.DataFrame) -> None:
    pm = df.loc[df["pollutant"] == "PM2.5"].dropna(subset=["MGR", "SII"])
    examples = [
        pm.iloc[(pm["RII"] - 0.42).abs().idxmin()],
        pm.iloc[(pm["MGR"] + 0.05).abs().idxmin()],
        pm.iloc[(pm["MGR"] - 0.05).abs().idxmin()],
        pm.iloc[(pm["RII"] - 0.20).abs().idxmin()],
    ]
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.5))
    for ax, ex in zip(axes, examples):
        pi = np.array([ex["pi_1"], ex["pi_2"], ex["pi_3"]])
        mu = np.array([ex["mu_1"], ex["mu_2"], ex["mu_3"]])
        cum = np.cumsum(pi) - pi / 2
        ax.plot(cum, mu, "o-", color="#1565c0")
        x_fit = np.linspace(0, 1, 10)
        intercept = ex["mu_bar"] - ex["SII"] * 0.5
        ax.plot(x_fit, intercept + ex["SII"] * x_fit, "--", color="gray")
        ax.set_xlabel("Cumulative population rank")
        ax.set_ylabel("Concentration")
        ax.set_title(f"State {ex['state_fips']} {int(ex['year'])} (MGR = {ex['MGR']:+.2f})",
                     fontsize=9)
    fig.tight_layout()
    _save(fig, "fig5_profile_examples")


def figure_satellite_comparison(primary: pd.DataFrame) -> None:
    monitor_path = MONITOR_ONLY_PANEL
    if not monitor_path.exists():
        return
    monitor = pd.read_csv(monitor_path, dtype={"state_fips": str})
    pm_h = primary.loc[primary["pollutant"] == "PM2.5"]
    pm_m = monitor.loc[monitor["pollutant"] == "PM2.5"]

    s_h = pm_h.groupby("state_fips").RII.mean().rename("hybrid")
    s_m = pm_m.groupby("state_fips").RII.mean().rename("monitor")
    merged = pd.concat([s_m, s_h], axis=1).dropna()

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))

    ax = axes[0]
    ax.scatter(merged["monitor"], merged["hybrid"], s=20, alpha=0.7, color="#2e7d32",
               edgecolor="black", linewidth=0.3)
    lim = float(merged.abs().values.max() * 1.1)
    ax.plot([-lim, lim], [-lim, lim], "--", color="gray", lw=0.6)
    ax.axhline(0, color="#bbb", lw=0.4)
    ax.axvline(0, color="#bbb", lw=0.4)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("Monitor-only mean RII")
    ax.set_ylabel("Satellite-augmented mean RII")
    ax.set_title("(a) State-level mean PM$_{2.5}$ RII", fontsize=10, loc="left")

    ax = axes[1]
    means = [pm_m.RII.mean(), pm_h.RII.mean()]
    ax.bar(["Monitor only", "Satellite-augmented"], means,
           color=["#1565c0", "#2e7d32"], edgecolor="black", linewidth=0.4)
    for i, v in enumerate(means):
        ax.text(i, v + 0.005, f"{v:+.3f}", ha="center", fontsize=9)
    ax.axhline(0, color="black", lw=0.6)
    ax.set_ylabel("Cross-state mean RII")
    ax.set_title("(b) Headline cross-state mean", fontsize=10, loc="left")

    ax = axes[2]
    yrs = sorted(set(pm_h.year.unique()) | set(pm_m.year.unique()))
    h_yr = pm_h.groupby("year").RII.mean()
    m_yr = pm_m.groupby("year").RII.mean()
    ax.plot(yrs, [m_yr.get(y, np.nan) for y in yrs], "o-", color="#1565c0",
            label="Monitor only", lw=1.5)
    ax.plot(yrs, [h_yr.get(y, np.nan) for y in yrs], "D-", color="#2e7d32",
            label="Satellite-augmented", lw=2)
    ax.axhline(0, color="black", lw=0.6, ls=":")
    ax.set_xlabel("Year")
    ax.set_ylabel("Annual cross-state mean RII")
    ax.legend(loc="best", fontsize=9)
    ax.set_title("(c) Annual trajectory", fontsize=10, loc="left")

    fig.tight_layout()
    _save(fig, "fig6_satellite_comparison")


def figure_coverage(coverage: pd.DataFrame, primary: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11, 7))
    for ax, pollutant in zip(axes.ravel(), POLLUTANTS):
        sub = primary.loc[primary["pollutant"] == pollutant]
        states_in = set(sub["state_fips"].unique())
        n = len(states_in)
        ax.set_title(f"{POLLUTANT_LABELS[pollutant]} ({n} states)", fontsize=10)
        ax.bar(["Included"], [n], color=POLLUTANT_COLORS[pollutant])
        ax.set_ylabel("State count")
    fig.tight_layout()
    _save(fig, "fig7_coverage")


def main() -> None:
    primary = pd.read_csv(PRIMARY_PANEL, dtype={"state_fips": str})
    coverage = pd.read_csv(COVERAGE_TABLE)

    figure_national_temporal(primary)
    figure_state_rankings_pm25(primary)
    figure_heatmap(primary)
    figure_mgr_vs_sii(primary)
    figure_profile_examples(primary)
    figure_satellite_comparison(primary)
    figure_coverage(coverage, primary)


if __name__ == "__main__":
    main()
