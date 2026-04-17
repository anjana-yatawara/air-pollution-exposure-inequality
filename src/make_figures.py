import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from scipy.stats import pearsonr


POLLUTANTS = ["PM2.5", "NO2", "O3", "SO2"]
POLLUTANT_COLORS = {
    "PM2.5": "#1f77b4",
    "NO2": "#d62728",
    "O3": "#2ca02c",
    "SO2": "#9467bd",
}
POLLUTANT_LABELS = {
    "PM2.5": r"PM$_{2.5}$",
    "NO2": r"NO$_2$",
    "O3": r"O$_3$",
    "SO2": r"SO$_2$",
}


def _save(fig, name, out_dir):
    fig.savefig(os.path.join(out_dir, f"{name}.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(out_dir, f"{name}.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)


def figure_national_temporal(df_primary, out_dir):
    fig, axes = plt.subplots(2, 2, figsize=(11, 7))
    axes = axes.ravel()
    for i, pol in enumerate(POLLUTANTS):
        ax = axes[i]
        sub = df_primary[df_primary.pollutant == pol]
        years = sorted(sub.year.unique())
        mean_rii = [sub[sub.year == y].RII.mean() for y in years]
        lo = [sub[sub.year == y].RII.quantile(0.025) for y in years]
        hi = [sub[sub.year == y].RII.quantile(0.975) for y in years]
        mean_abs_mgr = [sub[sub.year == y].MGR.abs().mean() for y in years]

        color = POLLUTANT_COLORS[pol]
        ax.plot(years, mean_rii, color=color, marker="o", markersize=4, lw=2,
                label="Mean RII")
        ax.fill_between(years, lo, hi, color=color, alpha=0.2)
        ax.axhline(0, color="black", lw=0.6, ls=":")
        ax2 = ax.twinx()
        ax2.plot(years, mean_abs_mgr, color="#555555", marker="s", markersize=3,
                 lw=1.2, ls="--", label="Mean |MGR|")
        ax2.set_ylabel("Mean |MGR|", color="#555555", fontsize=9)
        ax2.tick_params(axis="y", labelcolor="#555555", labelsize=8)
        ax.set_ylabel("RII", fontsize=9)
        ax.set_xlabel("Year", fontsize=9)
        ax.set_title(f"({chr(97+i)}) {POLLUTANT_LABELS[pol][2:-1] if '$' in POLLUTANT_LABELS[pol] else POLLUTANT_LABELS[pol]}",
                     loc="left", fontsize=10)
        ax.tick_params(labelsize=8)
        if i == 0:
            ax.legend(loc="upper right", fontsize=8)
            ax2.legend(loc="lower right", fontsize=8)
    plt.tight_layout()
    _save(fig, "fig1_national_temporal", out_dir)


def figure_state_rankings_pm25(df_primary, out_dir):
    pm = df_primary[df_primary.pollutant == "PM2.5"]
    state_mean = (
        pm.groupby("state_name")
        .agg(Mean_RII=("RII", "mean"), N=("year", "count"))
        .reset_index()
        .sort_values("Mean_RII", ascending=True)
    )

    fig, ax = plt.subplots(figsize=(7.5, max(9, len(state_mean) * 0.22)))
    colors = ["#c62828" if r < 0 else "#1565c0" for r in state_mean.Mean_RII]
    ax.barh(state_mean.state_name, state_mean.Mean_RII, color=colors, edgecolor="none")
    ax.axvline(0, color="black", lw=0.6)
    ax.set_xlabel("Mean Relative Index of Inequality (RII)", fontsize=10)
    ax.set_title(r"PM$_{2.5}$ Exposure Inequality by State, 2000--2023"
                 "\nBlue = low-income more exposed  |  Red = high-income more exposed",
                 fontsize=11, loc="center")
    ax.tick_params(axis="y", labelsize=8)
    ax.tick_params(axis="x", labelsize=9)
    plt.tight_layout()
    _save(fig, "fig2_state_rankings_pm25", out_dir)


def figure_state_pollutant_heatmap(df_primary, out_dir):
    agg = (
        df_primary.groupby(["state_name", "pollutant"])
        .agg(mean_RII=("RII", "mean"),
             mean_abs_MGR=("MGR", lambda x: x.abs().mean()))
        .reset_index()
    )
    rii_piv = agg.pivot(index="state_name", columns="pollutant", values="mean_RII")
    mgr_piv = agg.pivot(index="state_name", columns="pollutant", values="mean_abs_MGR")
    rii_piv = rii_piv.reindex(columns=POLLUTANTS).sort_index()
    mgr_piv = mgr_piv.reindex(columns=POLLUTANTS).sort_index()

    data = rii_piv.values
    mask = np.isnan(data)
    n_states = len(rii_piv)

    fig, ax = plt.subplots(figsize=(5.5, 11))
    vmax = 0.6
    im = ax.imshow(np.where(mask, 0, data), cmap=plt.cm.RdBu_r,
                   vmin=-vmax, vmax=vmax, aspect="auto")

    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            if mask[i, j]:
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1,
                                           fill=True, color="#e0e0e0"))
            else:
                mgr_val = mgr_piv.values[i, j]
                if not np.isnan(mgr_val) and mgr_val > 0.02:
                    ax.text(j, i, "*", ha="center", va="center",
                            color="black" if abs(data[i, j]) < 0.3 else "white",
                            fontsize=11, fontweight="bold")

    ax.set_xticks(range(len(POLLUTANTS)))
    ax.set_xticklabels([POLLUTANT_LABELS[p] for p in POLLUTANTS], fontsize=10)
    ax.set_yticks(range(n_states))
    ax.set_yticklabels(rii_piv.index, fontsize=8)
    ax.set_xlabel("Pollutant", fontsize=10, labelpad=10)

    cbar = fig.colorbar(im, ax=ax, shrink=0.4, pad=0.04, location="right")
    cbar.set_label("Mean RII (2000--2023)", fontsize=9)
    cbar.ax.tick_params(labelsize=8)

    fig.text(0.5, 0.04,
             "Gray = pollutant not in primary sample for state.  "
             "* = mean |MGR| > 0.02 across years.",
             ha="center", fontsize=8, style="italic")
    plt.subplots_adjust(left=0.28, right=0.82, top=0.98, bottom=0.07)
    _save(fig, "fig3_heatmap", out_dir)


def figure_mgr_vs_sii_scatter(df_primary, out_dir):
    fig, axes = plt.subplots(2, 2, figsize=(9, 7.5))
    axes = axes.ravel()
    for i, pol in enumerate(POLLUTANTS):
        ax = axes[i]
        sub = df_primary[df_primary.pollutant == pol]
        abs_sii = sub.SII.abs()
        abs_mgr = sub.MGR.abs()
        r, _ = pearsonr(abs_sii, abs_mgr)
        ax.scatter(abs_sii, abs_mgr, s=14, alpha=0.45,
                   color=POLLUTANT_COLORS[pol], edgecolor="none")
        ax.set_xlabel("|SII| (pollutant units)", fontsize=9)
        ax.set_ylabel("|MGR| (dimensionless)", fontsize=9)
        ax.set_title(f"({chr(97+i)}) {pol}  (N={len(sub)}, r={r:.3f})",
                     fontsize=10, loc="left")
        ax.axhline(0.02, color="gray", ls=":", lw=0.8, alpha=0.6)
        ax.tick_params(labelsize=8)
    plt.tight_layout()
    _save(fig, "fig4_mgr_vs_sii", out_dir)


def figure_profile_examples(df_primary, out_dir):
    exemplars = [
        ("California", 2020, "PM2.5", "(a) California 2020  Classic pro-low-income gradient"),
        ("Minnesota",  2018, "PM2.5", "(b) Minnesota 2018  Reverse gradient, middle above fit"),
        ("Missouri",   2015, "PM2.5", "(c) Missouri 2015  Middle-stratum under-exposed"),
        ("Montana",    2020, "PM2.5", "(d) Montana 2020  Strong pro-low-income gradient"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    axes = axes.ravel()

    for ax, (state, year, pol, title) in zip(axes, exemplars):
        row = df_primary[(df_primary.state_name == state) &
                         (df_primary.year == year) &
                         (df_primary.pollutant == pol)]
        if len(row) == 0:
            ax.set_visible(False)
            continue
        row = row.iloc[0]
        pi = np.array([row.pi_1, row.pi_2, row.pi_3])
        mu = np.array([row.mu_1, row.mu_2, row.mu_3])

        pi_reversed = pi[::-1]
        R_reversed = np.zeros(3)
        cumsum = 0.0
        for g in range(3):
            R_reversed[g] = cumsum + pi_reversed[g] / 2.0
            cumsum += pi_reversed[g]
        R = R_reversed[::-1]

        order = np.argsort(R)
        R_sorted = R[order]
        mu_sorted = mu[order]

        x_line = np.linspace(0, 1, 100)
        y_line = row.mu_bar + row.SII * (x_line - 0.5)
        ax.plot(x_line, y_line, ls="--", color="gray", lw=1.2,
                label=f"SII = {row.SII:.2f}")

        group_colors = ["#4caf50", "#f7c948", "#e53935"]
        labels_income = ["Low income", "Middle", "High income"]
        for k, (Rk, mk, ck, lab) in enumerate(zip(R, mu, group_colors, labels_income)):
            ax.scatter([Rk], [mk], s=160, color=ck, edgecolor="black",
                       linewidths=0.7, zorder=5)
            ax.annotate(f"{mk:.1f}", (Rk, mk), xytext=(6, 8),
                        textcoords="offset points", fontsize=9, fontweight="bold")

        y_pred_mid = row.mu_bar + row.SII * (R[1] - 0.5)
        if abs(mu[1] - y_pred_mid) / max(abs(row.mu_bar), 1e-6) > 0.005:
            ax.annotate("", xy=(R[1], mu[1]), xytext=(R[1], y_pred_mid),
                        arrowprops=dict(arrowstyle="->", color="red", lw=1.2))
            ax.text(R[1] + 0.03, (mu[1] + y_pred_mid) / 2, f"MGR={row.MGR:.3f}",
                    color="red", fontsize=9, fontweight="bold")

        ax.set_xlabel("Rank position (0=advantaged, 1=disadvantaged)", fontsize=9)
        ax.set_ylabel(r"PM$_{2.5}$ ($\mu$g/m$^3$)", fontsize=9)
        ax.set_title(title, fontsize=10, loc="left")
        ax.legend(loc="upper left", fontsize=8)
        ax.set_xlim(-0.05, 1.05)
        ax.tick_params(labelsize=8)

    plt.tight_layout()
    _save(fig, "fig5_profile_examples", out_dir)


def main(primary_csv="outputs_v2/metrics_v2_primary.csv", out_dir="figures"):
    os.makedirs(out_dir, exist_ok=True)
    df_primary = pd.read_csv(primary_csv)
    figure_national_temporal(df_primary, out_dir)
    figure_state_rankings_pm25(df_primary, out_dir)
    figure_state_pollutant_heatmap(df_primary, out_dir)
    figure_mgr_vs_sii_scatter(df_primary, out_dir)
    figure_profile_examples(df_primary, out_dir)


if __name__ == "__main__":
    main()
