# Data dictionary

This directory contains the derived datasets used by the analysis. Raw data sources (EPA AQS annual monitor files and Census ACS 5-year estimates) are public and are documented at the bottom of this file.

All files are UTF-8 encoded CSVs with column headers on the first line.

---

## `analysis_ready.csv`

The county-to-state-level analytic panel built from EPA AQS and Census ACS data. Every row is a single *state × pollutant × year × partition-scheme* observation containing the income-stratum means, population shares, and demographic composition for that state-year under the given stratification scheme.

**Shape:** 12,064 rows × 57 columns. This is the pre-metric panel; metric computation is downstream.

**Schema.** The file uses a *generic-up-to-five-groups* layout: columns `pi_k`, `mu_k`, `n_counties_k`, `n_monitors_k`, `mean_mhi_k`, `mean_lat_k`, `mean_lon_k`, `pct_white_k`, `pct_black_k`, `pct_hispanic_k` are present for `k = 1, 2, 3, 4, 5`. Groups `4` and `5` are `NaN` whenever `J < 4` or `J < 5` respectively.

| Column | Type | Description |
| --- | --- | --- |
| `state_fips` | str | Two-digit state FIPS code (zero-padded) |
| `state_name` | str | State name |
| `year` | int | Calendar year, 2000–2023 |
| `pollutant` | str | One of `PM2.5`, `O3`, `NO2`, `SO2`, `CO` |
| `scheme` | str | Partition scheme: `30_70`, `33_67`, `25_50_75`, `20_40_60_80` |
| `J` | int | Number of income strata implied by `scheme` (3, 3, 4, or 5) |
| `n_counties` | int | Number of counties in the state-pollutant-year |
| `pi_k` | float | Population share of stratum `k`, `k ∈ {1, …, J}` |
| `mu_k` | float | Population-weighted mean pollutant concentration of stratum `k`, in native AQS units (µg/m³ for PM2.5 and SO2; ppm for O3; ppb for NO2; ppm for CO) |
| `n_counties_k` | int | Number of counties falling into stratum `k` |
| `n_monitors_k` | int | Number of AQS monitors in the counties of stratum `k` |
| `mean_mhi_k` | float | Population-weighted mean household income in stratum `k` (USD) |
| `mean_lat_k` | float | Population-weighted mean latitude of the monitors in stratum `k` |
| `mean_lon_k` | float | Population-weighted mean longitude of the monitors in stratum `k` |
| `pct_white_k` | float | Percent non-Hispanic White population in stratum `k` |
| `pct_black_k` | float | Percent non-Hispanic Black population in stratum `k` |
| `pct_hispanic_k` | float | Percent Hispanic or Latino population in stratum `k` |

Stratum ordering convention: `k = 1` is the lowest-income stratum; `k = J` is the highest-income stratum.

---

## `metrics_all.csv`

The inequality-metric panel produced by `src/compute_metrics.py`. One row per state-pollutant-year-scheme panel that passes the *first-stage* inclusion filter (`n_counties >= J` and all strata populated). The metric columns are added to the `analysis_ready.csv` schema.

**Shape:** 7,229 rows × 49 columns.

Additional columns beyond `analysis_ready.csv`:

| Column | Type | Description |
| --- | --- | --- |
| `mu_bar` | float | Population-weighted overall mean concentration, Σ πₖ · μₖ |
| `Delta` | float | Tail-to-tail absolute difference, μ₁ − μ_J |
| `Ratio` | float | Tail-to-tail ratio, μ₁ / μ_J |
| `SII` | float | Slope Index of Inequality (population-weighted OLS slope) |
| `RII` | float | Relative Index of Inequality, SII / mu_bar |
| `RCI` | float | Relative Concentration Index |
| `BGV` | float | Between-Group Variance, Σ πₖ (μₖ − mu_bar)² |
| `BGSD` | float | Between-Group Standard Deviation, √BGV |
| `Theil` | float | Theil T index |
| `MLD` | float | Mean Log Deviation |
| `MGR` | float | Middle-Group Residual (defined only when J = 3; `NaN` otherwise) |
| `Var_R` | float | Variance of the rank midpoints under population weighting |

See `docs/metric_definitions.md` for the formulas.

---

## `metrics_v2_primary.csv`

The *primary inferential sample* used throughout the manuscript: 30/70 partition (J = 3), filtered to state-pollutant-years with at least 6 counties total and at least one county per stratum. Bootstrap confidence intervals and permutation p-values added.

**Shape:** 2,280 rows × 40 columns.

Additional columns beyond `metrics_all.csv`:

| Column | Type | Description |
| --- | --- | --- |
| `min_nc` | int | Minimum of `nc_1`, `nc_2`, `nc_3` — smallest stratum county count |
| `nc_1`, `nc_2`, `nc_3` | int | Counties in each stratum (renamed from `n_counties_k`) |
| `SII_lo`, `SII_hi` | float | 2.5th and 97.5th percentile of 500-replicate cluster bootstrap for SII |
| `RII_lo`, `RII_hi` | float | Same, for RII |
| `MGR_lo`, `MGR_hi` | float | Same, for MGR |
| `bootstrap_valid` | bool | `True` iff `min_nc >= 3` (bootstrap produces valid CI) |
| `perm_p` | float | Permutation-test p-value for H₀: SII = 0 (null: shuffle income ranks within state-year) |
| `SII_sig_05` | bool | `perm_p < 0.05` |
| `SII_sig_01` | bool | `perm_p < 0.01` |
| `R2_linear` | float | R² of the SII linear fit to the three stratum means |

---

## `summary_national.csv`

National-aggregate summary, one row per pollutant. Numbers in this file populate **Table 1** of the manuscript.

**Shape:** 4 rows × 20 columns.

| Column | Type | Description |
| --- | --- | --- |
| `Pollutant` | str | PM2.5 / NO2 / O3 / SO2 |
| `N_obs` | int | Number of state-pollutant-year panels in the primary sample |
| `N_states` | int | Number of states represented |
| `Years` | str | Year range, e.g. `2000-2023` |
| `Mean_SII`, `Median_SII` | float | Central tendency of SII across state-pollutant-years |
| `Mean_RII`, `Median_RII` | float | Same for RII |
| `Pct_SII_positive` | float | Percentage of state-years with SII > 0 |
| `Pct_Delta_positive` | float | Percentage of state-years with tail-to-tail Delta > 0 |
| `Mean_Delta`, `Mean_Ratio` | float | Central tendency of tail-to-tail gap and ratio |
| `Mean_RCI`, `Mean_BGV`, `Mean_BGSD`, `Mean_Theil`, `Mean_MLD` | float | Central tendency of the remaining five metrics |
| `Mean_MGR`, `Median_MGR` | float | Central tendency of the signed MGR |
| `Pct_MGR_gt_002` | float | Percentage of state-years with `|MGR| > 0.02` (the non-linearity threshold) |

---

## `state_rankings_pm25.csv`

State-pooled PM2.5 rankings used to build Figure 2 and the top-5 / bottom-5 state narratives in Results §3.2.

**Shape:** 40 rows × 11 columns. One row per state that appears in the PM2.5 primary sample, ordered by `Mean_RII`.

| Column | Type | Description |
| --- | --- | --- |
| `state_fips`, `state_name` | str | State identifiers |
| `N_years` | int | Number of PM2.5 state-years contributed |
| `Mean_RII`, `Mean_SII`, `Mean_Delta`, `Mean_Ratio`, `Mean_MGR`, `Mean_BGSD` | float | State-pooled central tendencies |
| `Pct_SII_pos` | float | Percentage of the state's PM2.5 years with SII > 0 |
| `Pct_years_sig` | float | Percentage of state-years with permutation p < 0.05 (may be `NaN` when the v1 pipeline did not compute permutation tests) |

---

## `race_composition.csv`

Race-composition averages at the three income-stratum levels, per pollutant. Supports the race × income discussion in Results §3.2.

**Shape:** 12 rows × 7 columns. Three rows per pollutant (Low / Middle / High income).

| Column | Type | Description |
| --- | --- | --- |
| `Pollutant` | str | PM2.5 / NO2 / O3 / SO2 |
| `Income_group` | str | `Low income` / `Middle` / `High income` |
| `Group_num` | int | 1, 2, or 3 |
| `Mean_pct_white` | float | Mean non-Hispanic White share across state-years |
| `Mean_pct_black` | float | Mean non-Hispanic Black share |
| `Mean_pct_hispanic` | float | Mean Hispanic/Latino share |
| `Mean_pct_minority` | float | 100 − Mean_pct_white |

---

## `metric_correlations.csv`

Cross-metric Pearson correlation matrix, pooled across all primary-sample state-years. Supports **Table 2** of the manuscript.

**Shape:** 8 rows × 9 columns (row index plus 8 metric columns).

Columns: `Delta`, `Ratio`, `SII`, `RII`, `RCI`, `BGSD`, `Theil`, `MGR`. The `Unnamed: 0` column is the row label (same set of metrics).

---

## `temporal_trends.csv`

State-pollutant time trend in RII, 2000–2023. One row per state-pollutant pair with sufficient observations to fit a linear trend.

**Shape:** 105 rows × 10 columns.

| Column | Type | Description |
| --- | --- | --- |
| `state_fips`, `state_name`, `pollutant` | str | Identifiers |
| `n_years` | int | Number of years contributing to the trend |
| `RII_slope` | float | OLS slope of RII on year (per-year change in RII) |
| `RII_slope_se` | float | Standard error of the slope |
| `p_value` | float | Two-sided p-value for H₀: slope = 0 |
| `direction` | str | `improving` / `stable` / `worsening` classification at α = 0.05 |
| `mean_RII`, `mean_MGR` | float | State-pollutant means |

---

## `mgr_diagnostic.csv`

Summary of the MGR diagnostic's empirical behaviour by pollutant.

**Shape:** 4 rows × 10 columns.

| Column | Description |
| --- | --- |
| `Pollutant` | PM2.5 / NO2 / O3 / SO2 |
| `N` | Number of state-pollutant-years in the primary sample |
| `Pct_monotone` | Percentage of state-years where the three stratum means are monotone in income rank |
| `Pct_monotone_up` / `Pct_monotone_down` | Breakdown of monotone cases by direction |
| `Pct_mid_highest` / `Pct_mid_lowest` | Percentage of state-years where the middle stratum is the most / least exposed |
| `Pct_MGR_gt_002` | Percentage with `|MGR| > 0.02` |
| `Mean_abs_MGR` | Mean of `|MGR|` |
| `Pct_SII_Delta_agree` | Percentage of state-years where SII and Delta agree on sign |

---

## `j_sensitivity.csv`

Sensitivity of RII direction to the choice of partition scheme.

**Shape:** 12 rows × 7 columns.

| Column | Description |
| --- | --- |
| `scheme` | `30_70`, `33_67`, `25_50_75`, `20_40_60_80` |
| `J` | Number of strata implied by the scheme |
| `pollutant` | Pollutant |
| `N` | Number of state-pollutant-years satisfying the inclusion filter under this scheme |
| `mean_SII`, `pct_SII_pos` | Central tendency and sign-positive rate of SII |
| `states` | Number of states in this scheme × pollutant combination |

---

## Raw data sources

The derived CSVs above are reproducible from two public sources:

- **EPA AQS annual concentration files**, 2000–2023, `annual_conc_by_monitor_YYYY.zip` from https://aqs.epa.gov/aqsweb/airdata/download_files.html (parameter codes 88101, 44201, 42602, 42401, 42101).
- **U.S. Census ACS 5-year estimates**, Tables B19001 (household income brackets) and B03002 (race × Hispanic/Latino origin), via the Census Data API at https://api.census.gov/data.

See `src/download_and_prep.py` for the exact download and processing logic.
