# Data dictionary

This directory contains the derived datasets used by the analysis. Raw inputs
(EPA AQS annual monitor files, Census ACS 5-year estimates, and the WUSTL ACAG
V6.GL.03 satellite-fused PM2.5 product) are public; download instructions are
at the bottom of this file.

All files are UTF-8 encoded CSVs with column headers on the first line. State
FIPS codes are zero-padded two-character strings; county FIPS codes are
zero-padded five-character strings.

---

## `analysis_ready.csv`

The county × pollutant × year analytic panel with attached demographics. Every
row is one county × pollutant × year observation.

| Column | Type | Description |
| --- | --- | --- |
| `county_fips` | str | Five-character county FIPS |
| `state_fips` | str | Two-character state FIPS |
| `pollutant` | str | One of `PM2.5`, `NO2`, `O3`, `SO2`, `CO` |
| `year` | int | Calendar year, 2000-2023 |
| `concentration` | float | Annual mean concentration in native AQS units (µg/m³ for PM2.5 and SO2; ppm for O3 and CO; ppb for NO2) |
| `n_monitors` | int | Number of monitors backing the value (0 if satellite-derived) |
| `measurement_source` | str | `monitor` or `satellite` (PM2.5 only; the other pollutants are monitor-only) |
| `population` | float | County population from ACS 5-year estimate covering this year |
| `median_household_income` | float | County median household income (USD) from Census table **B19013** (direct median household income) |
| `pct_nonwhite` | float | Non-White population share, expressed as a fraction in [0, 1] (may be `NaN` for a small fraction of county-years where ACS race data is unavailable) |
| `income_stratum` | int | Stratum assignment 1, 2 or 3 under the J = 3, 30/70 income partition (1 = lowest income). Assigned within each state-pollutant-year by the cumulative population share of the counties present for that pollutant, ranked by B19013 income; this matches the manuscript re-run. |
| `race_stratum` | int | Stratum assignment 1, 2 or 3 under the J = 3, 30/70 race partition (1 = lowest non-White share), ranked by the cumulative population share of county non-White share within each state-pollutant-year. `NaN` if the county lacks ACS race data. |

---

## `primary_panel.csv`

The state × pollutant × year inequality-metrics panel under the J = 3, 30/70
income partition. PM2.5 uses the population-weighted satellite-augmented county
dataset (44 states); NO2, O3 and SO2 use the monitor-equipped county subset
(17, 36 and 22 states respectively). The income panel has 2,292 state-years
(PM2.5 1,033; NO2 182; O3 772; SO2 305).

| Column | Type | Description |
| --- | --- | --- |
| `state_fips` | str | Two-character state FIPS |
| `year` | int | Calendar year |
| `pollutant` | str | PM2.5 / NO2 / O3 / SO2 |
| `n_counties` | int | Number of counties in this state-pollutant-year |
| `min_nc` | int | Minimum stratum county count |
| `pi_k` | float | Population share of stratum k = 1, 2, 3 |
| `mu_k` | float | Population-weighted mean concentration of stratum k |
| `nc_k` | int | Counties falling into stratum k |
| `mu_bar` | float | Σ π_k · μ_k |
| `SII`, `RII`, `RCI`, `BGV`, `BGSD`, `Theil`, `MLD` | float | Six standard between-stratum metrics |
| `MGR` | float | Middle-Group Residual |
| `R2_linear` | float | R² of the SII linear fit |
| `Var_R` | float | Variance of stratum rank midpoints |
| `SII_lo`, `SII_hi` | float | 95% percentile bootstrap interval for SII |
| `RII_lo`, `RII_hi` | float | Same, for RII |
| `MGR_lo`, `MGR_hi` | float | Same, for MGR |
| `bootstrap_valid` | bool | True iff every stratum has at least 3 counties |
| `WSSH` | float | Within-Stratum Slope Heterogeneity (computed in `compute_metrics.py`: Spearman rho of concentration on income per stratum, minimum 2 counties; population SD across strata) |
| `sign_flip` | bool | True iff at least one stratum has ρ > 0 and another has ρ < 0 |

---

## `monitor_only_panel.csv`

The PM2.5 panel restricted to counties with quality-passed EPA AQS monitors
(no satellite augmentation). Counties are RE-STRATIFIED within the monitored
subset of each state-year (30/70 cuts on median household income; minimum 3
counties), matching the manuscript's construction of the monitor-equipped
panel: 906 state-years, cross-state mean RII = +0.074 (manuscript sign
convention). Same schema as `primary_panel.csv`. Used for the
monitor-vs-satellite cross-panel comparison in
`figures/fig6_satellite_comparison.pdf` and the `PM2.5_monitor` trend series
in `temporal_trends.csv`.

---

## `race_stratified_panel.csv`

The race-stratified replication. Counties are stratified within each
state-pollutant-year by cumulative population share of county non-White
population share (30/70, J = 3); same metric set as `primary_panel.csv`.
Sign convention: positive RII indicates lower-non-White-share counties have
higher concentrations. The race panel has 1,873 state-years (PM2.5 1,034;
NO2 105; O3 566; SO2 168).

---

## `temporal_trends.csv`

Cross-state mean RII and mean |MGR| trend regressions. One row per pollutant
× outcome pair. The slope, HAC standard error, and HAC p-value come from an
OLS regression of the annual cross-state mean on year, with Newey-West
heteroskedasticity-and-autocorrelation-consistent standard errors at lag 3.

| Column | Type | Description |
| --- | --- | --- |
| `pollutant` | str | PM2.5 / NO2 / O3 / SO2 |
| `outcome` | str | `RII` or `abs_MGR` |
| `slope` | float | OLS slope per year |
| `se_hac` | float | Newey-West HAC standard error of the slope |
| `p_hac` | float | Two-sided HAC p-value |
| `n_years` | int | Number of years contributing |
| `period_mean_2000_2005` | float | Mean over 2000-2005 |
| `period_mean_2018_2023` | float | Mean over 2018-2023 |

---

## `mair_generalization.csv`

Mean Absolute Interior Residual at J = 3, 4, 5 partitions, per pollutant.
At J = 3 the MAIR reduces to |MGR|. The 0.02 threshold flags state-years for
which the mean absolute interior residual exceeds 2% of the population-weighted
mean concentration.

| Column | Description |
| --- | --- |
| `pollutant` | PM2.5 / NO2 / O3 / SO2 |
| `J` | Partition resolution (3, 4 or 5) |
| `n_panels` | Number of state-years contributing |
| `mean_MAIR` | Cross-state-year mean MAIR |
| `frac_exceeding_threshold` | Fraction of state-years with MAIR > 0.02 |

---

## `coverage.csv`

State coverage by pollutant. One row per pollutant.

| Column | Description |
| --- | --- |
| `pollutant` | PM2.5 / NO2 / O3 / SO2 |
| `states` | Number of states represented in the primary panel |
| `state_years` | Number of state × year panels |

---

## `intermediate/`

County-level inputs to `src/rebuild_panels.py`, committed so that the exact
analytic panel (`analysis_ready.csv`) can be regenerated with no file outside
this repository. State FIPS / county FIPS conventions are as above. One-line
schema per file:

| File | Description |
| --- | --- |
| `epa_county_panel.csv` | Monitor county-year exposures (`county_fips`, `year`, `pollutant`, `conc`, `n_monitors`) for PM2.5 / NO2 / O3 / SO2. |
| `sat_county_panel_v2.csv` | Population-weighted WUSTL ACAG V6.GL.03 satellite PM2.5 per county-year (`county_fips`, `year`, `pm25_sat_popw`). |
| `county_income_b19013.csv` | Census **B19013** direct median household income per county-year (`county_fips`, `year`, `median_income_b19013`); the income stratification axis. |
| `county_demographics.csv` | Per county-year `population` and `nonwhite_share` (its bracket-derived `median_income` is ignored in favour of B19013). |
| `v2_primary_panel.csv` | The manuscript income-axis state-year inclusion set, plus the J = 4 / J = 5 MAIR columns sourced for `mair_generalization.csv`. |
| `v2_race_panel.csv` | The manuscript race-axis state-year inclusion set. |
| `v2_pm25_monitor_panel.csv` | Reference copy of the manuscript's PM2.5 monitor-subset panel (906 state-years) from the paper's pipeline; `compute_metrics.py` reproduces it (sign convention aside, see below) as `monitor_only_panel.csv`. |
| `v2_pm25_satellite_panel.csv` | Reference copy of the manuscript's pure-satellite PM2.5 panel (1,033 state-years; cross-state mean RII_flip = -0.082). |

`rebuild_panels.py` reads these, assigns `income_stratum` / `race_stratum` per
state-pollutant-year (J = 3, 30/70 cumulative population share; income ascending,
non-White share ascending), restricts each axis to the manuscript inclusion set,
and writes `analysis_ready.csv` byte-for-byte identical to the committed copy.

---

## Raw data sources

The CSVs above are reproducible from three public sources:

- **EPA Air Quality System** annual concentration files, 2000-2023:
  `annual_conc_by_monitor_YYYY.zip` from
  https://aqs.epa.gov/aqsweb/airdata/download_files.html
  (parameter codes `88101` PM2.5, `44201` O3, `42602` NO2, `42401` SO2).
- **U.S. Census ACS 5-year estimates** via the Census Data API at
  https://api.census.gov/data, tables `B19013` (direct median household income)
  and `B03002` (race × Hispanic/Latino origin).
- **WUSTL Atmospheric Composition Analysis Group V6.GL.03** satellite-fused
  PM2.5 product via the NASA AWS Open Data registry at
  https://registry.opendata.aws/surface-pm2-5-v6gl/

See `src/download_data.py` for the EPA AQS and Census ACS download logic,
and `src/build_satellite_panel.py` for the satellite raster aggregation.
