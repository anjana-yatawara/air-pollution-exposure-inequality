# Air pollution exposure inequality across U.S. income and racial groups, 2000–2023

This repository contains the analysis code, derived data, and figures that
accompany the manuscript

> *Air pollution exposure inequality across U.S. income and racial groups,
> 2000–2023: a hybrid monitor–satellite analysis with two new shape diagnostics.*

The analysis characterises income- and race-based air-pollution exposure
gradients across the contiguous United States and 24 years (2000–2023) for four
criteria pollutants. PM₂.₅ uses a hybrid panel (monitor measurements where
available, population-weighted WUSTL ACAG V6.GL.03 satellite-fused estimates
elsewhere) covering 44 contiguous states with sufficient county coverage. NO₂,
O₃ and SO₂ use monitor-equipped county panels covering 17, 36 and 22 states
respectively.

In addition to six established between-stratum inequality metrics (SII, RII,
RCI, between-group variance, the Theil index, mean log deviation), the analysis
defines two named, dimensionless diagnostic statistics:

- The **Middle-Group Residual (MGR)** — the signed dimensionless residual of
  the middle-income stratum from the SII linear fit on a three-stratum (30 / 40
  / 30) population partition. Generalises to four- and five-strata partitions
  via the Mean Absolute Interior Residual (MAIR).
- The **Within-Stratum Slope Heterogeneity (WSSH)** — the standard deviation of
  within-stratum income–exposure correlations across the partition,
  normalised to the unit interval, capturing within-stratum gradient
  sign-flip patterns that between-stratum metrics are blind to.

## Repository structure

```
air-pollution-exposure-inequality/
├── README.md
├── LICENSE
├── CITATION.cff
├── requirements.txt
├── .gitignore
├── src/
│   ├── download_data.py            EPA AQS + Census ACS download
│   ├── build_satellite_panel.py    WUSTL ACAG V6.GL.03 PM2.5 → county aggregation
│   ├── build_county_panel.py       Monitor + satellite → county panel (B19013 income)
│   ├── rebuild_panels.py           v2 inputs → analysis_ready.csv (assigns strata)
│   ├── build_race_panel.py         Race-stratified replication panel
│   ├── compute_metrics.py          Six standard metrics + MGR + bootstrap CIs
│   ├── compute_wssh.py             (deprecated shim; WSSH now in compute_metrics.py)
│   ├── compute_mair.py             MAIR generalisation at J = 3, 4, 5
│   ├── compute_temporal_trends.py  OLS with Newey-West HAC standard errors
│   ├── make_figures.py             Seven main-text figures
│   └── make_graphical_abstract.py  Two-panel graphical abstract
├── data/
│   ├── README.md                   Schema for every CSV in this directory
│   ├── intermediate/               Committed v2 county inputs for rebuild_panels.py
│   ├── analysis_ready.csv          County-level panel with stratum aggregations
│   ├── primary_panel.csv           State × pollutant × year inequality metrics (J = 3, 30/70)
│   ├── monitor_only_panel.csv      PM2.5 monitor-subset panel (re-stratified within the monitored counties)
│   ├── race_stratified_panel.csv   Race-stratified replication
│   ├── temporal_trends.csv         Cross-state mean trend regressions with HAC SEs
│   ├── mair_generalization.csv     MAIR exceedance rates at J = 3, 4, 5
│   └── coverage.csv                State coverage by pollutant
├── figures/
│   ├── fig1_national_temporal.{pdf,png}
│   ├── fig2_state_rankings_pm25.{pdf,png}
│   ├── fig3_heatmap.{pdf,png}
│   ├── fig4_mgr_vs_sii.{pdf,png}
│   ├── fig5_profile_examples.{pdf,png}
│   ├── fig6_satellite_comparison.{pdf,png}
│   ├── fig7_coverage.{pdf,png}
│   └── graphical_abstract.{pdf,png}
└── docs/
    └── metric_definitions.md       Formal definitions of every metric, MGR
                                    proposition with proofs, MAIR + WSSH derivations
```

## Requirements

Python 3.10 or later. Dependencies:

```
pip install -r requirements.txt
```

The analysis depends on `numpy`, `pandas`, `scipy`, `statsmodels` (for Newey-West
HAC standard errors), `matplotlib` and `requests`.

## Reproducing the analysis

### Option A — from derived data (fast, no network)

The committed CSVs in `data/` are sufficient to reproduce every number in the
manuscript without re-downloading raw EPA, Census or satellite data: running the
pipeline below on the committed `data/analysis_ready.csv` regenerates the
manuscript panels to the digit. Total runtime is approximately five to ten
minutes on a laptop, dominated by the 1,000-replicate within-stratum bootstrap
on 2,292 panels.

The figures committed under `figures/` are the typeset versions used in the
manuscript. Running `make_figures.py` regenerates plain-style versions of each
figure from `data/primary_panel.csv` and overwrites the typeset versions; the
data points and statistics are identical, only the typography differs.

```
python src/compute_metrics.py
python src/compute_wssh.py
python src/compute_mair.py
python src/compute_temporal_trends.py
python src/make_figures.py
python src/make_graphical_abstract.py
```

### Option B — exact rebuild from committed intermediates (canonical)

`src/rebuild_panels.py` regenerates `data/analysis_ready.csv`
**byte-for-byte identical** to the committed copy, using only files already in
this repository — the four county-level v2 inputs and two inclusion-set panels
committed under `data/intermediate/` (documented in `data/README.md`). It assigns
`income_stratum` / `race_stratum` per state-pollutant-year (J = 3, 30/70
cumulative population share) and restricts each axis to the manuscript inclusion
set. This is the canonical exact reproduction of the analytic panel; it needs no
network and no file outside the repository.

```
python src/rebuild_panels.py
python src/compute_metrics.py
python src/compute_wssh.py
python src/compute_mair.py
python src/compute_temporal_trends.py
python src/make_figures.py
python src/make_graphical_abstract.py
```

### Option C — from raw public sources (full pipeline, approximate)

To rebuild the county panel from the original public data sources:

```
python src/download_data.py
python src/build_satellite_panel.py
python src/build_county_panel.py
python src/build_race_panel.py
python src/compute_metrics.py
python src/compute_wssh.py
python src/compute_mair.py
python src/compute_temporal_trends.py
python src/make_figures.py
python src/make_graphical_abstract.py
```

`build_county_panel.py` assembles the county panel using the Census **B19013**
direct median household income for the income axis and population-weighted
satellite PM₂.₅ for the hybrid panel. `download_data.py` retrieves 24 years of
EPA AQS annual concentration files and Census ACS 5-year demographic estimates;
`build_satellite_panel.py` aggregates the WUSTL ACAG V6.GL.03 satellite-fused
PM₂.₅ raster to the county level. Total runtime is approximately one to two
hours, dominated by the satellite raster aggregation; the EPA + Census download
takes 8–12 minutes.

Because the manuscript uses a fixed matched analytic sample, a from-raw rebuild
admits a handful of additional state-years beyond that sample, so it does not
reproduce the manuscript panels exactly; the canonical exact reproduction is via
the committed `analysis_ready.csv` (Option A) or `src/rebuild_panels.py`
(Option B).

## Data sources

Raw inputs (not committed; documented in `data/README.md`):

- **EPA Air Quality System** annual concentration files, 2000–2023:
  https://aqs.epa.gov/aqsweb/airdata/download_files.html
- **U.S. Census ACS 5-year estimates** via the Census Data API:
  https://api.census.gov/data
- **WUSTL Atmospheric Composition Analysis Group V6.GL.03** satellite-fused
  PM₂.₅ product:
  https://registry.opendata.aws/surface-pm2-5-v6gl/

Derived files in `data/` are documented in `data/README.md` with column-level
schemas.

## Metric definitions

`docs/metric_definitions.md` contains the formal definitions of SII, RII, RCI,
the between-group variance and standard deviation, the Theil T index, the mean
log deviation, the MGR, the MAIR generalisation to J ≥ 4, and the WSSH; with
the proposition that the SII residual sum of squares is determined entirely by
MGR² (with proof) and the proof that WSSH is bounded on the unit interval.

## License

The analysis code and the committed derived data are released under the MIT
License (see `LICENSE`). EPA AQS and Census ACS data are public-domain U.S.
government data. The WUSTL ACAG V6.GL.03 product is released under the
Atmospheric Composition Analysis Group's data-use policy.

## Citation

If you use this code or the committed datasets, please cite the accompanying
manuscript. A machine-readable citation record is in `CITATION.cff`.
