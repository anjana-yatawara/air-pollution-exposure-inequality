# Air pollution exposure inequality across income and racial groups in U.S. states, 2000–2023

This repository contains the analysis code, derived data, and figures that accompany the manuscript *"Air pollution exposure inequality across income and racial groups in U.S. states, 2000–2023."*

The analysis characterizes income- and race-based air-pollution exposure gradients across 42 U.S. states and 24 years using U.S. EPA Air Quality System (AQS) monitor data for four criteria pollutants (PM₂.₅, NO₂, O₃, SO₂) and U.S. Census American Community Survey (ACS) 5-year demographic estimates. In addition to six established inequality metrics (SII, RII, RCI, BGV, Theil, MLD), the analysis defines the **Middle-Group Residual (MGR)**, a signed, dimensionless diagnostic statistic that quantifies the deviation of the middle-income stratum from the SII linear fit on a three-stratum (30 / 40 / 30) population partition.

## Repository structure

```
air-pollution-exposure-inequality/
├── README.md
├── LICENSE
├── CITATION.cff
├── requirements.txt
├── .gitignore
├── src/
│   ├── download_and_prep.py       EPA AQS + Census ACS -> analysis_ready.csv
│   ├── compute_metrics.py         All metrics across the four partition schemes
│   ├── compute_metrics_v2.py      Primary 30/70 J=3 panel with bootstrap CIs
│   └── make_figures.py            Main-body figures from the primary panel
├── data/
│   ├── README.md
│   ├── analysis_ready.csv         12,064 state-pollutant-year observations
│   ├── metrics_all.csv            7,229 panels across J ∈ {3, 4, 5} schemes
│   ├── metrics_v2_primary.csv     2,280 primary 30/70 panels with bootstrap
│   └── (supporting summary CSVs)
├── figures/
│   ├── fig1_national_temporal.{pdf,png}
│   ├── fig2_state_rankings_pm25.{pdf,png}
│   ├── fig3_heatmap.{pdf,png}
│   ├── fig4_mgr_vs_sii.{pdf,png}
│   └── fig5_profile_examples.{pdf,png}
└── docs/
    └── metric_definitions.md
```

## Requirements

Python 3.10 or later. All dependencies are listed in `requirements.txt`:

```
pip install -r requirements.txt
```

The primary dependencies are `numpy`, `pandas`, `scipy`, `matplotlib`, and `requests`.

## Reproducing the analysis

### Option A: reproduce from derived data (fast)

The committed CSVs in `data/` are sufficient to reproduce every number and figure in the manuscript without re-downloading raw EPA or Census files.

```
python src/compute_metrics_v2.py
python src/make_figures.py
```

The first command re-derives `metrics_v2_primary.csv` (the 2,280-row primary panel with bootstrap confidence intervals) from `analysis_ready.csv`. The second command produces all five main-body figures in `figures/` from the primary panel.

### Option B: reproduce from raw sources (full pipeline)

To rebuild `analysis_ready.csv` from the original public data sources:

```
python src/download_and_prep.py
python src/compute_metrics.py
python src/compute_metrics_v2.py
python src/make_figures.py
```

`download_and_prep.py` downloads 24 years of EPA AQS annual concentration files and Census ACS 5-year demographic estimates, then builds the county-level analytic panel. Runtime is approximately 8–12 minutes on a 24-core workstation with a fast network connection. The script caches intermediate files under `pipeline_data/` for instant subsequent reruns.

## Data

Raw sources (not committed; see `data/README.md`):

- EPA Air Quality System annual concentration files: https://aqs.epa.gov/aqsweb/airdata/download_files.html
- U.S. Census ACS 5-year estimates via the Census Data API: https://www.census.gov/programs-surveys/acs/data.html

Derived files in `data/` are documented in `data/README.md` with column-level dictionaries.

## Metric definitions

See `docs/metric_definitions.md` for the formal definitions of SII, RII, RCI, BGV, the Theil T index, MLD, and MGR, together with the ANOVA-type identity relating MGR to the SII residual sum of squares on the three-stratum partition.

## License

The code and derived data are released under the MIT License (see `LICENSE`). Raw EPA and Census data are public-domain U.S. government data.

## Citation

If you use this code or the derived datasets, please cite the accompanying manuscript. A machine-readable citation record is provided in `CITATION.cff`.
