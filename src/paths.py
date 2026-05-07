"""Centralised path constants relative to the repository root."""
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
FIG_DIR = REPO_ROOT / "figures"
RAW_DIR = REPO_ROOT / "raw_data"
INTERMEDIATE_DIR = REPO_ROOT / "intermediate"

ANALYSIS_READY = DATA_DIR / "analysis_ready.csv"
PRIMARY_PANEL = DATA_DIR / "primary_panel.csv"
MONITOR_ONLY_PANEL = DATA_DIR / "monitor_only_panel.csv"
RACE_PANEL = DATA_DIR / "race_stratified_panel.csv"
TEMPORAL_TRENDS = DATA_DIR / "temporal_trends.csv"
MAIR_TABLE = DATA_DIR / "mair_generalization.csv"
COVERAGE_TABLE = DATA_DIR / "coverage.csv"

POLLUTANTS = ("PM2.5", "NO2", "O3", "SO2")
