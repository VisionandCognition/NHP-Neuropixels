"""Paths for the DataDashboard. Server moved vs03 -> vs04; change ROOT here only."""
import os
from pathlib import Path

ROOT = Path(os.environ.get("NPX_ROOT", "/media/NETDISKS/VS04/VS04_6/Neuropixels_NHP"))
MONKEY = "m032"
DATA_COLLECTION = ROOT / "Data_collection" / MONKEY
SORT_ROOT = ROOT / "Data_analysis" / "SpikeSorting" / MONKEY
SORT_MANIFEST = ROOT / "Data_analysis" / "SpikeSorting" / "_manifest.csv"
SACCADE_DATA = ROOT / "Data_analysis" / "SaccadeDirection" / "data"

REPO = Path(__file__).resolve().parent.parent
ANATOMY_CSV = REPO / "SaccadeDirection" / "anatomy" / "anatomy_template_clusters_hierarchical.csv"
CATALOG = Path(__file__).resolve().parent / "cache" / "catalog.json"
