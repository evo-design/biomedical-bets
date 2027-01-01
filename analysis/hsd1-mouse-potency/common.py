"""Shared settings for the hsd1-mouse-potency analysis: paths and target names."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "hsd1-mouse-potency"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

BINDINGDB_ZIP = IN / "BindingDB_All.zip"          # Zenodo record 14224599
BINDINGDB_MD5 = "92249877c504b531b473a747e4e96ff8"
SLIM = IN / "bindingdb_slim.tsv.gz"                # written by 01_extract.py
CHEMBL_DB = IN / "chembl" / "chembl_37.db"
CHEMBL_AGG = IN / "chembl37_panels_agg.tsv.gz"     # written by 01_extract.py
CHEMBL_HSD = IN / "chembl37_hsd1_rows.tsv.gz"      # written by 01_extract.py

HSD = "11-beta-hydroxysteroid dehydrogenase 1"
HSD_ACC = {"P28845": "hHSD1", "P50172": "mHSD1"}
MIN_PAIRS, MIN_DISTINCT = 12, 4                    # panel eligibility: compounds, distinct values per species
NARROW_LOG_SPAN = 1.7                              # narrow series: human IC50 span below 10^1.7 (about 50-fold)
