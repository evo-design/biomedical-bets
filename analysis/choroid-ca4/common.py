"""Shared paths and constants for the choroid-ca4 analysis."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO, DATA  # noqa: E402,F401

SLUG = "choroid-ca4"
OWN = DATA / SLUG                 # downloads and the Census pull (gitignored)
CENSUS = OWN / "census"
DL = OWN / "dl"
RES = HERE / "results"            # small result tables (tracked)
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
CENSUS_VERSION = "2025-11-08"
PC = 0.01                         # pseudocount (CP10K) added to both medians of a ratio
MIN_CELLS = 20                    # minimum cells per pseudo-bulk
NBOOT = 2000                      # bootstrap resamples
# replication test in Cowan et al. 2020: RPE-choroid endothelium must exceed both retinal and adult brain endothelium
# at least this many times, on the raw and the CDH5-normalized scale
COWAN_MIN_RATIO = 3
# 16 pan-endothelial genes for the median-of-ratios normalizer (genes with a brain-reference median below 0.1 CP10K
# are dropped from the factor)
PANEC = ["PECAM1", "CDH5", "ERG", "FLI1", "EGFL7", "ESAM", "TIE1", "TEK", "KDR", "ROBO4", "MMRN2", "CLEC14A", "CD93",
         "PTPRB", "ECSCR", "SOX18"]
GENES = ["CA4", "PLVAP", "ACE"] + PANEC
# Census datasets referred to by name
CHOROID_NUC = "1a9f3b38-b86d-416d-bbdc-9058ad3ff42d"   # RPE/choroid atlas, nuclei
CHOROID_CELL = "5ed90bc0-12f3-4354-b314-0ce0dbb96458"  # RPE/choroid atlas, cells
COWAN = "ccfdcad0-7104-46b9-addf-fd66a2a15907"         # Cowan et al. 2020, retina and RPE/choroid
MONAVAR = "9f1a899f-05a0-44c5-8aa9-39df61ae4324"       # Monavarfeshani et al. 2023, posterior segment
JORSTAD = "Transcriptomic cytoarchitecture reveals principles of human neocortex organization"
SILETTI = "Human Brain Cell Atlas v1.0"
