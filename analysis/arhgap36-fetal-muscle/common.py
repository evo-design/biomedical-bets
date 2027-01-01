"""Shared paths and constants for analysis/arhgap36-fetal-muscle."""
import sys
from pathlib import Path

AN = Path(__file__).resolve().parent
REPO = AN.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from paths import DATA  # noqa: E402

SLUG = "arhgap36-fetal-muscle"
DL = DATA / SLUG / "dl"
RES = AN / "results"
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
RES.mkdir(exist_ok=True)

# Marker genes of the five composition scores (z-scored log2(TPM + 1), averaged within each score).
SCORES = {"denerv": ["CHRNG", "CHRNA1", "RUNX1", "MUSK", "SCN5A", "NCAM1"],   # denervation / junction remodeling
          "fap": ["PDGFRA", "CD34", "MFAP5"],                                 # fibro-adipogenic progenitors
          "endo": ["PECAM1", "CDH5", "VWF"],                                  # endothelium
          "immune": ["PTPRC", "CD68"],                                        # immune cells
          "parench": ["ACTA1", "CKM"]}                                        # myofiber content
# Fetal muscle genes known to return in aged or denervated adult muscle, used as comparators.
FETAL_COMPARATORS = ["MYH3", "MYH8", "CHRNG", "MYOG"]
GENES = sorted({"ARHGAP36", "MYH7", "MYH2", *FETAL_COMPARATORS, *[g for v in SCORES.values() for g in v]})
