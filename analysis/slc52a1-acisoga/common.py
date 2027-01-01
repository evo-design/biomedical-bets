"""Shared paths for analysis/slc52a1-acisoga."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DL = DATA / "slc52a1-acisoga" / "dl"
OT = DL / "opentargets_26.12"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

# GRCh38 positions and alleles (Open Targets variant ids: chr_pos_ref_alt; effects are for the alternative allele)
VARIANTS = {
    "rs10445262": ("17", 5039881, "A", "G"),   # non-coding lead of the largest acisoga set
    "rs2304445": ("17", 5033603, "C", "T"),    # SLC52A1 p.Val296Met
    "rs34556430": ("17", 5032312, "G", "A"),   # METSIM acisoga lead
    "rs34548580": ("17", 5048368, "T", "G"),   # lead of the largest X-12688 (N-acetylisoputreanine) set
}
SLC52A1 = "ENSG00000132517"
