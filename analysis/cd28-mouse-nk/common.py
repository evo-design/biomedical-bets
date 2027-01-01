"""Shared paths and constants for analysis/cd28-mouse-nk."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

DATA = _DATA / "cd28-mouse-nk"
WORK = DATA / "work"
RES = HERE / "results"
FIG = HERE / "figures"

CD28_ENSG = "ENSG00000178562"
CD28_ENSMUSG = "ENSMUSG00000026012"
CD28_MOUSE_SYM = "Cd28"

# Lineage QC markers for single-cell and proteomics sanity checks
QC_ENSGS = {
    "CD28": "ENSG00000178562",
    "CD3D": "ENSG00000167286",
    "NKG7": "ENSG00000105374",
    "FCGR3A": "ENSG00000203747",
    "CD14": "ENSG00000170458",
}
