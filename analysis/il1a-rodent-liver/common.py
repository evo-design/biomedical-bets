"""Shared paths and identifiers for analysis/il1a-rodent-liver (inputs come from shared/paths.py)."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA, REPO  # noqa: E402

SLUG = "il1a-rodent-liver"
DATA = _DATA / SLUG
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
RES.mkdir(exist_ok=True)

# IL1A one-to-one orthologs (Ensembl 75 gene identifiers, as used by the Cardoso-Moreira tables)
CM_SPECIES = {  # species: (file, IL1A gene id, adult liver stages)
    "Human": ("Human.RPKM.txt", "ENSG00000115008", ["teenager", "youngAdult", "youngMidAge", "olderMidAge", "senior"]),
    "Macaque": ("Rhesus.RPKM.txt", "ENSMMUG00000019777", ["P1095", "P3285", "P5475", "P8030"]),
    "Mouse": ("Mouse.RPKM.txt", "ENSMUSG00000027399", ["P63"]),
    "Rat": ("Rat.RPKM.txt", "ENSRNOG00000004575", ["P42", "P112"]),
    "Rabbit": ("Rabbit.RPKM.txt", "ENSOCUG00000008771", ["P84", "P186"]),
    "Opossum": ("Opossum.RPKM.txt", "ENSMODG00000013821", ["164", "194"]),
}
# endothelial markers used to normalize IL1A within sinusoidal endothelial cells
ENDO_MARKERS = ["PECAM1", "CDH5", "KDR", "STAB2", "CLEC4G", "FCGR2B", "EGFL7"]
