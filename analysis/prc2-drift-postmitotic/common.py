"""Shared paths and tissue classes for analysis/prc2-drift-postmitotic."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "prc2-drift-postmitotic"
DL = DATA / SLUG / "dl"
WORK = DATA / SLUG / "work"          # beta matrix as float32 (2.3 GB), not in the repository
RES = HERE / "results"
BETA = DL / "GSE223748_datBetaNormalized.csv.gz"
SERIES = DL / "GSE223748_series_matrix.txt.gz"
ANNOT = DL / "hg19_annotErnstLab_v3.csv.gz"
ANAGE = DL / "anage49.csv"
TREE = DL / "MamPhy_fullPosterior_BDvr_Completed_5911sp_topoCons_NDexp_MCC_v2_target.tre"

# GEO source names (tissue) assigned to mitotic and post-mitotic classes
MIT = ["Blood", "Skin", "Ear", "Liver", "Tail", "Spleen", "Fibroblast", "BoneMarrow"]
MIT_STRICT = ["Blood", "Skin", "Ear", "Tail", "Spleen", "BoneMarrow"]
PM = ["CerebralCortex", "Brain", "Cerebellum", "Heart", "Muscle", "Hippocampus", "Striatum", "WholeBrain",
      "NeoCerebralCortex", "FrontalCerebralCortex", "Hypothalamus", "Substantia nigra"]


def need(path):
    if not Path(path).exists() or Path(path).stat().st_size == 0:
        raise FileNotFoundError(f"missing input {path}; run analysis/{SLUG}/fetch_data.sh")
    return path
