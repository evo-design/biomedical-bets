"""Shared paths and constants for the rasgef1c-microglia analysis."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "rasgef1c-microglia"
OWN = DATA / SLUG                 # downloads and the Census pull (gitignored)
CENSUS = OWN / "census"
DL = OWN / "dl"
HPA = PUBLIC / "data" / "hpa"
RES = HERE / "results"            # small result tables (tracked)
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
CENSUS_VERSION = "2025-11-08"     # long-term-support release
CAP = 3000                        # cells kept per Census sampling group
SEED = 7
MIN_CELLS = 50                    # minimum cells per pseudobulk group
PSEUDO = 0.5                      # pseudocount added to both sides of every ratio (CPM, nCPM or nTPM)

# Genes pulled from the Census: the gene of interest, two clinical microglial targets (controls expected to show no
# microglial selectivity), microglial homeostatic genes (positive controls), myeloid and housekeeping genes, and long
# myeloid genes used to measure how much nuclear capture inflates long genes.
GENES = ["RASGEF1C", "TREM2", "CD33", "SIGLEC11", "P2RY12", "CX3CR1", "TMEM119", "CSF1R", "AIF1", "TYROBP", "C1QA",
         "PTPRC", "ACTB", "FTL", "LYZ", "FCER1G",
         "DPYD", "ARHGAP15", "ATP8B4", "PLXDC2", "LRMDA", "FMN1", "ST6GALNAC3", "SFMBT2", "DOCK4", "MAML3"]
# Cell-type labels are kept if they contain one of these words (myeloid cells, including microglia).
MYELOID_KW = ["microglial", "macrophage", "monocyte", "kupffer", "hofbauer", "dendritic", "langerhans", "neutrophil",
              "mast cell"]


def myeloid_group(ct):
    """Coarse group of a Cell Ontology label (Census cell_type)."""
    c = ct.lower()
    if c == "microglial cell":
        return "microglia"
    if "microglial" in c:
        return "microglia (other label)"
    if any(k in c for k in ["border associated", "perivascular", "central nervous system macrophage",
                            "choroid plexus macrophage", "meningeal macrophage"]):
        return "CNS border macrophage"
    if "kupffer" in c:
        return "Kupffer cell"
    if "hofbauer" in c:
        return "Hofbauer cell"
    if "alveolar macrophage" in c or "lung macrophage" in c:
        return "alveolar or lung macrophage"
    if "macrophage" in c:
        return "other macrophage"
    if "monocyte" in c:
        return "monocyte"
    if "dendritic" in c or "langerhans" in c:
        return "dendritic or Langerhans cell"
    if "neutrophil" in c:
        return "neutrophil"
    if "mast" in c:
        return "mast cell"
    return "other"


PERIPHERAL = ["Kupffer cell", "Hofbauer cell", "alveolar or lung macrophage", "other macrophage", "monocyte",
              "dendritic or Langerhans cell", "neutrophil", "mast cell"]
MONO_MAC = ["Kupffer cell", "Hofbauer cell", "alveolar or lung macrophage", "other macrophage", "monocyte"]
