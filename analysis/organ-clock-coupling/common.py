"""Shared paths and the compartment marker panel for analysis/organ-clock-coupling."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "organ-clock-coupling"
DL = DATA / SLUG / "dl"
WORK = DATA / SLUG / "work"          # large intermediate (expression matrix), not in the repository
RES = HERE / "results"
GCT = DL / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
SATTR = DL / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
SPHEN = DL / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"

# Seven compartments scored by marker genes (mean of per-gene z-scores within a tissue).
COMP = {
    "Macrophage_Myeloid": ["CD68", "CD163", "C1QA", "C1QB", "C1QC", "AIF1", "TYROBP", "FCER1G", "CSF1R", "MS4A7", "LYZ"],
    "T_NK": ["CD3D", "CD3E", "CD2", "NKG7", "GZMA", "CCL5", "CD8A"],
    "B_Plasma": ["CD79A", "CD79B", "MS4A1", "MZB1", "JCHAIN", "POU2AF1"],
    "Neutrophil": ["FCGR3B", "CSF3R", "CXCR2", "S100A8", "S100A9", "FPR1"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5", "EMCN", "ERG", "FLT1", "TIE1"],
    "VSMC_Pericyte": ["ACTA2", "MYH11", "CNN1", "TAGLN", "DES", "RGS5", "PDGFRB"],
    "Fibroblast": ["DCN", "LUM", "COL1A1", "COL1A2", "COL3A1", "PDGFRA", "FBLN1"],
}


def need(path):
    if not Path(path).exists() or Path(path).stat().st_size == 0:
        raise FileNotFoundError(f"missing input {path}; run analysis/{SLUG}/fetch_data.sh")
    return path
