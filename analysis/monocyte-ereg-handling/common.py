"""Shared settings for the monocyte-ereg-handling analysis: paths, datasets, and gene panels."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "monocyte-ereg-handling"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)
CELLS = IN / "cells"  # per-cell intermediates (not in the repository)

# label: (CELLxGENE dataset id, species, cell-type column, extra obs columns kept, regex of myeloid cell types kept per cell)
SC = {
    "guilliams": ("e84f2780-51e8-4cfa-8aa0-13bbfef677c7", "human", "cell_type", ["digest", "typeSample", "donor_id"],
                  "monocyte|macrophage|dendritic"),
    "ts": ("53d208b0-2cfd-4366-9866-c3c6114081bc", "human", "cell_type", ["tissue", "assay", "donor_id"], "monocyte|macrophage"),
    "onek1k": ("a3f5651f-cd1a-4d26-8165-74964b79b4f2", "human", "predicted.celltype.l2", ["donor_id"], "Mono|DC"),
    "aida": ("a4be8aed-8456-4be7-9cb4-06ce76bdc0b4", "human", "author_cell_type", ["donor_id", "Country"],
             "Monocyte|DC"),
    "tms10x": ("48b37086-25f7-4ecd-be66-f5bb378e3aea", "mouse", "cell_type", ["tissue", "donor_id"],
               "monocyte|macrophage|keratinocyte|basal cell|bladder"),
    "tmsss2": ("98e5ea9f-16d6-47ec-a529-686e76515e39", "mouse", "cell_type", ["tissue", "donor_id"],
               "monocyte|macrophage|keratinocyte|basal cell|bladder"),
}
HUMAN = ["EREG", "AREG", "HBEGF", "FOS", "FOSB", "JUN", "JUNB", "EGR1", "IER2", "DUSP1", "IL1B", "CXCL8", "CCL3", "CCL4",
         "TNF", "NFKBIZ", "G0S2", "CCL20", "PTX3", "CD14", "LYZ", "FCGR3A"]
MOUSE = ["Ereg", "Areg", "Hbegf", "Fos", "Fosb", "Jun", "Junb", "Egr1", "Ier2", "Dusp1", "Il1b", "Cxcl2", "Ccl3", "Ccl4",
         "Tnf", "Nfkbiz", "G0s2", "Ccl20", "Ptx3", "Cd14", "Lyz2", "Ly6c2"]
IEG = ["FOS", "FOSB", "JUN", "JUNB", "EGR1", "IER2", "DUSP1"]                       # immediate-early (dissociation) genes
ACT = ["IL1B", "CXCL8", "CCL3", "CCL4", "TNF", "NFKBIZ", "G0S2", "CCL20", "PTX3"]    # ex vivo activation genes

EREG_HS, EREG_MM = "ENSG00000124882", "ENSMUSG00000029377"


def log(*a):
    print(*a, flush=True)
