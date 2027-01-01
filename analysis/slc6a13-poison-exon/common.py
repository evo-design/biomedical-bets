"""Shared paths for the slc6a13-poison-exon analysis. Inputs live under DATA/slc6a13-poison-exon/dl/ (fetch_data.sh).
Positions are GRCh38. rs10774021 is chr12:240,132 C>T; T is the allele that raises plasma gamma-butyrobetaine."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "slc6a13-poison-exon"
DL = DATA / SLUG / "dl"
OT = DL / "opentargets_26.12"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
GENE = "ENSG00000010379"          # SLC6A13
MANE = "ENST00000343164"          # MANE Select transcript
NMD_TX = "ENST00000542272"        # nonsense-mediated decay transcript carrying the cassette exon
RI_TX = "ENST00000534887"         # retained-intron transcript whose first exon overlaps the cassette exon
EXON = (238171, 238343)           # cassette exon as annotated in ENST00000542272, GRCh38 (acceptor AG, donor GT)
# Exon-level QTLs (GTEx and the brain cohorts, via Open Targets) quantify non-overlapping bins of a flattened exon model.
QTL_BIN = (238171, 238309)        # bin shared by the cassette exon and the first exon of ENST00000534887
QTL_BIN_REST = (238310, 238343)   # rest of the cassette exon (5' part on the minus strand)
QTL_BIN_RI = (238011, 238170)     # intronic bin covered only by the first exon of ENST00000534887
WINDOW = ("12", 100_000, 400_000)  # credible sets overlapping this window are extracted


def write_json(obj, path):
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True)
        f.write("\n")
