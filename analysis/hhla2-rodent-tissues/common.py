"""Shared settings for analysis/hhla2-rodent-tissues."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

DATA = _DATA / "hhla2-rodent-tissues"
RES = HERE / "results"
FIG = HERE / "figures"
PC = 0.25          # pseudocount (CPM) for log2 contrasts in the tissue-choice search
MAPQ = 10          # minimum mapping quality for counted guinea-pig reads
TISSUE_NAMES = {"ADR": "adrenal", "CER": "cerebellum", "HRT": "heart", "HYP": "hypothalamus", "KID": "kidney",
                "LVR": "liver", "OVR": "ovary", "PIT": "pituitary", "SKN": "skin", "TES": "testis", "THY": "thyroid"}
