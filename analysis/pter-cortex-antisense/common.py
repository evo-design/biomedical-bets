"""Shared paths and constants for analysis/pter-cortex-antisense."""
import json  # noqa: F401
import sys
from pathlib import Path

import numpy as np  # noqa: F401
import pandas as pd  # noqa: F401

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "shared"))
from paths import DATA  # noqa: E402,F401

RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / "pter-cortex-antisense"

# GRCh38, 1-based inclusive
I = (16511046, 16513733)             # GTEx v11 PTER exon 6
C1QL3_LAST = (16510763, 16514707)    # last exon of C1QL3-202 (ENST00000718439.2), minus strand
C1QL3_EX1 = (16520478, 16521885)
C1QL3_INTRON = (16514708, 16520477)
PTER_EX5 = (16505020, 16505160)
C1QL3_END = 16511980                 # main 3' end cluster of C1QL3-direction long reads
