#!/usr/bin/env python3
"""Extract DepMap 24Q4 damaging-mutation indicators for a few genes (VHL, CRBN, DCAF1, CUL2, DDB1)."""
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401
F = PUBLIC / "raw" / "depmap_24q4_OmicsSomaticMutationsMatrixDamaging.csv"  # DepMap 24Q4
OUT = DATA / "degraders-on-3p" / "extract" / "depmap_mut_sel.tsv"
hdr = open(F).readline().rstrip("\n").split(",")
want = {"VHL", "CRBN", "DCAF1", "CUL2", "DDB1", "PBRM1", "BAP1", "SETD2"}
idx = [0] + [i for i, c in enumerate(hdr) if i > 0 and c.split(" (")[0] in want]
d = pd.read_csv(F, usecols=idx, index_col=0)
d.columns = [c.split(" (")[0] for c in d.columns]
d.to_csv(OUT, sep="\t")
print(d.shape, d.sum().to_dict())
