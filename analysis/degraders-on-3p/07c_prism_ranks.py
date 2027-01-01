#!/usr/bin/env python3
"""Ranks of BET inhibitors and IMiDs in the CRBN-mRNA ranking (results/prism_rank_CRBN.tsv); rank 1 = strongest
sensitivity correlation with CRBN mRNA."""
import json, os
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401
HERE = os.path.dirname(os.path.abspath(__file__))
R = pd.read_csv(f"{HERE}/results/prism_rank_CRBN.tsv", sep="\t")
# BET inhibitors: every compound in the PRISM 24Q2 compound list whose primary mechanism is BET bromodomain inhibition,
# i.e. MOA "BROMODOMAIN INHIBITOR" with a BET target (BRD2, BRD3, BRD4, or BRDT) or a blank target field (all such
# compounds are BET inhibitors), plus apabetalone (a BD2-selective BET inhibitor annotated by its downstream effect).
# Excluded: ARV-825 (the degrader under test), the pan-bromodomain probe bromosporine, inhibitors of non-BET
# bromodomains (BRD9, CREBBP/EP300, BRPF, BAZ2, PBRM1/SMARCA4), and drugs with BRD4 only as an off-target
# (LY303511, BI-2536, TG-101348).
BET = ["OTX015", "I-BET151", "I-BET-762", "JQ1-(+)", "CPI-203", "CPI-0610", "PLX51107", "INCB-057643", "MIVEBRESIB",
       "BMS-986158", "AZD5153", "TEN-010", "BET-BAY-002", "PFI-1", "OXF-BD-02", "XD-14", "ABBV-744", "APABETALONE"]
# Cereblon-binding immunomodulatory drugs and cereblon E3 ligase modulators (CELMoDs) in the screen.
IMID = ["LENALIDOMIDE", "POMALIDOMIDE", "THALIDOMIDE", "IBERDOMIDE", "AVADOMIDE", "CC-92480"]
out = {}
for lab, names in [("bet", BET), ("imid", IMID)]:
    m = R[R.name.str.upper().isin(names)]
    out[lab] = {"n_compounds": int(m.name.str.upper().nunique()), "n_profiles": int(len(m)), "best_rank": int(m["rank"].min()),
                "worst_rank": int(m["rank"].max()), "ranks": {n: int(r) for n, r in zip(m.name, m["rank"])}}
out["n_treatments"] = int(len(R))
json.dump(out, open(f"{HERE}/results/numbers_prism_ranks.json", "w"), indent=1)
print(json.dumps(out, indent=1))
