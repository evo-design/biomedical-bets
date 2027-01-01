#!/usr/bin/env python3
"""Step 03: collect every number quoted on the page into numbers.json, with derived values computed here.

Reads results/numbers_02.json and results tables (step 02) and results/extract_summary.json (step 01); writes
analysis/erk2-mek-proxy/numbers.json.
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
n2 = json.loads((RES / "numbers_02.json").read_text())
n1 = json.loads((RES / "extract_summary.json").read_text())

d = {}
perm = pd.read_csv(RES / "holdout_perm.tsv", sep="\t").gain_pct
d["perm_q025"] = float(perm.quantile(0.025))
d["perm_q975"] = float(perm.quantile(0.975))
for k in ("GDSC2", "GDSC1"):
    # how much lower the ERK2 coefficient is once the five upstream dependencies are in the model
    full = n2[f"ct__{k}__full__b_erk2"]
    five = n2[f"ct__{k}__plus_five__b_erk2"]
    d[f"{k}_b_erk2_pct_lost_with_five"] = 100 * (1 - five / full)
out = {"01_extract": n1, "02_analysis": n2, "03_derived": d}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(d, indent=1, sort_keys=True))
