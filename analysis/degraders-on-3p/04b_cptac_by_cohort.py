#!/usr/bin/env python3
"""Per-cohort median protein difference (3p loss minus intact) for CRBN, VHL and DCAF1 in CPTAC (from 04_cptac.py tables)."""
import json, os
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401
HERE = os.path.dirname(os.path.abspath(__file__))
R = f"{HERE}/results"
INT = DATA / "degraders-on-3p" / "intermediate"  # per-sample tables written by 04_cptac.py
lg = pd.read_csv(f"{INT}/cptac_e3_long.tsv", sep="\t")
st = pd.read_csv(f"{INT}/cptac_3p_status.tsv", sep="\t")
x = lg.merge(st[["cohort", "sample", "status"]], on=["cohort", "sample"])
out = {}
rows = []
for g in ["CRBN", "VHL", "DCAF1"]:
    y = x[(x.gene == g) & (x.status != "between")].dropna(subset=["protein"])
    t = y.groupby(["cohort", "status"]).protein.agg(["median", "size"]).unstack()
    t = t[(t[("size", "loss")] >= 3) & (t[("size", "intact")] >= 3)]
    d = t[("median", "loss")] - t[("median", "intact")]
    for c, v in d.items():
        rows.append({"gene": g, "cohort": c, "diff_median_log2": v})
    out[g] = {"cohorts": int(len(d)), "lower_in_loss": int((d < 0).sum()), "by_cohort": {k: round(float(v), 3) for k, v in d.items()}}
pd.DataFrame(rows).to_csv(f"{R}/cptac_by_cohort.tsv", sep="\t", index=False)
json.dump(out, open(f"{R}/numbers_cptac_by_cohort.json", "w"), indent=1)
print(json.dumps({g: {k: v for k, v in o.items() if k != "by_cohort"} for g, o in out.items()}))
