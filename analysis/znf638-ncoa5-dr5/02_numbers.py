#!/usr/bin/env python3
"""Step 02: collect every number shown on the page into numbers.json (from results/ only)."""
import json

import pandas as pd

from common import HERE, RES

c = json.load(open(RES / "compute.json"))
NM = pd.read_csv(RES / "depmap_named.tsv", sep="\t")
prot = pd.read_csv(RES / "proteomics_pairs.tsv", sep="\t")
N = {"compute": c, "depmap_named": NM.to_dict(orient="records"), "proteomics": prot.to_dict(orient="records")}

h = {}
for k, v in c.items():
    if isinstance(v, float):
        if k.endswith("_r") or k.endswith("_z") or "effect" in k:
            h[k] = round(v, 3)
        elif "frac" in k:
            h[k + "_pct"] = round(100 * v, 1)
h["perturb_ZNF638_TNFRSF10B_pct_ge"] = round(100 * c["perturb_ZNF638_TNFRSF10B_frac_ge"], 1)
h["perturb_ZNF638_n_ge"] = int(round(c["perturb_ZNF638_TNFRSF10B_frac_ge"] * c["perturb_n_compared"]))
h["a172_pct_more_negative"] = round(100 * c["a172_ZNF638_cns_fraction_more_negative"], 0)
h["depmap_n_partners"] = c["depmap_n_genes"] - 1
h["hap1_n_partners"] = c["hap1_n_genes"] - 1
h["depmap_n_lines_about"] = int(round(c["depmap_n_lines"], -2))
h["pattern_n_tested_about"] = int(round(c["pattern_all_n_tested"], -3))
N["headline"] = h

with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
print("02_numbers: wrote numbers.json")
