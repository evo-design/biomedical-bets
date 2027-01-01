#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json and add derived values quoted on the page.

Values are stored unrounded; tools/check_numbers.py compares them with the web text at the precision shown.
"""
import json

import config as C
from gb_common import AN, RES

num = {}
for f in ("numbers_01.json", "numbers_02.json", "numbers_03.json"):
    num.update(json.loads((RES / f).read_text()))
d = {}


def ci(key):
    b, s = num[key + "_beta"], num[key + "_se"]
    d[key + "_lo"], d[key + "_hi"] = b - 1.96 * s, b + 1.96 * s


for c in C.VARIANT_TRAITS:
    for fit in ("all", "drop_strongest", "drop_largest", "drop_two", "ac3", "worst_loo", "dedup"):
        ci(f"as_{c}_{fit}")
    for part in ("lastexon", "lastexon_drop_tyr828", "earlier", "tyr828", "ac3_drop_strongest"):
        ci(f"{part}_{c}")
    d[f"as_{c}_largest_share_pct"] = 100 * num[f"as_{c}_largest_share"]
    d[f"people_per_allele_{c}"] = num[f"as_{c}_n_samples"] / num[f"as_{c}_total_ac"]
    d[f"people_per_allele_{c}_round100"] = float(round(d[f"people_per_allele_{c}"], -2))
    d[f"ld_{c}_top_af_pct"] = 100 * num[f"ld_{c}_top_af"]
    d[f"as_{c}_abs_all_beta"] = abs(num[f"as_{c}_all_beta"])
d["q93r_af_pct"] = 100 * num["q93r_af"]
d["last_exon_share_pct"] = 100 * (num["canonical_protein_length"] - num["last_exon_first_codon"] + 1) \
    / num["canonical_protein_length"]
num["derived"] = d
(AN / "numbers.json").write_text(json.dumps(num, indent=1, sort_keys=True) + "\n")
print(f"numbers.json: {len(num) - 1} values and {len(d)} derived")
