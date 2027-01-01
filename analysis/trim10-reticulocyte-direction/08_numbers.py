#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json and add derived values quoted on the page.

Values are stored unrounded; tools/check_numbers.py compares them with the web text at the precision shown.
"""
import json

from common import AN, RES

num = {}
for f in ("numbers_01.json", "numbers_02.json", "numbers_03.json", "numbers_04.json", "numbers_05.json"):
    num.update(json.loads((RES / f).read_text()))
d = {}
d["carriers_one_in"] = num["hc_plof_n_tested"] / num["hc_plof_sum_ac"]   # participants with a reticulocyte volume
d["carriers_one_in_rounded"] = round(d["carriers_one_in"], -2)
d["hc_plof_n_tested_rounded"] = round(num["hc_plof_n_tested"], -3)
d["hc_plof_caf_pct"] = 100 * num["hc_plof_caf"]
for k in ("mrv", "retic_count", "mcv"):
    b, s = num[f"var_{k}_all_beta"], num[f"var_{k}_all_se"]
    d[f"var_{k}_all_lo"], d[f"var_{k}_all_hi"] = b - 1.96 * s, b + 1.96 * s
num["derived"] = d
json.dump(num, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(f"numbers.json: {len(num) - 1} values and {len(d)} derived")
print({k: round(v, 4) for k, v in d.items()})
