#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json and add derived values quoted on the page.

Values are stored unrounded; tools/check_numbers.py compares them with the web text at the precision shown.
"""
import json

from gb_common import AN, RES

num = {}
for f in ("numbers_01.json", "numbers_02.json", "numbers_03.json"):
    num.update(json.loads((RES / f).read_text()))
d = {}
for c in ("30100", "30110"):
    for fit in ("all", "drop_strongest", "drop_largest", "drop_two", "ac3", "worst_loo"):
        b, s = num[f"as_{c}_{fit}_beta"], num[f"as_{c}_{fit}_se"]
        d[f"as_{c}_{fit}_lo"], d[f"as_{c}_{fit}_hi"] = b - 1.96 * s, b + 1.96 * s
    d[f"as_{c}_largest_share_pct"] = 100 * num[f"as_{c}_largest_share"]
    d[f"people_per_allele_{c}"] = num[f"as_{c}_n_samples"] / num[f"as_{c}_total_ac"]
    d[f"people_per_allele_{c}_round100"] = float(round(d[f"people_per_allele_{c}"], -2))
for t in ("mpv", "pdw"):
    b, s = num[f"missense_lead_{t}_beta"], num[f"missense_lead_{t}_se"]
    d[f"missense_lead_{t}_lo"], d[f"missense_lead_{t}_hi"] = b - 1.96 * s, b + 1.96 * s
d["missense_lead_af_pct"] = 100 * num["missense_lead_af"]
# 95% interval of the pLoF burden coefficient for platelet count, with SE recovered from the signed z
b, z = num["burden_pLoF_30080_beta"], num["burden_pLoF_30080_z"]
d["burden_pLoF_30080_lo"], d["burden_pLoF_30080_hi"] = b - 1.96 * b / z, b + 1.96 * b / z
num["derived"] = d
(AN / "numbers.json").write_text(json.dumps(num, indent=1, sort_keys=True) + "\n")
print(f"numbers.json: {len(num) - 1} values and {len(d)} derived")
