#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json and add derived values quoted on the page.

Values are stored unrounded; tools/check_numbers.py compares them with the web text at the precision shown.
"""
import json

from slc_common import AN, RES

num = {}
for f in ("numbers_02.json", "numbers_03.json"):
    num.update(json.loads((RES / f).read_text()))

d = {}
# 95% intervals of the pooled and lead effects
for cohort, traits in (("aou", ("rdw", "creatinine")), ("genebass", ("rdw", "creatinine", "cystatin_c"))):
    for t in traits:
        b, s = num[f"{cohort}_d173n_{t}_beta"], num[f"{cohort}_d173n_{t}_se"]
        d[f"{cohort}_d173n_{t}_lo"], d[f"{cohort}_d173n_{t}_hi"] = b - 1.96 * s, b + 1.96 * s
        for pool in ("primary", "missense", "pLoF_ac5", "drop_heaviest", "synonymous_control"):
            m, se = num[f"{cohort}_{t}_{pool}_mean"], num[f"{cohort}_{t}_{pool}_se"]
            d[f"{cohort}_{t}_{pool}_lo"], d[f"{cohort}_{t}_{pool}_hi"] = m - 1.96 * se, m + 1.96 * se
# fractions as percentages
for k, v in list(num.items()):
    if k.startswith("genebass_") and "_fraction" in k and not k.endswith("_p") and not k.endswith("_se"):
        d[k + "_pct"] = 100 * v
# allele frequencies as percentages
for k in ("aou_d173n_rdw_af", "genebass_d173n_rdw_af", "aou_genome_rs111910553_rdw_af", "aou_genome_d173n_rdw_af"):
    d[k + "_pct"] = 100 * num[k]
# D173N's RDW effect relative to its creatinine effect in UK Biobank
d["genebass_d173n_rdw_over_creatinine"] = num["genebass_d173n_rdw_beta"] / num["genebass_d173n_creatinine_beta"]
# burden betas in units of 10^-3 (figure axis)
for k in ("genebass_burden_pLoF_rdw_beta", "genebass_burden_pLoF_creatinine_beta",
          "genebass_burden_pLoF_cystatin_c_beta", "genebass_burden_pLoF_rdw_expected_from_creatinine",
          "genebass_burden_pLoF_rdw_expected_from_cystatin_c"):
    d[k + "_x1000"] = 1000 * num[k]
num["derived"] = d
json.dump(num, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(f"numbers.json: {len(num) - 1} values and {len(d)} derived")
