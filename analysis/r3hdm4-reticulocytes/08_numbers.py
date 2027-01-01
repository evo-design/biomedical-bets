#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json and add derived values quoted on the page.

Values are stored unrounded; tools/check_numbers.py compares them with the web text at the precision shown.
"""
import json

from common import AN, RES

num = {}
for f in ("numbers_01.json", "numbers_02.json", "numbers_03.json"):
    num.update(json.loads((RES / f).read_text()))

d = {}
# carriers: summed allele count of HC pLoF variants over the exomes with a reticulocyte measurement (heterozygotes,
# so alleles ~ people)
d["carriers_one_in"] = num["n_exomes_retic_pct"] / num["hc_plof_sum_ac"]
d["carriers_one_in_rounded"] = round(d["carriers_one_in"], -2)
# FinnGen pooled missense effect relative to the UK Biobank truncating effect on the same trait
d["fg_over_ukb_retic_effect"] = num["fg_ivw_beta"] / num["var_retic_pct_all_beta"]
d["hc_plof_caf_pct"] = 100 * num["hc_plof_caf"]
d["n_exomes_rounded_thousands"] = round(num["n_exomes"], -3)
# FinnGen pooled effect, 95% interval
d["fg_ivw_lo"], d["fg_ivw_hi"] = num["fg_ivw_lo"], num["fg_ivw_hi"]
# per-allele IRF effect, 95% interval (all HC variants)
b, s = num["var_irf_all_beta"], num["var_irf_all_se"]
d["var_irf_all_lo"], d["var_irf_all_hi"] = b - 1.96 * s, b + 1.96 * s
b, s = num["var_retic_pct_all_beta"], num["var_retic_pct_all_se"]
d["var_retic_pct_all_lo"], d["var_retic_pct_all_hi"] = b - 1.96 * s, b + 1.96 * s
# range of the hemolysis-model expectation for bilirubin (z scale)
e = [num["hemolysis_expected_bilirubin_from_ANK1_z"], num["hemolysis_expected_bilirubin_from_SPTB_z"]]
d["hemolysis_expected_bilirubin_z_min"], d["hemolysis_expected_bilirubin_z_max"] = min(e), max(e)
e = [num["hemolysis_expected_hba1c_from_ANK1_z"], num["hemolysis_expected_hba1c_from_SPTB_z"]]
d["hemolysis_expected_hba1c_z_min"], d["hemolysis_expected_hba1c_z_max"] = min(e), max(e)
num["derived"] = d
json.dump(num, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(f"numbers.json: {len(num) - 1} values and {len(d)} derived")
print({k: round(v, 4) for k, v in d.items()})
