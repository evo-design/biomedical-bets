#!/usr/bin/env python3
"""Merge results/numbers_02.json into numbers.json and add derived values quoted on the page.

Values are stored unrounded; tools/check_numbers.py compares them with the web text at the precision shown.
"""
import json
import math

from common import AN, RES, write_json

num = json.loads((RES / "numbers_02.json").read_text())
d = {}
af = num["pu_lead_af_eur"]
d["lead_af_pct"] = 100 * af
d["carrier_pct"] = 100 * (1 - (1 - af) ** 2)            # at least one copy, under Hardy-Weinberg proportions
d["homozygote_pct"] = 100 * af ** 2
# upper 95% bound of the creatinine effect as a share of the cystatin C effect (both in standard deviations)
d["creatinine_upper95_frac_of_cystatin"] = ((num["pu_creatinine_beta"] + 1.96 * num["pu_creatinine_se"])
                                            / num["pu_cystatin_c_beta"])
d["creatinine_upper95_pct_of_cystatin"] = 100 * d["creatinine_upper95_frac_of_cystatin"]
d["monocyte_count_vs_cystatin_beta_pct"] = 100 * num["pu_monocyte_count_beta"] / num["pu_cystatin_c_beta"]
# Olink z expected if the standardized effect were the same as in the clinical assay (z scales with sqrt(n))
d["olink_expected_z"] = num["pu_cystatin_c_z"] * math.sqrt(num["olink_n"] / num["pu_cystatin_c_n"])
d["olink_obs_vs_expected_z"] = num["olink_CST3_z"] / d["olink_expected_z"]
# Olink effects of the filtered proteins as a share of the Olink cystatin C effect (same platform and participants)
for p in ("B2M", "PTGDS", "AMBP"):
    d[f"olink_{p}_vs_cst3_beta_pct"] = 100 * num[f"olink_{p}_beta"] / num["olink_CST3_beta"]
d["bv_top_vs_tb_beta_ratio"] = num["bv_top_beta"] / num["bv_tb_scatter_max_abs_beta"]
d["akbari_mono_ssc_vs_other_max"] = num["akbari_mono_ssc_z"] / num["akbari_other_max_abs_z"]
num["derived"] = d
write_json(num, AN / "numbers.json")
print(f"numbers.json: {len(num) - 1} values and {len(d)} derived")
