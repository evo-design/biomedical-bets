#!/usr/bin/env python3
"""Write numbers.json: every value quoted on the page, from results/numbers_01.json plus derived values.

Values are stored unrounded; tools/check_numbers.py compares them with the web text at the precision shown.
"""
import json

from common import AN, RES

num = json.loads((RES / "numbers_01.json").read_text())
d = {}
# percentages
d["hc_plof_sum_af_pct"] = 100 * num["hc_plof_sum_af"]
d["hc_plof_carrier_pct"] = 100 * num["hc_plof_carrier_frac_approx"]
d["finngen_hap_af_pct"] = 100 * num["finngen_hap_af"]
d["finngen_coding_af_pct"] = 100 * num["finngen_coding_af"]
d["series_mpv_top_share_pct"] = 100 * num["series_mpv_top_share_ac3"]
d["series_plt_top_share_pct"] = 100 * num["series_plt_top_share_ac3"]
# allele frequencies per 10,000 alleles and 1 in N
for k in ("gnomad_top_genome_af", "gnomad_top_exome_af", "gnomad_top_exome_fin_af", "gnomad_second_exome_af",
          "gnomad_second_genome_af"):
    d[k + "_per10k"] = 1e4 * num[k]
d["hc_plof_carriers_one_in"] = 1 / num["hc_plof_carrier_frac_approx"]
# 95% confidence intervals of per-allele and pooled effects
for tag in ("top", "second"):
    for t in ("mpv", "plt", "pdw"):
        b, s = num[f"{tag}_{t}_beta"], num[f"{tag}_{t}_se"]
        d[f"{tag}_{t}_lo"], d[f"{tag}_{t}_hi"] = b - 1.96 * s, b + 1.96 * s
for t in ("mpv", "plt", "pdw"):
    for k in ("lto", "all"):
        b, s = num[f"series_{t}_{k}_beta"], num[f"series_{t}_{k}_se"]
        d[f"series_{t}_{k}_lo"], d[f"series_{t}_{k}_hi"] = b - 1.96 * s, b + 1.96 * s
# ratio of the second allele's MPV effect to the top allele's
d["second_over_top_mpv"] = num["second_mpv_beta"] / num["top_mpv_beta"]
# FinnGen haplotype: z and its frequency relative to p.Arg200Ter in gnomAD Finnish exomes
d["finngen_hap_z"] = num["finngen_hap_beta"] / num["finngen_hap_se"]
d["finngen_coding_z"] = num["finngen_coding_beta"] / num["finngen_coding_se"]
d["finngen_hap_span_kb"] = num["finngen_hap_span_bp"] / 1000
num["derived"] = d
json.dump(num, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(f"numbers.json: {len(num) - 1} values and {len(d)} derived")
