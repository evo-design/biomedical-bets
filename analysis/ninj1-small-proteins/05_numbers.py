"""Step 5: collect the values the page quotes into numbers.json.

Reads  results/numbers_02.json (size), numbers_03.json (affinity look-ups), numbers_04.json (UKB-PPP)
Writes numbers.json
"""
from common import HERE, RES, read_json, write_json

n = {}
for step in ("02", "03", "04"):
    for k, v in read_json(RES / f"numbers_{step}.json").items():
        if k in n:
            raise KeyError(f"duplicate key {k} in numbers_{step}.json")
        n[k] = v

# derived values quoted on the page
n["hits_le250_frac"] = n["hits_le250"] / n["hits_n"]
n["others_le250_frac"] = n["others_le250"] / n["others_n"]
n["median_ratio_others_over_hits"] = n["others_median_aa"] / n["hits_median_aa"]
n["ninj1_lookups_replicate_pct"] = 100 * n["ninj1_replicate"] / n["ninj1_lookups"]
n["ninj1_groups_without_lookup"] = n["ninj1_groups"] - n["ninj1_lookup_groups"]
n["strat_median_over_hits"] = n["strat_median_of_medians"] / n["hits_median_aa"]
n["ukbppp_target_minus_rest_aa"] = n["ukbppp_targets_median_aa"] - n["ukbppp_rest_median_aa"]
# minor (non-effect) allele frequency of the main mass-spectrometry lead, rs4744177 (chr9:93,119,944)
n["lead_rs4744177_maf"] = 1 - n["lead_9_93119944_A_G_eaf"]
n["lead_rs4744177_maf_nfe"] = 1 - n["lead_9_93119944_A_G_eaf_nfe"]
n["other_not_replicate"] = n["other_lookups"] - n["other_replicate"]
n["ninj1_soluble_pct_others"] = n["others_soluble_pct"]
write_json(n, HERE / "numbers.json")
print(f"numbers.json: {len(n)} values")
