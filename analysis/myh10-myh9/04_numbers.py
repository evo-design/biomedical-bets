#!/usr/bin/env python3
"""Step 04: merge results/numbers_02.json and results/numbers_03.json into numbers.json, with derived display values."""
import json
import math

import pandas as pd

import common as c

N = {}
for f in ("numbers_02.json", "numbers_03.json"):
    N.update(json.load(open(c.RES / f)))
N["extract"] = json.load(open(c.RES / "extract_meta.json"))   # counts from step 01 (17p genes, common-essential genes, shapes)


def pct(x):
    return round(100 * x, 1)


D = {}
D["pct_MYH9_below_m05_all"] = pct(N["MYH9_frac_below_m05"])
D["pct_MYH9_below_m05_lowest_fifth"] = pct(N["MYH9_frac_below_m05_lowest_fifth"])
D["pct_MYH9_below_m05_top_fifth"] = pct(N["MYH9_frac_below_m05_top_fifth"])
D["pct_lowest_fifth_17p_retained"] = pct(N["frac_lowest_fifth_17p_retained"])
D["pct_17p_lost_rna_sample"] = pct(N["frac_17p_lost_rna_sample"])
D["pct_MYH10_below_m05"] = pct(N["MYH10_frac_below_m05"])
D["gw_rna_ratio_MYH9_to_second"] = round(N["gw_rna_MYH9_r"] / N["gw_rna_second_r"], 2)
D["perm_ratio_MYH9_to_largest_shuffle"] = round(N["gw_rna_MYH9_r"] / N["perm_max_r_max"], 2)
D["n_17p_lost_test"] = N["H1_test"]["n_17p_lost"]
D["n_17p_kept_test"] = N["H1_test"]["n_17p_kept"]
D["orcs_n_in_depmap_crispr"] = N["orcs_all"]["n"] - N["orcs_n_not_in_depmap_crispr"]
D["n_protein_fits_controls"] = len(N["protein_fits"])
D["rnai_minus_crispr_same_lines"] = round(N["rnai_protein_same_lines"]["coef"] - N["crispr_protein_same_lines"]["coef"], 3)
D["log10_p_H1_all"] = math.floor(math.log10(N["H1_all"]["p"]))
# organoid MYH10 RNA against the DepMap RNA sample (both log2(TPM + 1))
dm_rna = pd.read_csv(c.RES / "depmap_lines.tsv", sep="\t").MYH10_rna.dropna()
org_rna = pd.read_csv(c.RES / "organoids.tsv", sep="\t").MYH10_rna
D["depmap_MYH10_rna_median"] = round(float(dm_rna.median()), 2)
D["depmap_MYH10_rna_q25"] = round(float(dm_rna.quantile(0.25)), 2)
D["pct_organoids_below_depmap_MYH10_q25"] = pct(float((org_rna < dm_rna.quantile(0.25)).mean()))
N["derived"] = D
json.dump(N, open(c.HERE / "numbers.json", "w"), indent=1, sort_keys=True, default=float)
print("wrote numbers.json with", len(N), "top-level entries")
