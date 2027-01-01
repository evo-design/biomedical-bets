#!/usr/bin/env python3
"""Merge the per-step number files (results/n03.json ... n10.json) into analysis/d16her2-heart/numbers.json and add a
few derived values used in the web text. No new computation on raw data happens here."""
import json
from common import *

parts = {"shares": "n03", "abundance": "n04", "gtex_portal": "n05", "baserate_genome": "n06", "controls": "n07",
         "composition": "n08", "junction_uniqueness": "n09", "peptides": "n10"}
N = {k: json.load(open(RES / f"{v}.json")) for k, v in parts.items()}
s, a = N["shares"], N["abundance"]
D = {}
# heart over HER2-positive breast tumour share (medians, default rule)
D["share_ratio_heart_aa_over_her2pos"] = s["heart_aa"]["median_share"] / s["her2pos"]["median_share"]
D["share_ratio_heart_lv_over_her2pos"] = s["heart_lv"]["median_share"] / s["her2pos"]["median_share"]
D["share_ratio_her2pos_over_gtex_aa"] = s["her2pos"]["median_share"] / s["heart_aa"]["median_share"]
D["share_ratio_living_aa_over_gtex_aa_pooled"] = s["living_aa"]["pooled_share"] / s["heart_aa"]["pooled_share"]
D["share_diff_living_aa_minus_her2pos"] = s["living_aa"]["median_share"] - s["her2pos"]["median_share"]
# tumour-to-heart margins (HER2-positive breast over GTEx atrial appendage), three normalisations
for norm in ["erbb2_tpm", "erbb2_hk", "erbb2_jpm"]:
    r = a["ratios"][f"BRCA HER2-positive / Heart AA / {norm}"]
    D[f"margin_{norm}"] = {"total": r["ratio_total"], "total_ci": [r["ratio_total_lo"], r["ratio_total_hi"]],
                           "d16": r["ratio_d16"], "d16_ci": [r["ratio_d16_lo"], r["ratio_d16_hi"]],
                           "d16_over_total": r["d16_over_total"],
                           "d16_over_total_ci": [r["d16_over_total_lo"], r["d16_over_total_hi"]]}
    for h in ["Heart LV", "Aorta"]:
        r2 = a["ratios"][f"BRCA HER2-positive / {h} / {norm}"]
        D[f"margin_{norm}"][f"d16_over_total_vs_{h.replace(' ', '_')}"] = r2["d16_over_total"]
D["d16_over_total_range_all"] = [min(v["d16_over_total"] for v in a["ratios"].values()),
                                 max(v["d16_over_total"] for v in a["ratios"].values())]
D["n_ratio_comparisons"] = len(a["ratios"])
D["n_ratio_comparisons_ci_below_1"] = int(sum(v["d16_over_total_hi"] < 1 for v in a["ratios"].values()))
# SRA heart groups at the 10- and 50-read thresholds (results/share_sensitivity.tsv, written by 03_shares.py)
sens = pd.read_csv(RES / "share_sensitivity.tsv", sep="\t")
sens = sens[(sens.reference == "share") & (sens.source == "sens")]
D["sra_heart_by_threshold"] = {
    f"{g} / {int(r.min_informative)}": {"n_informative": int(r.n_informative), "median_share": float(r.median_share),
                                        "ci": [float(r.ci_lo), float(r.ci_hi)]}
    for g in ["Living AA", "Non-failing LV", "Diseased LV"] for _, r in sens[sens.group == g].iterrows()}
D["peptide_trypsin_len"] = N["peptides"]["junction_peptide_0mc"]["trypsin"]["length"]
N["derived"] = D
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps(D, indent=1))
