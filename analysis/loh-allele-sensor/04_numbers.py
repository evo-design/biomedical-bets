#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json and add the rounded or derived values quoted on the page."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = HERE / "results"
gf = json.load(open(R / "gene_filters.json"))
d = json.load(open(R / "decide.json"))


def pct(x, nd=1):
    return round(100 * x, nd)


der = {
    "I6_pct_of_candidates": pct(d["D1_count_I6"] / d["D1_candidates"]),
    "I24_pct_of_candidates": pct(d["D1_count_I24"] / d["D1_candidates"]),
    # candidates without burst kinetics for at least one allele (that allele uses the fast-switching share g/(1+g))
    "D1_candidates_without_full_kinetics": d["D1_candidates"] - d["D1_candidates_with_kinetics"],
    "nonrp_I6_pct": pct(d["D1_count_I6_nonrp"] / d["D1_candidates_nonrp"]),
    "rp_I6_pct_of_rp": pct(d["D1_count_I6_rp"] / d["D1_candidates_rp"]),
    "median_halflife_h_2dp": round(d["D1_candidates_median_halflife_h"], 2),
    "median_sd_logit_3dp": round(d["D1_candidates_median_sd_logit"], 3),
    "raw100_qual_median_pct": pct(d["raw100_qual_median"]),
    "raw100_qual_min_pct": pct(d["raw100_qual_min"], 2),
    "raw100_qual_max_pct": pct(d["raw100_qual_max"], 2),
    "raw100_others_median_pct": pct(d["raw100_others_median"]),
    "raw100_qual_fit_median_pct": pct(d["raw100_qual_fit_median"], 3),
    "raw100_raw_over_fit_int": int(round(d["raw100_qual_raw_over_fit"])),
    "raw100_qual_binom_max_pct": pct(d["raw100_qual_binom_max"], 2),
    "raw50_qual_median_pct": pct(d["raw50_qual_median"]),
    "raw50_others_median_pct": pct(d["raw50_others_median"]),
    "N1_obs_over_bb": round(d["N1_obs"] / d["N1_exp_bb"], 2),
    "N1_exp_bb_int": int(round(d["N1_exp_bb"])),
    "N1_exp_binomial_int": int(round(d["N1_exp_binomial"])),
    "sim_planted005_median_pct": pct(d["sim_planted005_median_F"], 2),
    "sim_planted02_median_pct": pct(d["sim_planted02_median_F"], 2),
    "imprinted_D1_median_F_unc_pct": pct(d["imprinted_D1_median_F_unc"]),
    "tcga_frac_loss_any_I6_arm_pct": pct(d["tcga_frac_loss_any_I6_arm"]),
    "sim_null_max_pct": pct(d["sim_null_max_F"], 3),
    "bimodal_mono_pct": pct(d["bimodal_D1_median_frac_deep_cells_mono"], 0),
    "bimodal_median_umis_int": int(round(d["bimodal_D1_median_mean_umis"])),
    "raw100_spearman_2dp": round(d["raw100_spearman_raw_vs_I6"], 2),
    "sens_I6_min": min(d[k] for k in d if k.startswith("sens_") and k.endswith("_I6")),
    "sens_I6_max": max(d[k] for k in d if k.startswith("sens_") and k.endswith("_I6")),
}
# burst kinetics among the genes that qualify at 6 h (an allele without kinetics uses the fast-switching share g/(1+g))
import pandas as pd  # noqa: E402
_c = pd.read_csv(R / "candidates_D1.tsv", sep="\t")
_q = _c[_c.human_symbol.isin(d["D1_I6_qualifiers"])]
assert len(_q) == d["D1_count_I6"]
der["I6_qualifiers_kinetics_both_alleles"] = int((_q.kappa_c57.notna() & _q.kappa_cast.notna()).sum())
der["I6_qualifiers_kinetics_neither_allele"] = int((_q.kappa_c57.isna() & _q.kappa_cast.isna()).sum())
# very overdispersed candidates: how many have cells with at least 50 UMIs, and in how many most such cells are monoallelic
_b = pd.read_csv(R / "bimodal_D1.tsv", sep="\t")
assert len(_b) == d["bimodal_D1_n"]
der["bimodal_n_with_deep_cells"] = int(_b.frac_deep_cells_mono.notna().sum())
der["bimodal_n_mono_in_most_deep_cells"] = int((_b.frac_deep_cells_mono > 0.5).sum())
for ds in ("D2", "D3", "D4"):
    der[f"rep_{ds}_pct"] = pct(d[f"rep_{ds}_also_qualify"] / d[f"rep_{ds}_evaluable"])
    der[f"rep_{ds}_base_pct"] = pct(d[f"rep_{ds}_candidates_qualify"] / d[f"rep_{ds}_candidates"])
    der[f"rep_{ds}_var_ratio_2dp"] = round(2 ** d[f"rep_{ds}_median_log2_var_ratio"], 2)
    der[f"rep_{ds}_depth_ratio_2dp"] = round(d[f"rep_{ds}_median_depth_ratio"], 2)
    der[f"rep_{ds}_spearman_2dp"] = round(d[f"rep_{ds}_spearman_var_vs_D1"], 2)
for a in ("3p", "17p", "9p", "13q", "18q"):
    der[f"tcga_loss_{a}_pct"] = pct(d[f"tcga_loss_frac_{a}"])

import common as C  # noqa: E402

par = {"max_frac_beyond_2to1": C.Q, "molecules_per_tpm": C.M_CENTRAL / 1e6, "mrna_per_cell_central": C.M_CENTRAL, "mrna_per_cell_sensitivity": list(C.M_SENS),
       "filter_time_h": C.TAU_F, "min_mean_umis": C.MIN_MEAN_N, "min_cells_ge5_umis": C.MIN_CELLS5,
       "fit_min_cells_ge5": C.FIT_MIN_CELLS5, "h1_tpm": C.H1_TPM, "h1_tissues": C.H1_NTIS, "h2_max_afc": C.H2_AFC}
out = {"parameters (common.py)": par, "gene filters (01_gene_table.py)": gf, "decide (03_decide.py)": d, "derived (04_numbers.py)": der}
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(der, indent=1, sort_keys=True))
