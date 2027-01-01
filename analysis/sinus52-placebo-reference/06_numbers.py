"""Collect every number shown on the page into numbers.json (rounding and derived values computed here)."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES


def kv(name):
    d = {}
    for k, v in pd.read_csv(RES / name, sep="\t", dtype=str, keep_default_na=False).itertuples(index=False):
        for conv in (int, float):
            try:
                v = conv(v)
                break
            except ValueError:
                pass
        if v in ("True", "False"):
            v = v == "True"
        d[k] = v
    return d


ident = kv("identity_summary.tsv")
sex = kv("sex_summary.tsv")
lim = kv("limma_summary.tsv")
ext = kv("external_summary.tsv")
ctl = pd.read_csv(RES / "control_shifts.tsv", sep="\t").set_index("family")
alt = pd.read_csv(RES / "alternatives.tsv", sep="\t")
e4 = pd.read_csv(RES / "e4_recomputed.tsv", sep="\t")
le4 = pd.read_csv(RES / "limma_e4.tsv", sep="\t")
ng = pd.read_csv(RES / "limma_named28.tsv", sep="\t")
perm = pd.read_csv(RES / "limma_perm_null.tsv", sep="\t")
wd = pd.read_csv(RES / "within_subject_sex_diff.tsv", sep="\t")

n = {}
# design and table structure
n["arrays"] = ident["n_arrays"]
n["probes"] = ident["n_probes_matrix"]
n["pairs_dupilumab"] = ident["pairs_Dupilumab"]
n["pairs_placebo"] = ident["pairs_Placebo"]
n["pairs_total"] = ident["pairs_Dupilumab"] + ident["pairs_Placebo"]
n["et_arrays"] = ident["arrays_Dupilumab_early"] + ident["arrays_Placebo_early"]
n["baseline_arrays"] = ident["arrays_Dupilumab_pre"] + ident["arrays_Placebo_pre"]
n["week24_arrays"] = ident["arrays_Dupilumab_post"] + ident["arrays_Placebo_post"]
n["placebo_participants_with_pair_other_than_triplet"] = ident["pairs_Placebo"] - 1
n["e4_rows"] = ident["e4_rows"]
n["e4_numeric_placebo"] = ident["n_numeric_placebo"]
n["e4_nonnumeric_placebo"] = ident["n_nonnumeric_placebo"]
n["e4_numeric_drug"] = ident["n_numeric_drug"]
n["placebo_et_design_rows"] = ident["placebo_et_design_rows"]
# identity
n["placebo_match_et"] = ident["placebo_match_et_reference"]
n["placebo_match_baseline"] = ident["placebo_match_baseline_paired"]
n["placebo_et_max_abs_dev"] = round(ident["placebo_et_max_abs_dev"], 5)
n["drug_match_paired"] = ident["drug_match_paired"]
n["dfc_match_et"] = ident["dfc_match_et_reference"]
n["dfc_match_paired"] = ident["dfc_match_paired"]
n["closed_form_max_abs_diff"] = ident["max_abs_ols_minus_closed_form"]
n["pearson_printed_vs_paired_placebo"] = round(ident["pearson_printed_placebo_vs_paired"], 2)
n["slope_printed_vs_paired_placebo"] = round(ident["slope_printed_placebo_on_paired"], 2)
n["n_alternatives"] = ident["n_alternatives"]
n["alternatives_max_matches"] = ident["alternatives_max_matches"]
n["assignment_others"] = ident["assignment_other_participants"]
n["assignment_max_matches"] = ident["assignment_other_max_matches"]
n["alternatives_table"] = {r.construction: int(r["matches_within_0.005"]) for _, r in alt.iterrows()}
n["outside_range"] = ident["placebo_outside_individual_range"]
n["printed_rule"] = ident["printed_rule_probes"]
n["printed_rule_below"] = ident["printed_rule_below_1p5_paired"]
n["printed_rule_still_above"] = ident["printed_rule_probes"] - ident["printed_rule_below_1p5_paired"]
n["printed_rule_reversed"] = ident["printed_rule_sign_reversed_paired"]
n["dfc_inflated"] = ident["dfc_inflated"]
n["median_abs_printed_dfc"] = round(ident["median_abs_printed_dfc"], 2)
n["median_abs_paired_dfc"] = round(ident["median_abs_paired_dfc"], 2)
n["median_abs_printed_placebo"] = round(ident["median_abs_printed_placebo"], 2)
n["median_abs_paired_placebo"] = round(ident["median_abs_paired_placebo"], 2)
# P values
# one-sided permutation P values (null differences at least as extreme in the observed direction)
n["pearson_p_hybrid"] = round(ident["pearson_printed_p_vs_hybrid_onesided"], 3)
n["pearson_p_clean"] = round(ident["pearson_printed_p_vs_clean_onesided"], 2)
n["p_hybrid_within_0005"] = ident["within_0.0005_printed_p_vs_hybrid_onesided"]
n["p_hybrid_within_005"] = ident["within_0.005_printed_p_vs_hybrid_onesided"]
n["p_hybrid_max_abs"] = round(ident["max_abs_printed_p_vs_hybrid_onesided"], 2)
n["p_hybrid_beyond_005"] = ident["n_printed_p"] - ident["within_0.005_printed_p_vs_hybrid_onesided"]
n["p_hybrid_agree_005"] = ident["agree_p_lt_0.05_printed_vs_hybrid_onesided"]
n["p_clean_agree_005"] = ident["agree_p_lt_0.05_printed_vs_clean_onesided"]
n["pearson_p_hybrid_twosided"] = round(ident["pearson_printed_p_vs_hybrid"], 3)
n["pearson_p_artifact_null"] = round(ident["pearson_printed_p_vs_artifact_in_null"], 2)
n["printed_p_zero"] = ident["printed_p_zero"]
n["printed_p_zero_clean_ge_005"] = ident["printed_p_zero_clean_paired_ge_0.05"]
n["n_perm_pvalue"] = ident["n_perm_pvalue"]
n["geo_last_update"] = ident["geo_last_update"]
# sex check
n["sex_y_probes"] = sex["n_y_probes"]
n["sex_xist_probes"] = sex["n_xist_probes"]
n["sex_gap"] = round(sex["largest_gap"], 2)
n["sex_second_gap"] = round(sex["second_gap"], 2)
n["sex_ambiguous"] = sex["ambiguous_arrays"]
n["sex_baseline"] = {"dupilumab_male": sex["baseline_Dupilumab_M"], "dupilumab_female": sex["baseline_Dupilumab_F"],
                     "placebo_male": sex["baseline_Placebo_M"], "placebo_female": sex["baseline_Placebo_F"]}
n["sex_table_i_exact"] = sex["table_i_reproduced_exactly"]
n["multi_array_participants"] = sex["multi_array_subjects"]
n["sex_discordant_participants"] = sex["sex_discordant_subjects"]
n["sex_concordant_pairs_max_diff"] = round(sex["within_pairs_concordant_max_abs_diff"], 2)
n["sex_et_min_diff"] = round(sex["et_vs_own_min_abs_diff"], 2)
n["n_concordant_pairs"] = int((wd.kind == "baseline-week 24 pair").sum())
n["fingerprint_panel_genes"] = sex["panel_genes_found"]
n["fingerprint_panel_probes"] = sex["panel_probes"]
n["fingerprint_panel_above"] = sex["panel_pairs_above"]
n["fingerprint_loso_above"] = sex["loso_pairs_above"]
n["fingerprint_pairs"] = sex["panel_pairs_total"]
n["fingerprint_et_loso_pre"] = round(sex["et_loso_early_pre"], 2)
n["fingerprint_et_loso_post"] = round(sex["et_loso_early_post"], 2)
n["fingerprint_own_loso_prepost"] = round(sex["et_loso_pre_post"], 2)
n["fingerprint_loso_t99"] = round(sex["et_loso_t99"], 2)
n["fingerprint_panel_et_other_above_999th"] = sex["et_panel_other_above_999th"]
n["fingerprint_et_loso_best_other"] = round(sex["et_loso_early_best_other"], 2)   # closest other patient's array
# corrected signature
n["limma_probes_tested"] = lim["n_probes_tested"]
for v in ["V1", "V2", "V3"]:
    n[f"{v}_pairs_dupilumab"] = lim[f"{v}_pairs_dupilumab"]
    n[f"{v}_pairs_placebo"] = lim[f"{v}_pairs_placebo"]
    n[f"{v}_genomewide"] = lim[f"{v}_genomewide_fdr05"]
    n[f"{v}_e4"] = lim[f"{v}_e4_fdr05_same_sign"]
    n[f"{v}_named"] = lim[f"{v}_named28_fdr05"]
    n[f"{v}_named_nominal"] = lim[f"{v}_named28_nominal05"]
n["V1_genomewide_abs1p5"] = lim["V1_genomewide_fdr05_abs1p5"]
n["V1_e4_nominal"] = lim["V1_e4_nominal05_same_sign"]
n["V1_e4_reversed"] = lim["V1_e4_sign_reversed"]
n["V1_rule_surviving"] = lim["V1_printed_rule_fdr05_same_sign"]
n["V1_named_genes"] = lim["V1_named28_fdr05_genes"].split(",")
n["V1_named_lost_nominal"] = lim["V1_named28_nominal_lost"].split(",")
n["named_total"] = len(ng)
n["n_permutations"] = lim["V1_perm_n"]
n["perm_genomewide_median"] = lim["V1_perm_genomewide_median"]
n["perm_genomewide_q95"] = lim["V1_perm_genomewide_q95"]
n["perm_genomewide_p"] = round(lim["V1_perm_genomewide_p"], 3)
n["perm_e4_median"] = lim["V1_perm_e4_median"]
n["perm_e4_max"] = lim["V1_perm_e4_max"]
n["perm_e4_p"] = round(lim["V1_perm_e4_p"], 3)
n["perm_genomewide_ge_obs"] = int((perm.genomewide_fdr05 >= lim["V1_genomewide_fdr05"]).sum())
n["perm_zero"] = int((perm.genomewide_fdr05 == 0).sum())
genes = {}
for g in ["CPA3", "TPSAB1", "TPSB2", "CST1", "POSTN"]:
    genes[g] = {"printed_dfc": lim[f"gene_{g}_printed_dfc"], "corrected_dfc": round(lim[f"gene_{g}_corrected_dfc"], 2),
                "p": float(f"{lim[f'gene_{g}_p']:.2g}"), "fdr": round(lim[f"gene_{g}_fdr"], 2 if g != "CST1" else 3)}
n["genes"] = genes
# ranges over every Table E4 probe of the three mast-cell genes
mast = le4[le4.gene.isin(["CPA3", "TPSAB1", "TPSB2"])]
n["mast_e4_probes"] = len(mast)
n["mast_corrected_range"] = [round(float(mast.corrected_dfc.min()), 2), round(float(mast.corrected_dfc.max()), 2)]
n["mast_printed_range"] = [float(mast.printed_dfc.min()), float(mast.printed_dfc.max())]
n["mast_fdr_min"] = round(float(mast.corrected_fdr.min()), 2)
n["posctrl_postn_fdr"] = float(f"{lim['posctrl_within_dupilumab_POSTN_fdr']:.2g}")
n["posctrl_cst1_fdr"] = float(f"{lim['posctrl_within_dupilumab_CST1_fdr']:.2g}")
n["within_dupilumab_fdr05"] = lim["within_dupilumab_fdr05"]
n["within_placebo_fdr05"] = lim["within_placebo_fdr05"]
# external comparison
n["ext_genes"] = ext["setA_genes"]
n["ext_rho_corrected_il13"] = round(ext["setA_rho_corrected_dfc_IL13"], 2)
n["ext_p_corrected_il13"] = float(f"{ext['setA_p_corrected_dfc_IL13']:.1g}")
n["ext_rho_corrected_il4"] = round(ext["setA_rho_corrected_dfc_IL4"], 2)
n["ext_rho_corrected_ifng"] = round(ext["setA_rho_corrected_dfc_IFNG"], 2)
n["ext_rho_printed_il13"] = round(ext["setA_rho_printed_dfc_IL13"], 2)
n["ext_rho_printed_ifng"] = round(ext["setA_rho_printed_dfc_IFNG"], 2)
n["ext_rho_artifact_il13"] = round(ext["setA_rho_artifact_IL13"], 2)
n["ext_setB_genes"] = ext["setB_genes"]
n["ext_setB_rho"] = round(ext["setB_rho_corrected_IL13"], 2)
n["ext_setB_p"] = float(f"{ext['setB_p_corrected_IL13']:.1g}")
n["ext_setB_induced"] = ext["setB_il13_induced"]
n["ext_setB_induced_negative"] = ext["setB_il13_induced_negative_corrected"]
n["ext_all_rho"] = round(ext["all_shared_rho_corrected_IL13"], 2)
n["ext_shared_genes"] = ext["shared_genes"]
n["ext_il13"] = {g: round(ext[f"ext_il13_{g}"], 1) for g in ["POSTN", "CST1", "CDH26", "CCL26"]}
# technical controls
n["polya_probes"] = int(ctl.loc["poly-A spike-ins", "n_probes"])
n["polya_diff"] = round(float(ctl.loc["poly-A spike-ins", "mean_difference"]), 2)
n["polya_p"] = round(float(ctl.loc["poly-A spike-ins", "welch_p"]), 3)
n["polya_negative"] = int(ctl.loc["poly-A spike-ins", "probes_negative"])
n["hyb_probes"] = int(ctl.loc["hybridization controls", "n_probes"])
n["hyb_diff"] = round(float(ctl.loc["hybridization controls", "mean_difference"]), 2)
n["hyb_p"] = round(float(ctl.loc["hybridization controls", "welch_p"]), 2)
# per-figure helpers
n["fig_named_fdr_genes"] = int(ng.any_probe_fdr05.sum())
assert n["fig_named_fdr_genes"] == n["V1_named"]
assert n["placebo_match_et"] == n["e4_numeric_placebo"] and n["placebo_match_baseline"] == 0

json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True))
