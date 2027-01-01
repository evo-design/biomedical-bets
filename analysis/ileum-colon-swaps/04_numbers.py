"""Step 04: collect every number shown on the page into numbers.json (light; reads results/ only)."""
import json

import pandas as pd

from common import HERE, RES

ide = json.load(open(RES / "identity.json"))
met = json.load(open(RES / "metaplasia.json"))
geo = json.load(open(RES / "geo_record.json"))
core = pd.read_csv(RES / "core_pairs.tsv", sep="\t")
rp = pd.read_csv(RES / "reciprocal_patients.tsv", sep="\t")
grid = pd.read_csv(RES / "cutoff_grid.tsv", sep="\t")


def r(x, d=2):
    return round(float(x), d)


N = {}
N["dataset"] = {
    "biopsies": ide["n_biopsies"], "patients": ide["n_patients"], "ileum_labelled": ide["n_ileum_labelled"],
    "colon_labelled": ide["n_colon_labelled"], "title_region_disagreements": ide["title_region_disagreements"],
    "genes_with_symbol": ide["n_genes_log2cpm"], "series_last_update": geo["GSE193677"]["Series_last_update_date"],
    "counts_file_date": geo["GSE193677"]["listing_dates"]["GSE193677_MSCCR_Biopsy_counts.txt.gz"],
}
h = ide["healthy_refs"]
N["healthy"] = {
    "ileum_n": h["ileum"]["n"], "rectum_n": h["rectum"]["n"],
    "ileum_HOXA13_median": r(h["ileum"]["HOXA13_median"]), "rectum_HOXA13_median": r(h["rectum"]["HOXA13_median"]),
    "ileum_FABP6_median": r(h["ileum"]["FABP6_median"]), "rectum_FABP6_median": r(h["rectum"]["FABP6_median"]),
    "ileum_SATB2_median": r(h["ileum"]["SATB2_median"]), "rectum_SATB2_median": r(h["rectum"]["SATB2_median"]),
    "cecum_HOXA13_median": r(h["cecum_HOXA13_median"]),
    "HOXA13_cut": r(ide["ruleA_cuts"]["HOXA13"]), "FABP6_cut": r(ide["ruleA_cuts"]["FABP6"]),
}
bl, ba = ide["ruleB_log2cpm"], ide["ruleB_adjusted"]
N["rules"] = {
    "A_distal": len(ide["ruleA_reciprocal_distal"]), "A_any_colon": len(ide["ruleA_reciprocal_any_colon"]),
    "B_log2cpm": len(bl["reciprocal_all"]), "B_adjusted": len(ba["reciprocal_all"]),
    "B_log2cpm_inflamed": len(bl["reciprocal_inflamed_colon"]), "B_adjusted_inflamed": len(ba["reciprocal_inflamed_colon"]),
    "programs": len(ide["programs_reciprocal"]),
    "union": ide["union_flagged_patients"], "all_rules": ide["all_five_rules_patients"],
    "A_ileum_labelled_colonic": ide["ruleA_ileum_labelled_colonic_n"],
    "B_ileum_labelled_colonic": bl["ileum_labelled_colonic_n"],
    "B_adjusted_ileum_labelled_colonic": ba["ileum_labelled_colonic_n"],
    "programs_ileum_labelled_colonic": ide["programs_ileum_labelled_colonic"],
    "programs_ileum_labelled_colonic_hoxa13_high": ide["programs_ileum_labelled_colonic_hoxa13_high"],
    "programs_ileum_labelled_colonic_hoxa13_low": ide["programs_ileum_labelled_colonic_hoxa13_low"],
    "A_colon_labelled_ileal": ide["ruleA_colon_labelled_ileal_n"],
    "B_colon_labelled_ileal": bl["colon_labelled_ileal_n"],
    "programs_colon_labelled_ileal": ide["programs_colon_labelled_ileal"],
    "B_unpaired_colon_ileal_patients": bl["unpaired_colon_ileal_patients"],
    "grid_n": ide["grid_n"], "grid_min": ide["grid_reciprocal_any_colon_min"],
    "grid_max": ide["grid_reciprocal_any_colon_max"], "grid_core_retained_min": ide["grid_core_retained_min"],
    "grid_HOXA13_lo": float(grid.HOXA13_cut.min()), "grid_HOXA13_hi": float(grid.HOXA13_cut.max()),
    "grid_FABP6_lo": float(grid.FABP6_cut.min()), "grid_FABP6_hi": float(grid.FABP6_cut.max()),
}
ch = ide["chance_ruleA_any_colon"]
cp = ide["chance_programs"]
N["chance"] = {
    "A_population": ch["population_patients"], "A_expected": r(ch["expected"], 1), "A_observed": ch["observed"],
    "A_p": float(f"{ch['p']:.1g}"), "A_patients_colon_ileal": ch["patients_colon_ileal"],
    "A_patients_ileum_colonic": ch["patients_ileum_colonic"],
    "A_distal_expected": r(ide["chance_ruleA_distal"]["expected"], 1),
    "A_distal_observed": ide["chance_ruleA_distal"]["observed"],
    "B_log2cpm_expected": r(ide["chance_ruleB_log2cpm"]["expected"], 1),
    "B_adjusted_expected": r(ide["chance_ruleB_adjusted"]["expected"], 1),
    "programs_expected": r(cp["expected"], 1), "programs_observed": cp["observed"], "programs_p": float(f"{cp['p']:.1g}"),
}
pg = ide["programs"]
N["programs"] = {
    "genes": pg["n_genes"], "train_biopsies": pg["n_train_biopsies"], "train_patients": pg["n_train_patients"],
    "cv_n": pg["cv_n"], "cv_agree": pg["cv_agree"], "cv_opposite": len(pg["cv_opposite"]),
    "cv_intermediate": pg["cv_intermediate"],
    "healthy_ileum_colonic_p95": r(pg["healthy_ileum"]["colonic_p95"]),
    "healthy_colon_ileal_p95": r(pg["healthy_colon"]["ileal_p95"]),
    "exchange_n": ide["programs_exchange_n"], "rotation_n": ide["programs_rotation_n"],
}
N["core"] = {
    "patients": len(ide["ruleA_reciprocal_distal"]), "samples": ide["core_flagged_samples"],
    "share_of_biopsies_pct": r(100 * ide["core_flagged_samples"] / ide["n_biopsies"], 1),
    "colon_HOXA13_lo": r(ide["core_colon_HOXA13_range"][0]), "colon_HOXA13_hi": r(ide["core_colon_HOXA13_range"][1]),
    "colon_FABP6_lo": r(ide["core_colon_FABP6_range"][0], 1), "colon_FABP6_hi": r(ide["core_colon_FABP6_range"][1], 1),
    "ileum_HOXA13_lo": r(ide["core_ileum_HOXA13_range"][0], 1), "ileum_HOXA13_hi": r(ide["core_ileum_HOXA13_range"][1], 1),
    "ileum_FABP6_lo": r(ide["core_ileum_FABP6_range"][0], 1), "ileum_FABP6_hi": r(ide["core_ileum_FABP6_range"][1], 1),
    "colon_SATB2_lo": r(ide["core_colon_SATB2_range"][0], 1), "colon_SATB2_hi": r(ide["core_colon_SATB2_range"][1], 1),
    "colon_programs_ileal": ide["core_colon_programs_ileal"], "ileum_programs_colonic": ide["core_ileum_programs_colonic"],
    "ileum_programs_colonic_hoxa13_high": ide["core_ileum_programs_colonic_hoxa13_high"],
    "colon_colonic_prog_hi": r(ide["core_colon_colonic_prog_range"][1]),
    "colon_colonic_prog_lo": r(ide["core_colon_colonic_prog_range"][0]),
    "colon_ileal_prog_lo": r(ide["core_colon_ileal_prog_range"][0]),
    "colon_ileal_prog_hi": r(ide["core_colon_ileal_prog_range"][1]),
    "ileum_ileal_prog_lo": r(ide["core_ileum_ileal_prog_range"][0]),
    "ileum_ileal_prog_hi": r(ide["core_ileum_ileal_prog_range"][1]),
    "ileum_colonic_prog_lo": r(ide["core_ileum_colonic_prog_range"][0]),
    "ileum_colonic_prog_hi": r(ide["core_ileum_colonic_prog_range"][1]),
    "colon_rectum": ide["core_colon_regions"].get("Rectum", 0), "colon_sigmoid": ide["core_colon_regions"].get("Sigmoid", 0),
    "colon_left": ide["core_colon_regions"].get("LeftColon", 0),
    "uc": ide["core_disease"].get("UC", 0), "cd": ide["core_disease"].get("CD", 0),
    "colon_inflamed": ide["core_colon_typere"].get("I", 0), "ileum_noninflamed": ide["core_ileum_typere"].get("NonI", 0),
    "with_other_colonic_biopsy": ide["core_patients_with_other_colonic_biopsy"],
    "samples_all_biopsies": ide["core_samples_n"], "samples_sex_match": ide["core_samples_sex_match"],
}
N["sex"] = {"mismatch": ide["sex_mismatch_n"], "unclear": ide["sex_unclear_n"],
            "called": ide["n_biopsies"] - ide["sex_unclear_n"], "union_consistent": ide["union_sex_consistent"]}
pld = ide["pouch_like_disease"]
N["pouch_like"] = {"patients": ide["pouch_like_patients"], "paper_pouch_patients": 18,
                   "ibd": pld.get("UC", 0) + pld.get("CD", 0), "control": pld.get("Control", 0)}
u = ide["unaffected"]
N["unaffected"] = {"genes": u["n_genes"], "inflamed_r": r(u["inflamed_vs_noninflamed_colon_r"], 4),
                   "inflamed_max_change": r(u["inflamed_vs_noninflamed_colon_max_abs_change"], 2),
                   "segment_r": r(u["ileum_vs_colon_r"], 4), "segment_max_change": r(u["ileum_vs_colon_max_abs_change"], 2)}

w, c, cc, cd = met["gse193677_with_swaps"], met["gse193677_cleaned"], met["gse193677_cleaned_composite"], met["gse193677_cleaned_distal"]
hc = met["highest_colonic"]
N["metaplasia"] = {
    "score_genes": w["score_genes"], "top_shown": 20,
    "inflamed_n": met["inflamed_dedup_n"], "ileal_A_in_inflamed": met["inflamed_dedup_ileal_A"],
    "ileal_B_in_inflamed": met["inflamed_dedup_ileal_B"],
    "top5_ileal": met["top5_ileal_A"], "top5_core": met["top5_core_patient"], "top10_ileal": met["top10_ileal_A"],
    "highest_colonic_rank": met["highest_colonic_rank"], "highest_colonic_HOXA13": r(hc["HOXA13"]),
    "highest_colonic_FABP6": r(hc["FABP6"]), "highest_colonic_SATB2": r(hc["SATB2"]),
    "cleaned_n": c["n"], "cleaned_composite_n": cc["n"], "cleaned_distal_n": cd["n"],
    "jsu_gmm_with": r(w["shape_score"]["JSU_minus_GMM2"], 1), "jsu_gmm_clean": r(c["shape_score"]["JSU_minus_GMM2"], 1),
    "jsu_gmm_clean_composite": r(cc["shape_score"]["JSU_minus_GMM2"], 1),
    "jsu_gmm_clean_distal": r(cd["shape_score"]["JSU_minus_GMM2"], 1),
    "resid_jsu_gmm_with": r(w["shape_residual"]["JSU_minus_GMM2"], 1),
    "resid_jsu_gmm_clean": r(c["shape_residual"]["JSU_minus_GMM2"], 1),
    "resid_jsu_gmm_clean_composite": r(cc["shape_residual"]["JSU_minus_GMM2"], 1),
    "resid_norm_gmm_with": r(w["shape_residual"]["normal_minus_GMM2"], 1),
    "resid_norm_gmm_clean": r(c["shape_residual"]["normal_minus_GMM2"], 1),
    "skew_clean": r(c["shape_score"]["skewness"], 1),
    "r_satb2_with": r(w["r_score_SATB2"]), "r_satb2_clean": r(c["r_score_SATB2"]),
    "r_satb2_clean_distal": r(cd["r_score_SATB2"]),
    "R2_with": r(w["R2_paneth_pyloric"]), "R2_clean": r(c["R2_paneth_pyloric"]),
    "partial_with": r(w["partial_r_score_SI_given_paneth_pyloric"]),
    "partial_clean": r(c["partial_r_score_SI_given_paneth_pyloric"]),
    "healthy_rectum_n": met["healthy_rectum_n"], "above_healthy_max": met["cleaned_distal_above_healthy_rectum_max"],
    "above_healthy_max_pct": r(100 * met["cleaned_distal_above_healthy_rectum_max"] / cd["n"], 1),
    "clean_top10_HOXA13_min": r(met["clean_top10_HOXA13_min"]),
    "clean_top10_SATB2_median": r(met["clean_top10_SATB2_median"], 1),
    "clean_all_SATB2_median": r(met["clean_all_SATB2_median"], 1),
}
g, gp = met["gse109142_log2tpm"], met["gse109142_protein_coding"]
uv = met["gse109142_uc_vs_control"]
N["gse109142"] = {
    "uc_n": met["gse109142_uc_n"], "control_n": met["gse109142_control_n"],
    "r_paneth": r(g["r_score_paneth"], 3), "r_pyloric": r(g["r_score_pyloric"]), "r_satb2": r(g["r_score_SATB2"], 3),
    "p_satb2": float(f"{g['p_score_SATB2']:.1g}"), "R2": r(g["R2_paneth_pyloric"]),
    "pc_r_paneth": r(gp["r_score_paneth"], 2), "pc_r_pyloric": r(gp["r_score_pyloric"]), "pc_r_satb2": r(gp["r_score_SATB2"], 2), "pc_R2": r(gp["R2_paneth_pyloric"]),
    "jsu_gmm": r(g["shape_score"]["JSU_minus_GMM2"], 1), "resid_jsu_gmm": r(g["shape_residual"]["JSU_minus_GMM2"], 1),
    "resid_norm_gmm": r(g["shape_residual"]["normal_minus_GMM2"], 1),
    "pc_jsu_gmm": r(gp["shape_score"]["JSU_minus_GMM2"], 1),
    "uc_vs_control_p": r(uv["mw_p"]), "uc_above_control_max": uv["uc_above_control_max"],
}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1))
