"""Collect every number shown on the page into numbers.json (from results/*.json)."""
import csv
import json

from common import HERE, RES

ident = json.load(open(RES / "identity.json"))
req = json.load(open(RES / "requant.json"))
sig = json.load(open(RES / "signature.json"))
his = json.load(open(RES / "histology.json"))
with open(RES / "requant_per_run.tsv") as fh:
    RQ = list(csv.DictReader(fh, delimiter="\t"))  # per-run r values; empty field = column missing from that table
r3 = lambda x: round(x, 3)  # noqa: E731

n = {
    "dataset": {
        "donors": ident["n_donors"], "biopsies_deposited": ident["n_samples_deposited"],
        "biopsies_ncbi": ident["n_samples_ncbi"], "good_responders": ident["status_counts_donors"]["Responder"],
        "moderate_responders": ident["status_counts_donors"]["Mod-Responder"],
        "non_responders": ident["status_counts_donors"]["Non-Responder"], "weeks_after_treatment": 12,
        "shared_symbols": ident["n_shared_symbols"],
    },
    "nearest_profile": {
        "genes": ident["genes_main"], "opposite": ident["nearest_opposite"], "nominal": ident["nearest_nominal"],
        "n": ident["n_samples_ncbi"], "median_r_opposite": r3(ident["median_r_opposite"]),
        "median_r_nominal": r3(ident["median_r_nominal"]), "min_margin": r3(ident["min_margin"]),
        "spearman_opposite": ident["spearman_nearest_opposite"], "allgenes": ident["genes_allcounted"],
        "allgenes_opposite": ident["allgenes_nearest_opposite"],
        "uncentred_opposite_beats_nominal": ident["uncentred_opposite_beats_nominal"],
        "uncentred_opposite": ident["uncentred_nearest_opposite"],
        "within_deposited_same_donor": ident["within_deposited_nearest_same_donor"],
        "within_ncbi_same_donor": ident["within_ncbi_nearest_same_donor"],
    },
    "change_vectors": {
        "pairs": ident["cv_pairs"], "negative": ident["cv_negative"], "median": r3(ident["cv_median"]),
        "min": r3(ident["cv_min"]), "max": r3(ident["cv_max"]),
    },
    "names": {
        "runs": ident["sra_runs"], "sra_title_eq_geo": ident["sra_title_eq_geo_title"],
        "file_eq_title": ident["sra_file_eq_geo_title_bx"],
        "file_stem_is_deposited_column": ident["sra_file_stem_is_deposited_column"],
    },
    "library_size": {
        "rho_same": r3(ident["lib_rho_same"]), "rho_opposite": r3(ident["lib_rho_opposite"]),
        "change_rho_as_labelled": r3(ident["lib_change_rho_as_labelled"]),
        "change_rho_swapped": r3(ident["lib_change_rho_swapped"]), "donors": ident["lib_change_donors"],
    },
    "lymphoid": {
        "good_n": ident["lymph_deposited_good_n"], "deposited_fall": ident["lymph_deposited_good_fall"],
        "deposited_P": float(f"{ident['lymph_deposited_good_signP']:.2g}"),
        "ncbi_rise": ident["lymph_ncbi_good_rise"], "ncbi_P": float(f"{ident['lymph_ncbi_good_signP']:.2g}"),
        "genes": 5,
    },
    "exploratory_das": {
        "n": ident["das_n"], "myeloid_deposited": r3(ident["das_myeloid_deposited_rho"]),
        "myeloid_ncbi": r3(ident["das_myeloid_ncbi_rho"]), "T_deposited": r3(ident["das_T_deposited_rho"]),
        "T_ncbi": r3(ident["das_T_ncbi_rho"]), "B_deposited": r3(ident["das_B_deposited_rho"]),
        "B_ncbi": r3(ident["das_B_ncbi_rho"]),
    },
    "requant": {
        "runs": req["runs"], "donors": req["donors"], "donor_status": req["donor_status"], "reads_per_run": req["reads_per_run_min"],
        "opposite": req["deposited_pearson_centred"]["opposite"], "nominal": req["deposited_pearson_centred"]["nominal"],
        "genes": req["deposited_pearson_centred"]["genes"],
        "median_r_opposite": r3(req["deposited_pearson_centred"]["median_r_opposite"]),
        "median_r_nominal": r3(req["deposited_pearson_centred"]["median_r_nominal"]),
        "min_margin": r3(req["deposited_pearson_centred"]["min_margin"]),
        "spearman_opposite": req["deposited_spearman_centred"]["opposite"],
        "ncbi_own": req["ncbi_pearson_centred"]["nominal"], "ncbi_with_own": req["ncbi_pearson_centred"]["with_own_gsm"],
        "ncbi_genes": req["ncbi_pearson_centred"]["genes"],
        "ncbi_both_visits": sum(1 for r in RQ if r["table"] == "ncbi" and r["r_nominal"] and r["r_opposite"]),
        "mapping_pct_median": round(req["mapping_pct_median"], 1),
        "mapping_pct_min": round(req["mapping_pct_min"], 1), "mapping_pct_max": round(req["mapping_pct_max"], 1),
        "uncentred_opposite": req["deposited_pearson_uncentred"]["opposite"],
        "uncentred_nominal": req["deposited_pearson_uncentred"]["nominal"],
    },
    "signature": {
        "cohorts": len(sig["cohorts"]), "pairs": sum(c["pairs"] for c in sig["cohorts"].values()),
        "pairs_by_cohort": {k: v["pairs"] for k, v in sig["cohorts"].items()},
        "genes_up": sig["n_up"], "genes_down": sig["n_down"], "genes_total": sig["n_up"] + sig["n_down"], "min_cohorts_agree": 4, "universe": sig["universe_genes"],
        "loco_correct": sig["loco_correct"], "loco_pairs": sig["loco_pairs"],
        "loco_P": float(f"{sig['loco_binomP']:.2g}"),
        "loso_correct": sig["loso_correct"], "loso_pairs": sig["loso_pairs"],
        "loso_P": float(f"{sig['loso_binomP']:.2g}"),
        "loso_gse45867_correct": sig["loso_gse45867_correct"], "loso_gse45867_pairs": sig["loso_gse45867_pairs"],
        "r4ra_correct": sig["r4ra_correct"], "r4ra_pairs": sig["r4ra_pairs"], "r4ra_P": float(f"{sig['r4ra_binomP']:.2g}"),
        "r4ra_responders": sig["r4ra_by_response"]["Responder"],
        "r4ra_nonresponders": sig["r4ra_by_response"]["Non.Responder"],
        "r4ra_reads_per_run": 3_000_000, "r4ra_week": 16,
        "good_deposited_table_agree_deposited": sig["gse_deposited_Responder"]["agree_deposited"],
        "good_deposited_table_P": float(f"{sig['gse_deposited_Responder']['signP']:.2g}"),
        "good_ncbi_table_agree_deposited": sig["gse_ncbi_Responder"]["agree_deposited"],
        "good_ncbi_table_P": float(f"{sig['gse_ncbi_Responder']['signP']:.2g}"),
        "good_deposited_table_agree_ncbi": sig["gse_deposited_Responder"]["agree_ncbi"],
        "good_ncbi_table_agree_ncbi": sig["gse_ncbi_Responder"]["agree_ncbi"],
        "good_n": sig["gse_deposited_Responder"]["n"],
        "non_deposited_table_agree_deposited": sig["gse_deposited_Non-Responder"]["agree_deposited"],
        "non_ncbi_table_agree_deposited": sig["gse_ncbi_Non-Responder"]["agree_deposited"],
        "non_n": sig["gse_deposited_Non-Responder"]["n"],
        "all_deposited_table_agree_deposited": sig["gse_deposited_all"]["agree_deposited"],
        "all_deposited_table_n": sig["gse_deposited_all"]["n"],
        "all_ncbi_table_agree_deposited": sig["gse_ncbi_all"]["agree_deposited"],
        "all_ncbi_table_n": sig["gse_ncbi_all"]["n"],
        "all_deposited_table_P": float(f"{sig['gse_deposited_all']['signP']:.2g}"),
        "all_ncbi_table_P": float(f"{sig['gse_ncbi_all']['signP']:.2g}"),
        "mod_deposited_table_agree_deposited": sig["gse_deposited_Mod-Responder"]["agree_deposited"],
        "mod_n": sig["gse_deposited_Mod-Responder"]["n"],
        "mod_ncbi_table_agree_deposited": sig["gse_ncbi_Mod-Responder"]["agree_deposited"],
        "mod_ncbi_n": sig["gse_ncbi_Mod-Responder"]["n"],
    },
    "histology": {
        "genes": his["genes_present"], "biopsies": his["biopsies_scored"], "rho_deposited": r3(his["rho_deposited"]),
        "rho_exchanged": r3(his["rho_all_exchanged"]), "null_median": r3(his["null_median"]),
        "P": round(his["P_deposited"], 3), "perms": his["perms"], "score_max": 8,
    },
}
json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True))
