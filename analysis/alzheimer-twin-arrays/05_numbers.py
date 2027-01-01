#!/usr/bin/env python3
"""Collect the numbers shown on the page into numbers.json (from results/ only), with display values derived in code."""
import json

import pandas as pd

from common import HERE, RES

ov = json.load(open(RES / "overlap_summary.json"))
rec = pd.read_csv(RES / "geo_records.tsv", sep="\t").set_index("series")
pr = json.load(open(RES / "propagation_summary.json"))
ref = pd.read_csv(RES / "refits.tsv", sep="\t")
real = pd.read_csv(RES / "real_label_pipeline.tsv", sep="\t").set_index("k")
perm = pd.read_csv(RES / "permutation_summary.tsv", sep="\t").set_index("k")
ssc = json.load(open(RES / "ssc_summary.json"))


def r2(x):
    return round(float(x), 2)


def r3(x):
    return round(float(x), 3)


refits = {}
for r in ref.itertuples():
    refits[f"{r.label} {r.model}"] = {
        "all": r3(r.auc_trained_all), "without_twins": r3(r.auc_trained_without_twins), "change": r3(r.change),
        "size_matched": r3(r.auc_size_matched_median), "split70_twin_in_training": r3(r.split70_auc_twin_in_training_median),
        "split70_twin_held_out": r3(r.split70_auc_twin_held_out_median),
        "split70_n_twin_in_training": float(r.split70_n_twin_in_training_median),
        "reported": (None if pd.isna(r.reported_auc_GSE44770) else float(r.reported_auc_GSE44770))}
lin = ref[ref.model == "lr"]
flex = ref[ref.model.isin(["rf", "gb"])]

der = {
    "twins": ov["n_twins"], "n_GSE44770": ov["n_GSE44770"], "n_GSE33000": ov["n_GSE33000"],
    "twin_pct_1": round(100 * ov["n_twins"] / ov["n_GSE44770"], 1),
    "probes_complete": ov["n_probes_complete"], "twin_max_abs_diff": ov["twin_max_abs_diff"],
    "twin_meta_agree": min(ov["twin_diag_agree"], ov["twin_sex_agree"], ov["twin_age_agree"]),
    "not_twin": ov["n_not_twin"], "not_twin_controls": sum(d == "non-demented" for d in ov["not_twin_diagnosis"]),
    "not_twin_best_r": ov["not_twin_best_r"], "median_second_r_2": r2(ov["median_second_r"]),
    "max_second_r_2": r2(ov["max_second_r"]), "median_within_r_2": r2(ov["median_within_GSE44770_r"]),
    "GSE33000_ad": ov["GSE33000_ad"], "GSE33000_control": ov["GSE33000_control"], "GSE33000_hd": ov["GSE33000_hd"],
    "GSE33000_adnd": ov["GSE33000_ad"] + ov["GSE33000_control"],
    "GSE33000_adnd_without_twin": ov["GSE33000_adnd_without_twin"],
    "GSE33000_adnd_without_twin_ad": ov["GSE33000_adnd_without_twin_ad"],
    "GSE33000_adnd_without_twin_control": ov["GSE33000_adnd_without_twin_control"],
    "GSE44770_ad": ov["GSE44770_ad"], "GSE44770_control": ov["GSE44770_control"],
    "twin_ad": ov["twin_ad"], "twin_control": ov["twin_control"],
    "records": {s: {"submitted": rec.loc[s, "submission_date"], "public": rec.loc[s, "status"],
                    "last_update": rec.loc[s, "last_update_date"], "reuse_note": rec.loc[s, "reuse_note"]}
                for s in rec.index},
    "papers": {k: pr[k] for k in ("A", "A_stated", "A_inferred", "A_full_text", "A_abstract_only", "B", "C", "ABC",
                                  "aware", "n_quotes", "n_quotes_found", "epmc_hitcount", "epmc_with_pmcid",
                                  "ABC_year_min", "ABC_year_max", "ABC_since_2025")},
    "perm": {int(k): {"with_median_3": r3(perm.loc[k, "with_median"]), "with_q25_3": r3(perm.loc[k, "with_q25"]),
                      "with_q75_3": r3(perm.loc[k, "with_q75"]),
                      "with_pct_gt_065": round(100 * float(perm.loc[k, "with_frac_gt_065"]), 1),
                      "without_median_3": r3(perm.loc[k, "without_median"]),
                      "without_q25_3": r3(perm.loc[k, "without_q25"]), "without_q75_3": r3(perm.loc[k, "without_q75"]),
                      "without_pct_gt_065": round(100 * float(perm.loc[k, "without_frac_gt_065"]), 1),
                      "without_max_3": r3(perm.loc[k, "without_max"]), "with_min_3": r3(perm.loc[k, "with_min"]),
                      "n_perm": int(perm.loc[k, "n_perm"])} for k in perm.index},
    "real": {int(k): {"with_3": r3(real.loc[k, "auc_with_twins"]), "without_3": r3(real.loc[k, "auc_without_twins"]),
                      "change_3": r3(real.loc[k, "auc_without_twins"] - real.loc[k, "auc_with_twins"])}
             for k in real.index},
    "refits": refits,
    "linear_max_drop_2": r2(-lin.change.min()), "linear_max_drop_3": r3(-lin.change.min()),
    "linear_min_drop_3": r3(-lin.change.max()),
    "flex_split_seen_min_3": r3(flex.split70_auc_twin_in_training_median.min()),
    "n_paper_lists": int(ref.source_id.nunique()), "n_refits": int(len(ref)),
    "ssc": {k: ssc[k] for k in ("n_samples", "n_control", "n_ssc_baseline", "n_gpr_files", "n_gpr_control", "gpr_r_min",
                                "gpr_r_max", "gpr_epi_raw_min", "gpr_epi_raw_max", "gpr_epi_value_min",
                                "gpr_epi_value_max", "smd_r_raw", "smd_r_log_rat2n", "samples_epi_value_below_0",
                                "samples_epi_value_max", "ssc_up_lower_in_baseline_ssc", "ssc_up_d_min",
                                "ssc_up_d_max", "series_last_update_date", "value_definition_in_header")},
}
der["ssc"]["gpr_r_min_2"] = r2(ssc["gpr_r_min"])
der["ssc"]["gpr_r_max_2"] = r2(ssc["gpr_r_max"])
der["ssc"]["gpr_epi_raw_min_1"] = round(ssc["gpr_epi_raw_min"], 1)
der["ssc"]["gpr_epi_raw_max_1"] = round(ssc["gpr_epi_raw_max"], 1)
der["ssc"]["gpr_epi_value_min_1"] = round(ssc["gpr_epi_value_min"], 1)
der["ssc"]["gpr_epi_value_max_1"] = round(ssc["gpr_epi_value_max"], 1)

out = {"overlap (01_overlap.py)": ov, "papers (02_papers.py)": pr, "ssc (04_ssc_header.py)": ssc,
       "derived (05_numbers.py)": der}
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(der, indent=1))
