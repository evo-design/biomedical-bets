"""Collect the values shown on the page into numbers.json, rounded as displayed. Reads results/ only."""
import json

import pandas as pd

from common import HERE, RES

S = json.load(open(RES / "checks.json"))
N = {}
for k in ["n_rows", "n_match_malignant", "n_match_codebook", "n_fail_codebook", "n_match_neoplasia", "n_match_benign",
          "n_propmal_nonmissing", "n_propmal_missing", "n_propmal_codebook", "n_propben_codebook", "n_propmal_typed_subset", "n_propmal_mal_over_neo",
          "n_prop_sum1", "n_prop_integer", "n_mk_le_neo_all_sources", "n_mk_eq_mal", "n_mk_gt_mal", "n_mk_lt_mal",
          "n_codebook_gt_neoplasia", "n_codebook_gt_neoplasia_mammals", "n_mammals", "n_codebook_gt1", "n_codebook_ge2x",
          "n_pub0_codebook_pos", "unclassified_total", "unclassified_species", "unclassified_species_ge25pct",
          "unclassified_mammal_species", "unclassified_max", "typed_rows_eq", "total_records", "total_neoplasia",
          "total_malignant", "total_benign", "n_propmal_with_zero_neo", "min_records", "repo_n_issues_and_prs",
          "n_rows_more_records_all_sources", "n_fail_within_bounds", "records_public_n", "records_public_species",
          "records_public_species_in_table", "records_public_rows_match_records", "n_prop_sum1_and_integer",
          "tol_sweep_factor", "n_mk_eq_mal_zero"]:
    N[k] = int(S[k])
for k, v in S["n_by_class"].items():
    N[f"n_class_{k}"] = int(v)
for k, v in S["n_codebook_gt_neoplasia_by_class"].items():
    N[f"n_gt_neo_{k}"] = int(v)
N["n_fail_mammals"] = int(S["n_fail_by_class"]["Mammalia"])
N["n_propmal_typed_all_sources"] = N["n_prop_sum1_and_integer"]
if not S["tol_sweep_malignancy_stable"]:
    raise SystemExit("the malignancy formula counts change across the tolerance sweep; revise the page's method text")
N["codebook_max"] = round(S["codebook_max"], 2)
N["median_excess_failing_pts"] = round(S["median_excess_failing_pts"], 1)
N["records_public_share_pct"] = round(S["records_public_share_pct"])
q = S["squirrel_monkey"]
N["squirrel_mk"], N["squirrel_mal"] = int(q["MalignancyKnown"]), int(q["Malignant"])
N["squirrel_neo"] = int(q["NeoplasiaWithDenominators"])
N["squirrel_propmal_pct"] = round(100 * q["PropMalignant"], 1)
N["repo_last_commit"] = S["repo_last_commit"]
N["repo_last_commit_date"] = S["repo_last_commit_date"]

e = S["elephant"]
N["eleph_records"] = int(e["RecordsWithDenominators"])
N["eleph_neoplasia"] = int(e["NeoplasiaWithDenominators"])
N["eleph_malignant"] = int(e["Malignant"])
N["eleph_benign"] = int(e["Benign"])
N["eleph_unclassified"] = int(e["unclassified"])
N["eleph_mk"] = int(e["MalignancyKnown"])
N["eleph_records_all"] = int(e["RecordsFromAllSources"])
N["eleph_neoplasia_all"] = int(e["NeoplasiaFromAllSources"])
N["eleph_propmal"] = round(e["PropMalignant"], 3)
N["eleph_propmal_num"] = int(round(e["propmal_times_mk"]))
N["eleph_pub_pct"] = round(100 * e["MalignancyPrevalence"], 1)
N["eleph_codebook_pct"] = round(100 * e["codebook_prevalence"], 1)
N["eleph_neo_pct"] = round(100 * e["NeoplasiaPrevalence"], 1)
N["eleph_upper_pct"] = round(100 * e["upper_bound"], 1)

b = S["butler"]
for k in ["n_species", "n_mammals", "mal_eq_malignant", "ben_eq_benign", "ben_eq_neo_minus_mal", "log_rec_eq_log_records",
          "species_extra", "mammals_extra", "extra_total", "ben_total", "benign_total", "mal_total"]:
    N[f"butler_{k}"] = int(b[k])
N["butler_extra_pct"] = round(b["extra_pct_of_benign"])

p = pd.read_csv(RES / "pgls_numerator.tsv", sep="\t").set_index(["subset", "model", "response"])
for sub, tag in [("all", "all"), ("Mammalia", "mam")]:
    for model in ["mal_mass", "mal_gest_mass"]:
        for resp in ["published", "codebook"]:
            r = p.loc[(sub, model, resp)]
            key = f"pgls_{tag}_{model}_{resp}"
            N[f"{key}_n"] = int(r.n)
            N[f"{key}_slope_pct"] = round(100 * r.slope_mass, 1)
            N[f"{key}_p"] = round(float(r.p_mass), 3) if r.p_mass >= 0.01 else round(float(r.p_mass), 4)
            N[f"{key}_p2"] = round(float(r.p_mass), 2)
            N[f"{key}_s2e"] = round(float(r.s2e), 4) if r.s2e < 1 else round(float(r.s2e))
            N[f"{key}_s2e_bound_slope_pct"] = round(100 * r.slope_mass_s2e_bound, 1)
            N[f"{key}_s2e_bound_p"] = round(float(r.p_mass_s2e_bound), 3) if r.p_mass_s2e_bound >= 0.01 else round(float(r.p_mass_s2e_bound), 4)
            N[f"{key}_s2e_bound_p2"] = round(float(r.p_mass_s2e_bound), 2)
            N[f"{key}_phylo_to_se2_median"] = round(float(r.phylo_to_se2_median), 1)
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
