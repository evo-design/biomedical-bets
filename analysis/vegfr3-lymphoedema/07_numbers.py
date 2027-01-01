#!/usr/bin/env python3
"""Collect every number shown on the page into analysis/vegfr3-lymphoedema/numbers.json.

    python3 -I analysis/vegfr3-lymphoedema/07_numbers.py

Reads only results/ (written by 04_faers.py, 05_ctgov.py and 06_labels.py). Reporting odds ratios (ROR) and risk
ratios are rounded to two decimals (three significant figures for values of 10 or more); counts are integers.
"""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"


def r2(x):
    """Two decimals below 10, three significant figures above."""
    x = float(x)
    if abs(x) >= 100:
        return float(round(x))
    if abs(x) >= 10:
        return round(x, 1)
    return round(x, 2)


def est(df, **kw):
    sel = df
    for k, v in kw.items():
        sel = sel[sel[k] == v]
    if len(sel) != 1:
        raise RuntimeError(f"expected one row for {kw}, found {len(sel)}")
    s = sel.iloc[0]
    return {"ror": r2(s.ROR), "lo": r2(s.lo), "hi": r2(s.hi), "a": int(s.a), "n_exp": int(s.n_exp),
            "expected": round(float(s.expected_a), 1), "expected_exact": float(s.expected_a), "c": int(s.c),
            "n_comp": int(s.n_comp)}


def main():
    f = pd.read_csv(R / "faers_ror.tsv", sep="\t")
    C = json.loads((R / "faers_counts.json").read_text())
    n = {}
    n["faers"] = {
        "cases": C["N_cases"], "quarters": C["design"]["quarters"],
        "first_year": int(C["design"]["first_quarter"][:4]), "last_year": int(C["design"]["last_quarter"][:4]),
        "skipped_malformed_rows": C["build_total_skipped_rows"],
        "outcome_A_cases": C["outcome_A_cases"], "outcome_B_cases": C["outcome_B_cases"],
        "outcome_A_terms": len(C["outcome_A_pts"]), "n_V": C["n_V"], "n_K": C["n_K"],
        "n_V_nonbreast": C["n_V_nonbreast"], "n_matched_V": C["n_matched_V"], "n_matched_comp": C["n_matched_comp"],
        "background_A_per_10k": round(C["background_A_per_10k"], 1),
        **{k: C["design"][k] for k in ("drugs_V", "drugs_matched", "drugs_K", "drugs_K_breast", "indications_matched",
                                       "n_controls")},
    }
    cls = {"pooled_vs_all_A": est(f, analysis="class", exposure="V_pooled", comparator="all_other", outcome="A"),
           "pooled_vs_all_A_no_lymphocele": est(f, analysis="class", exposure="V_pooled", comparator="all_other",
                                                outcome="A_no_lymphocele"),
           "pooled_vs_all_lymphoedema": est(f, analysis="class", exposure="V_pooled", comparator="all_other",
                                            outcome="lymphoedema_terms"),
           "pooled_vs_all_chylothorax": est(f, analysis="class", exposure="V_pooled", comparator="all_other", outcome="B"),
           "pooled_vs_all_oedema": est(f, analysis="class", exposure="V_pooled", comparator="all_other",
                                       outcome="oedema_context"),
           "pooled_vs_K_A": est(f, analysis="class", exposure="V_pooled", comparator="K", outcome="A"),
           "K_vs_all_A": est(f, analysis="class", exposure="K_pooled", comparator="all_other", outcome="A"),
           "pooled_vs_Knonbreast_A": est(f, analysis="class", exposure="V_pooled", comparator="K_nonbreast", outcome="A"),
           "Knonbreast_vs_all_A": est(f, analysis="class", exposure="K_nonbreast_pooled", comparator="all_other",
                                      outcome="A"),
           "nonbreast_A": est(f, analysis="nonbreast", exposure="V_pooled", outcome="A"),
           "nonbreast_lymphoedema": est(f, analysis="nonbreast", exposure="V_pooled", outcome="lymphoedema_terms")}
    n["class"] = cls
    n["controls"] = {d: {"A": est(f, analysis="control", exposure=d, outcome="A"),
                         "chylothorax": est(f, analysis="control", exposure=d, outcome="B"),
                         "lymphoedema": est(f, analysis="control", exposure=d, outcome="lymphoedema_terms")}
                     for d in ["sirolimus", "everolimus", "selpercatinib", "pralsetinib", "dasatinib"]}
    n["per_drug"] = {d: {"A": est(f, analysis="per_drug", exposure=d, outcome="A"),
                         "lymphoedema": est(f, analysis="per_drug", exposure=d, outcome="lymphoedema_terms"),
                         "chylothorax": est(f, analysis="per_drug", exposure=d, outcome="B")}
                     for d in f[f.analysis == "per_drug"].exposure.unique()}
    per = n["per_drug"]
    n["per_drug_summary"] = {
        "n_drugs_A_lo_above_1": sum(v["A"]["lo"] > 1 for v in per.values()),
        "n_drugs_A_ci_includes_1": sum(v["A"]["lo"] <= 1 <= v["A"]["hi"] for v in per.values()),
        "n_drugs_A_below_1_point": sum(v["A"]["ror"] < 1 for v in per.values()),
    }
    n["matched"] = {o: est(f, analysis="matched", outcome=o)
                    for o in ["L", "L_no_chylomicron", "lymphoedema_terms", "oedema_peripheral"]}
    n["matched"]["given_oedema_L_no_chylomicron"] = est(f, analysis="matched_given_oedema", outcome="L_no_chylomicron")
    n["matched"]["given_oedema_L"] = est(f, analysis="matched_given_oedema", outcome="L")

    lt = pd.read_csv(R / "faers_lenvatinib_indication.tsv", sep="\t").set_index("indication")
    n["lenvatinib_indication"] = {i: {"reports": int(r.reports), "with_A": int(r.with_A), "per_10k": round(float(r.per_10k), 1)}
                                  for i, r in lt.iterrows()}
    n["lenvatinib_indication"]["endometrial_vs_liver_ratio"] = round(
        float(lt.loc["endometrial", "per_10k"] / lt.loc["liver", "per_10k"]), 1)

    ct = json.loads((R / "ctgov_pool.json").read_text())
    n["trials"] = {"records": ct["n_records"], "candidates": ct["n_randomised_with_results_and_v3"], "trials": ct["n_trials"],
                   "eye_trials": ct["n_eye_trials"], "child_only_trials": ct["n_child_only_trials"],
                   "groups_set_aside": ct["groups_set_aside_in_pooled_trials"],
                   "trials_with_groups_set_aside": ct["trials_with_groups_set_aside"],
                   "with_events": ct["trials_with_events"], "events_exp": int(ct["events_exp"]),
                   "n_exp": int(ct["n_exp"]), "events_comp": int(ct["events_comp"]), "n_comp": int(ct["n_comp"]),
                   "rr": r2(ct["mh_rr"]), "lo": r2(ct["lo"]), "hi": r2(ct["hi"]),
                   "rate_exp_per_1000": round(ct["crude_rate_exp_per_1000"], 2),
                   "rate_comp_per_1000": round(ct["crude_rate_comp_per_1000"], 2),
                   "loo_rr_min": r2(ct["leave_one_out_min_rr"]), "loo_rr_max": r2(ct["leave_one_out_max_rr"]),
                   "loo_hi_max": r2(ct["leave_one_out_max_hi"]),
                   "no_breast": {k: (r2(v) if isinstance(v, float) and k in ("mh_rr", "lo", "hi") else v)
                                 for k, v in ct["no_breast_trials"].items()}}
    n["trials"]["breast"] = {k: (r2(v) if k in ("mh_rr", "lo", "hi") else int(v)) for k, v in ct["breast_trials"].items()}
    for k in ("events_exp", "events_comp"):
        n["trials"]["no_breast"][k] = int(n["trials"]["no_breast"][k])
    n["trials"]["no_breast"]["events_total"] = n["trials"]["no_breast"]["events_exp"] + n["trials"]["no_breast"]["events_comp"]
    tr = {t["nct_id"]: t for t in ct["trials_with_events_list"]}
    bt = ["NCT00373113", "NCT00393939"]
    n["trials"]["breast_two"] = {k: {kk: int(vv) for kk, vv in tr[k].items() if kk != "nct_id"} for k in bt}
    n["trials"]["breast_two_sum"] = {"exp": sum(int(tr[k]["exp_affected"]) for k in bt),
                                     "exp_n": sum(int(tr[k]["exp_n"]) for k in bt),
                                     "comp": sum(int(tr[k]["comp_affected"]) for k in bt),
                                     "comp_n": sum(int(tr[k]["comp_n"]) for k in bt)}

    lb = pd.read_csv(R / "labels.tsv", sep="\t")
    v, p = lb[lb.group == "V"], lb[lb.group == "P"]
    n["labels"] = {"n_V": int(len(v)), "n_V_lymph_listed": int(v.lymph_listed.sum()),
                   "n_V_vegfr3_stated": int(v.vegfr3_stated.sum()), "n_P": int(len(p)),
                   "n_P_lymph_listed": int(p.lymph_listed.sum()), "n_drugs": int(len(lb)),
                   "n_label_documents": int(lb.set_ids.str.split("|").map(len).sum())}

    pz = json.loads((R / "nct00827372.json").read_text())
    n["pazopanib_lymphoedema_trial"] = {"enrolled": pz["enrolled"], "n_cycle2": pz["n_cycle2"],
                                        "completed": pz["completed"], "withdrawn_ae": pz["withdrawn_adverse_event"],
                                        "cycle2_mean_ml": pz["timepoints"][0]["mean"], "cycle2_sd_ml": pz["timepoints"][0]["sd"],
                                        "cycle6_mean_ml": pz["timepoints"][1]["mean"], "cycle6_sd_ml": pz["timepoints"][1]["sd"]}
    (A / "numbers.json").write_text(json.dumps(n, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: n[k] for k in ("faers", "class", "matched", "trials", "labels")}, indent=1)[:6000])


if __name__ == "__main__":
    main()
