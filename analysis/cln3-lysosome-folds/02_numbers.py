"""Collect the values shown on the page into numbers.json (rounding done here, from results/)."""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"
folds = pd.read_csv(R / "folds.tsv", sep="\t")
pv = pd.read_csv(R / "pvalues.tsv", sep="\t")
qscan = pd.read_csv(R / "q_scan.tsv", sep="\t")
fam = pd.read_csv(R / "families.tsv", sep="\t").set_index("family")["n_printed_matched_q1"]
vals = pd.read_csv(R / "values.tsv", sep="\t")
rec = pd.read_csv(R / "record_checks.tsv", sep="\t", keep_default_na=False).set_index("check")["value"]
METS = ["GPG", "GPI", "GPS", "GPE", "GPC"]

ly = folds[folds.fraction == "LysoIP"].set_index("metabolite").loc[METS]
wc = folds[folds.fraction == "WCL"].set_index("metabolite").loc[METS]
p = pv.set_index(["metabolite", "fraction"])


def r(x, n):
    return round(float(x), n)


out = {
    "lysosomal_fold": {
        m: {"all_five": r(ly.loc[m, "fold_all5"], 2), "classic_four": r(ly.loc[m, "fold_classic4"], 2),
            "retinal_only": r(ly.loc[m, "fold_retinal"], 2),
            "all_five_rel_error_pct": r(100 * ly.loc[m, "relerr_all5"], 2),
            "classic_four_rel_error_pct": r(100 * ly.loc[m, "relerr_classic4"], 1),
            "all_five_over_retinal": r(ly.loc[m, "all5_over_retinal"], 2),
            "classic_four_over_retinal": r(ly.loc[m, "classic4_over_retinal"], 2)}
        for m in METS},
    "all_five_max_abs_rel_error_pct": r(100 * ly.relerr_all5.abs().max(), 2),
    "classic_four_rel_error_pct_min": r(100 * ly.relerr_classic4.min(), 1),
    "classic_four_rel_error_pct_max": r(100 * ly.relerr_classic4.max(), 1),
    "n_stated_within_1pct_all_five": int((ly.relerr_all5.abs() < 0.01).sum()),
    "n_stated_within_1pct_classic_four": int((ly.relerr_classic4.abs() < 0.01).sum()),
    "all_five_over_retinal_min": r(ly.all5_over_retinal.min(), 2),
    "all_five_over_retinal_max": r(ly.all5_over_retinal.max(), 2),
    "classic_four_over_retinal_min": r(ly.classic4_over_retinal.min(), 2),
    "classic_four_over_retinal_max": r(ly.classic4_over_retinal.max(), 2),
    "retinal_over_control_min": r(ly.fold_retinal.min(), 2),
    "retinal_over_control_max": r(ly.fold_retinal.max(), 2),
    "n_lysosomal_complete_separation": int(ly.min_case_gt_max_ctrl.sum()),
    "lysosomal_exact_perm_p": r(p.loc[("GPG", "LysoIP"), "p_perm"], 4),
    "lysosomal_exact_perm_hits": int(p.loc[("GPG", "LysoIP"), "perm_hits"]),
    "exact_perm_total": int(p.loc[("GPG", "LysoIP"), "perm_total"]),
    "wcl_gps": {
        "fold_all_five": r(wc.loc["GPS", "fold_all5"], 2), "fold_classic_four": r(wc.loc["GPS", "fold_classic4"], 2),
        "p_pooled": r(p.loc[("GPS", "WCL"), "p_pooled"], 4), "p_welch": r(p.loc[("GPS", "WCL"), "p_welch"], 3),
        "p_perm": r(p.loc[("GPS", "WCL"), "p_perm"], 3), "perm_hits": int(p.loc[("GPS", "WCL"), "perm_hits"]),
        "adj_q1": r(p.loc[("GPS", "WCL"), "adj_q1"], 4), "adj_q5": r(p.loc[("GPS", "WCL"), "adj_q5"], 4),
        "discovery_q1": bool(p.loc[("GPS", "WCL"), "discovery_q1"]),
        "discovery_q5": bool(p.loc[("GPS", "WCL"), "discovery_q5"])},
    "wcl_other_min_p_pooled": r(pv[(pv.fraction == "WCL") & (pv.metabolite != "GPS")].p_pooled.min(), 2),
    "wcl_other_max_p_pooled": r(pv[(pv.fraction == "WCL") & (pv.metabolite != "GPS")].p_pooled.max(), 2),
    "lysosomal_adj_q1": {m: r(p.loc[(m, "LysoIP"), "adj_q1"], 4) for m in METS},
    "lysosomal_p_pooled": {m: r(p.loc[(m, "LysoIP"), "p_pooled"], 4) for m in METS},
    "n_lysosomal_discovery_q1": int(pv[pv.fraction == "LysoIP"].discovery_q1.sum()),
    "n_printed": int(pv.printed.notna().sum()),
    "n_printed_match_q1": int(pv.match_q1.sum()),
    "n_printed_match_q5": int(pv.match_q5.sum()),
    "record": {
        "crossref_updates": len(json.loads(rec["crossref_update_to"])) + len(json.loads(rec["crossref_updated_by"])),
        "pmc_versions": len(rec["pmc_versions"].split(";")),
        "sheet_identifier_labels": len([x for x in rec["sheet_text_labels_other_than_groups"].split(";") if x]),
        "zenodo_values_identical": int(rec["zenodo_fig4c_values_identical"].split("/")[0]),
        "zenodo_values_total": int(rec["zenodo_fig4c_values_identical"].split("/")[1]),
        "zenodo_identifier_labels": len([x for x in rec["zenodo_fig4c_text_labels_other_than_groups"].split(";") if x]),
    },
    "q_scan": {"n_grid": int(len(qscan)), "q_min": float(qscan.Q.min()), "q_max": float(qscan.Q.max()),
               "q_all_six": [float(x) for x in qscan[qscan.n_printed_matched == 6].Q],
               "max_matched_other_q": int(qscan[qscan.n_printed_matched < 6].n_printed_matched.max())},
    "family_matches_q1": {"pair": int(fam.iloc[0]), "all_ten": int(fam.loc["all ten comparisons"]),
                          "per_fraction": int(fam.loc["five comparisons per fraction"])},
    "n_cases": int(vals[(vals.metabolite == METS[0]) & (vals.fraction == "LysoIP") & (vals.group != "control")].shape[0]),
    "n_classic": int(vals[(vals.metabolite == METS[0]) & (vals.fraction == "LysoIP") & (vals.group == "classic")].shape[0]),
    "n_controls": int(vals[(vals.metabolite == METS[0]) & (vals.fraction == "LysoIP") & (vals.group == "control")].shape[0]),
    "n_metabolites": int(vals.metabolite.nunique()),
}
json.dump(out, open(A / "numbers.json", "w"), indent=1, sort_keys=False)
print(json.dumps(out, indent=1))
