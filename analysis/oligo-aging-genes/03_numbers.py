"""Collect every number shown on the page into numbers.json (rounding done here).

Input:  results/stats.json, results/shared_set.tsv (with the cohorts that pass for each gene)
Output: numbers.json"""
import json

import pandas as pd

from common import HERE, RES

s = json.load(open(RES / "stats.json"))
S = pd.read_csv(RES / "shared_set.tsv", sep="\t")


def r(x, k=3):
    return round(float(x), k)


n = {
    "discovery": {
        "mouse_young": s["xim_n_young"], "mouse_old": s["xim_n_old"],
        "mouse_total": s["xim_n_young"] + s["xim_n_old"], "mouse_olg_fdr10": s["xim_olg_fdr10"],
        "mouse_c4b_t": r(s["xim_c4b_t"], 2), "mouse_c4b_fdr": r(s["xim_c4b_fdr"], 4),
        "human_donors": s["human_donors"], "human_age_min": s["human_age_min"], "human_age_max": s["human_age_max"],
        "human_cohorts": len(s["human_donors_by_cohort"]), "donors_by_cohort": s["human_donors_by_cohort"],
        "orthologs_tested": s["mh_genes"], "rho_mouse_human": r(s["mh_rho"]),
        "jointly_significant": s["mh_both_sig"], "jointly_same_sign": s["mh_both_same"],
        "jointly_same_pct": r(100 * s["mh_both_same"] / s["mh_both_sig"], 1), "jointly_p": s["mh_both_p"],
        "set_n": s["set_n"], "set_down": s["set_down"], "set_up": s["set_up"],
        "age_by_cohort": s["human_age_by_cohort"], "set_n_two": s["set_n_two"],
        "set_n_two_with_seaad": s["set_n_two_with_seaad"], "set_n_with_seaad": s["set_n_with_seaad"],
        "set_n_without_seaad": s["set_n_without_seaad"], "seaad_old_donors": s["seaad_old_donors"],
        "set_n_seaad_old_still_two": s["set_n_seaad_old_still_two"],
        "set_n_seaad_old_pass_seaad": s["set_n_seaad_old_pass_seaad"],
        "set_n_seaad_old_same_sign": s["set_n_seaad_old_same_sign"],
        "set_n_with_cohort": {c: int(S.cohorts_passing.str.split(",").map(lambda x: c in x).sum())
                              for c in s["human_donors_by_cohort"]},
    },
    "heldout_human": {
        "datasets": s["heldout_datasets"], "donors": s["heldout_donors"], "age_min": s["heldout_age_min"],
        "age_max": s["heldout_age_max"], "same": s["ho_same"], "n": s["ho_n"], "frac": r(s["ho_frac"]),
        "pct": r(100 * s["ho_frac"], 1), "p_one_sided": s["ho_p"], "nominal": s["ho_nominal"],
        "per_dataset": s["ho_per_dataset"], "age_ranges_min_max_donors": s["heldout_age_ranges"],
        "donors_min": min(v[2] for v in s["heldout_age_ranges"].values()),
        "donors_max": max(v[2] for v in s["heldout_age_ranges"].values()),
        "base_same": s["hrep_same"], "base_n": s["hrep_tested"], "base_frac": r(s["hrep_frac"]),
        "base_pct": r(100 * s["hrep_frac"], 1), "replicated_human_genes": s["hrep_n"],
        "nomouse_same": s["hrep_nomouse_same"], "nomouse_n": s["hrep_nomouse_n"],
        "nomouse_frac": r(s["hrep_nomouse_frac"]),
        "null_mean": r(s["null_mean"], 1), "null_lo": s["null_lo"], "null_hi": s["null_hi"],
        "null_p": r(s["null_p"], 2), "vs_base_p": r(s["ho_vs_base_p"], 2),
    },
    "tms": {
        "mice": s["tms_mice"], "young": s["tms_young"], "old": s["tms_old"],
        "age_young_months": s["tms_age_young"], "age_old_min_months": s["tms_age_old_min"], "same": s["tms_same"], "n": s["tms_n"],
        "frac": r(s["tms_frac"]), "pct": r(100 * s["tms_frac"], 1), "p_one_sided": r(s["tms_p"], 2),
        "p_two_sided": r(s["tms_p2"], 2), "base_same": s["tms_base_same"], "base_n": s["tms_base_n"],
        "base_frac": r(s["tms_base_frac"]), "base_pct": r(100 * s["tms_base_frac"], 1),
        "vs_base_p": r(s["tms_vs_base_p"], 2), "rho_xim": r(s["tms_xim_rho"]),
    },
    "allen": {
        "donors": s["allen_donors"], "aged": s["allen_aged"], "adult": s["allen_adult"], "same": s["allen_same"],
        "n": s["allen_n"], "frac": r(s["allen_frac"]), "pct": r(100 * s["allen_frac"], 1),
        "p_one_sided": s["allen_p"], "base_same": s["allen_base_same"], "base_n": s["allen_base_n"],
        "base_frac": r(s["allen_base_frac"]), "base_pct": r(100 * s["allen_base_frac"], 1),
        "vs_base_p": r(s["allen_vs_base_p"], 2), "c4b_t": r(s["allen_c4b_t"], 2), "rho_xim": r(s["allen_xim_rho"]),
    },
    "genes": {g: {"t_mouse": r(a, 2), "t_human": r(b, 2), "heldout_z": r(c, 2)}
              for g, a, b, c in zip(S.hgnc_symbol, S.t_mm, S.t_hs, S.heldout_z)},
}
json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True)[:3000])
