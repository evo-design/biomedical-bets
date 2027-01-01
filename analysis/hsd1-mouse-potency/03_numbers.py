"""Collect every number the page shows into numbers.json (reads only results/)."""
import json

import pandas as pd

from common import AN, MIN_DISTINCT, MIN_PAIRS, NARROW_LOG_SPAN, RES

s = json.load(open(RES / "summary.json"))
P = pd.read_csv(RES / "bindingdb_panels.tsv", sep="\t")
disc = pd.read_csv(RES / "hsd_discordant_panels.tsv", sep="\t")
per4 = pd.read_csv(RES / "chembl_targets_ge4_panels.tsv", sep="\t")
N = {}
N["params"] = {"min_pairs": MIN_PAIRS, "min_distinct": MIN_DISTINCT, "narrow_log_span": NARROW_LOG_SPAN,
               "narrow_fold": round(10 ** NARROW_LOG_SPAN), "rho_cut": 0.10}
N["bindingdb"] = {
    "panels": s["bdb_panels"], "hsd_panels": s["bdb_hsd_panels"], "hsd_median_rho": round(s["bdb_hsd_median_rho"], 2),
    "hsd_rho_lt_010": s["bdb_hsd_rho_lt_010"], "hsd_median_penalty": round(s["bdb_hsd_median_penalty"], 2),
    "hsd_median_sd": round(s["bdb_hsd_median_sd"], 2), "hsd_median_sd_3": round(s["bdb_hsd_median_sd"], 3),
    "hsd_sd_fold": round(10 ** s["bdb_hsd_median_sd"], 1),
    "mouse_ic50_other_panels": s["bdb_mouse_ic50_other_panels"], "mouse_ic50_other_targets": s["bdb_mouse_ic50_other_targets"],
    "mouse_ic50_other_median_sd": round(s["bdb_mouse_ic50_other_median_sd"], 2),
    "mouse_ic50_other_median_sd_3": round(s["bdb_mouse_ic50_other_median_sd"], 3),
    "mouse_ic50_other_sd_fold": round(10 ** s["bdb_mouse_ic50_other_median_sd"], 1),
    "sd_ratio_mouse_ic50": round(s["bdb_hsd_median_sd"] / s["bdb_mouse_ic50_other_median_sd"], 1),
    "mw_p_mouse_ic50": round(s["bdb_mw_p_mouse_ic50"], 4),
    "mouse_ic50_target_median_sd_3": round(s["bdb_mouse_ic50_target_median_sd"], 3),
    "mw_p_mouse_ic50_targets": round(s["bdb_mw_p_mouse_ic50_targets"], 3),
    "other_all_targets": s["bdb_other_all_targets"],
    "other_all_target_median_sd_3": round(s["bdb_other_all_target_median_sd"], 3),
    "mw_p_all_targets": float(f'{s["bdb_mw_p_all_targets"]:.1g}'),
    "other_all_panels": s["bdb_other_all_panels"], "other_all_median_sd": round(s["bdb_other_all_median_sd"], 2),
    "mw_p_all": float(f'{s["bdb_mw_p_all"]:.1g}'), "other_all_median_sd_3": round(s["bdb_other_all_median_sd"], 3), "other_all_median_rho": round(s["bdb_other_all_median_rho"], 2),
    "other_all_rho_lt_010": s["bdb_other_all_rho_lt_010"], "rho_lt_010_fisher_p": round(s["bdb_rho_lt_010_fisher_p"], 2),
    "hsd_pct_rho_lt_010": round(100 * s["bdb_hsd_rho_lt_010"] / s["bdb_hsd_panels"], 1),
    "other_pct_rho_lt_010": round(100 * s["bdb_other_all_rho_lt_010"] / s["bdb_other_all_panels"], 1),
    "hsd_median_log_span": round(s["bdb_hsd_median_log_span"], 2),
}
N["narrow"] = {"hsd_narrow": s["hsd_narrow"], "hsd_narrow_discordant": s["hsd_narrow_discordant"], "hsd_wide": s["hsd_wide"],
               "hsd_wide_discordant": s["hsd_wide_discordant"], "other_narrow": s["other_narrow"],
               "other_narrow_discordant": s["other_narrow_discordant"], "fisher_p": round(s["narrow_fisher_p"], 3),
               "spearman_rho_vs_span_over_sd": round(s["spearman_rho_vs_span_over_sd"], 2),
               "other_narrow_mouse_ic50": s["other_narrow_mouse_ic50"],
               "other_narrow_mouse_ic50_discordant": s["other_narrow_mouse_ic50_discordant"],
               "fisher_p_mouse_ic50": round(s["narrow_fisher_p_mouse_ic50"], 2),
               "chembl_hsd_narrow": s["chembl_hsd_narrow"], "chembl_hsd_narrow_discordant": s["chembl_hsd_narrow_discordant"],
               "chembl_other_narrow": s["chembl_other_narrow"],
               "chembl_other_narrow_discordant": s["chembl_other_narrow_discordant"],
               "chembl_fisher_p": round(s["chembl_narrow_fisher_p"], 3)}
N["discordant"] = [{"pmid": d.replace("PMID:", ""), "n": int(n), "rho": round(r, 2), "span_h": round(sh, 1), "span_m": round(sm, 1),
                    "sd": round(sd, 2), "log_span_h": round(ls, 2)}
                   for d, n, r, sh, sm, sd, ls in zip(disc.doc, disc.n, disc.rho, disc.span_h, disc.span_a, disc.scatter_sd, disc.log_span_h)]
N["example"] = {"pmid": s["example_doc"].replace("PMID:", ""), "n": s["example_n"], "rho": round(s["example_rho"], 2),
                "penalty": round(s["example_penalty"], 1), "mouse_best": s["example_mouse_best"],
                "mouse_best_human": s["example_mouse_best_human"], "human_best": s["example_human_best"],
                "human_best_mouse": s["example_human_best_mouse"], "span_h": round(s["example_span_h"], 1),
                "span_m": round(s["example_span_m"], 1)}
N["chembl"] = {"panels": s["chembl_panels"], "targets": s["chembl_targets"], "hsd_panels": s["chembl_hsd_panels"],
               "hsd_median_sd": round(s["chembl_hsd_median_sd"], 2), "hsd_median_sd_3": round(s["chembl_hsd_median_sd"], 3),
               "other_panels": s["chembl_other_panels"], "other_median_sd": round(s["chembl_other_median_sd"], 2),
               "other_median_sd_3": round(s["chembl_other_median_sd"], 3), "mw_p": round(s["chembl_mw_p"], 3),
               "sd_ratio": round(s["chembl_hsd_median_sd"] / s["chembl_other_median_sd"], 2),
               "targets_ge4": s["chembl_targets_ge4"], "hsd_rank_ge4": s["chembl_hsd_rank_ge4"],
               "hsd_shared_with_bindingdb": s["chembl_hsd_shared_with_bdb"], "hsd_nonoverlap": s["chembl_hsd_nonoverlap"],
               "hsd_nonoverlap_median_sd": round(s["chembl_hsd_nonoverlap_median_sd"], 3),
               "nonoverlap_mw_p": round(s["chembl_nonoverlap_mw_p"], 2),
               "per_target": {r.sym: {"panels": int(r.panels), "median_sd": round(r.median_sd, 2)} for r in per4.itertuples()}}
N["crossassay"] = {"panels": s["crossassay_panels"], "median_sd": round(s["crossassay_median_sd"], 2),
                   "median_sd_3": round(s["crossassay_median_sd"], 3), "median_rho": round(s["crossassay_median_rho"], 2),
                   "mw_p": float(f'{s["crossassay_mw_p"]:.2g}'), "shared_docs": s["crossassay_shared_docs"],
                   "mw_p_disjoint": float(f'{s["crossassay_mw_p_disjoint"]:.2g}')}
json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
