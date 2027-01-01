#!/usr/bin/env python3
"""Merge the per-step number files (results/n02.json, n03.json, n04.json) into analysis/fibronectin-edb/numbers.json and
add the derived values quoted in the web text. No new computation on raw data happens here."""
from common import *

N = {"shares": json.load(open(RES / "n02.json")), "arteries": json.load(open(RES / "n03.json")),
     "gtex_portal": json.load(open(RES / "n04.json"))}
s = N["shares"]
D = {}
lead = s["lead"]["median_share"]
# organ shares over the pooled reference median, and in points above it
D["organ_minus_lead_points"] = {t: 100 * (s["gtex"][t]["median_share"] - lead) for t in ORGANS}
D["organ_over_lead"] = {t: s["gtex"][t]["median_share"] / lead for t in ORGANS}
D["n_tumor_types_above_organs"] = {t: len(s["gtex"][t]["types_above"]) for t in ORGANS}
# GTEx organ minus same-organ TCGA tumor, and TCGA adjacent normal minus tumor (points)
so = s["same_organ"]
D["gtex_minus_tumor_points"] = {"Prostate": 100 * (s["gtex"]["Prostate"]["median_share"] - so["PRAD"]["tumor_median"]),
                                "Colon - Transverse": 100 * (s["gtex"]["Colon - Transverse"]["median_share"] -
                                                             so["COAD"]["tumor_median"]),
                                "Stomach": 100 * (s["gtex"]["Stomach"]["median_share"] - so["STAD"]["tumor_median"])}
# paired tumor-adjacent: median within-pair fold change in EDB RPM (pseudocount 0.1 RPM, as in 02_shares.py)
D["paired_rpm_fold"] = {p: 2 ** v["median_rpm_log2_ratio"] for p, v in s["paired"].items()}
DG = s["paired_summary"]["dg_types_tested"]
D["paired_rpm_fold_dg_range"] = [min(D["paired_rpm_fold"][p] for p in DG), max(D["paired_rpm_fold"][p] for p in DG)]
D["paired_share_diff_dg_range_points"] = [100 * min(s["paired"][p]["median_diff"] for p in DG),
                                          100 * max(s["paired"][p]["median_diff"] for p in DG)]
D["adjacent_dg_range"] = [min(s["adjacent_dg"].values()), max(s["adjacent_dg"].values())]
D["paired_n_total_three_organs"] = sum(s["paired"][p]["n_pairs"] for p in ("PRAD", "COAD", "STAD"))
# post-mortem: ventilator cases against the pooled tumor reference
D["ventilator_minus_lead_points"] = {t: 100 * (s["postmortem"][t]["ventilator (Hardy 0)"]["median"] - lead)
                                     for t in ORGANS}
D["postmortem_min_median"] = min(v["median"] for t in ORGANS for k, v in s["postmortem"][t].items()
                                 if isinstance(v, dict))
D["postmortem_min_ci_lo"] = min(v["ci"][0] for t in ORGANS for k, v in s["postmortem"][t].items()
                                if isinstance(v, dict))
D["ischemic_rho_range"] = [min(s["postmortem"][t]["rho_ischemic"] for t in ORGANS),
                           max(s["postmortem"][t]["rho_ischemic"] for t in ORGANS)]
D["n_ventilator_three_organs"] = sum(s["postmortem"][t]["ventilator (Hardy 0)"]["n"] for t in ORGANS)
# GTEx portal alignment against recount3 (points)
g = N["gtex_portal"]
D["portal_minus_recount3_points"] = {t: 100 * (g[t]["median_portal"] - g[t]["median_recount3"]) for t in ORGANS}
D["portal_organ_range"] = [min(g[t]["median_portal"] for t in ORGANS), max(g[t]["median_portal"] for t in ORGANS)]
# amount (RPM): GTEx organs and same-organ tumors
a = s["amount"]
D["colon_over_coad_rpm"] = a["Colon - Transverse"]["rpm"] / a["COAD"]
D["stomach_over_stad_rpm"] = a["Stomach"]["rpm"] / a["STAD"]
D["prostate_over_prad_rpm"] = a["Prostate"]["rpm"] / a["PRAD"]
D["artery_fold_range"] = [min(a[t]["fold_vs_lead"] for t in ARTERIES), max(a[t]["fold_vs_lead"] for t in ARTERIES)]
N["derived"] = D
dump(N, HERE / "numbers.json")
print(json.dumps(D, indent=1, default=float))
