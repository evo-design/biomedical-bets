"""Collect the values shown on the page into numbers.json (rounded as displayed). Reads results/ only."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES

T = lambda f: pd.read_csv(RES / f, sep="\t")
S = json.load(open(RES / "summary.json"))
N = {}
for k in ["n_arrays", "n_probes", "n_ad_arrays", "n_ctrl_arrays", "n_ad_donors", "n_ctrl_donors", "n_ad_arrays_dep_F",
          "n_ad_arrays_dep_M", "n_Y_probes", "n_XIST_probes", "n_called", "n_xy_pos", "n_mismatch", "n_mismatch_ad",
          "n_mismatch_ctrl", "n_mismatch_ad_depF", "n_mismatch_ad_depM", "n_ad_donors_affected", "n_donor_level",
          "n_donor_level_all_arrays", "n_single_ad", "n_single_ctrl", "fp_n_clean_donors", "fp_n_probes",
          "cao_design_n_arrays", "cao_design_n_affected", "cao_design_n_affected_ad", "cao_design_n_affected_ctrl",
          "hc_dep_FAD", "hc_dep_FAD_called_M", "hc_dep_MAD", "hc_dep_MAD_called_F", "n_relabeled", "n_dropped",
          "yuan_n_excluded_xist_y", "yuan_n_ctrl_mismatch_in_list", "yuan_n_ec_pair_in_list"]:
    N[k] = int(S[k])
N["n_uncalled"] = N["n_arrays"] - N["n_called"]
N["n_agree"] = N["n_called"] - N["n_mismatch"]
N["cao_null_k_move"], N["cao_null_k_drop"] = int(S["cao_null_k_move"]), int(S["cao_null_k_drop"])
N["n_mismatch_single"] = N["n_single_ad"] + N["n_single_ctrl"]
N["n_donor_level_arrays"] = int(sum(S["donor_level_n_called"]))
N["pct_ad_arrays_mismatch"] = round(100 * N["n_mismatch_ad"] / N["n_ad_arrays"])
N["pct_ad_donors_affected"] = round(100 * N["n_ad_donors_affected"] / N["n_ad_donors"])
for k in ["Y_separation", "X_separation"]:
    N[k] = round(S[k], 1)
for k in ["Ys_median_donor_level", "Ys_median_donor_level_all_arrays", "Ys_median_typical_male", "Xs_median_donor_level",
          "Xs_median_typical_male", "Xs_median_typical_female"]:
    N[k] = round(S[k], 2)
N["xy_pos_Ys_donor_level"] = round(min(S["xy_pos_Ys"]), 2)
for k in ["fp_same_median", "fp_same_p025", "fp_diff_median", "fp_diff_p999", "fp_diff_p975", "single_ad_own_r_max",
          "single_ctrl_own_r_max"]:
    N[k] = round(S[k], 2)
fl = T("fingerprint_flagged.tsv")
dl = fl[fl.kind == "donor_level"]
N["fp_dl_median_min"], N["fp_dl_median_max"] = round(dl.r_median.min(), 2), round(dl.r_median.max(), 2)
N["fp_dl_r_min"], N["fp_dl_r_max"] = round(dl.r_min.min(), 2), round(dl.r_max.max(), 2)
N["ec_pair_r_low"], N["ec_pair_r_high"] = (round(v, 2) for v in sorted(S["ctrl_ec_reciprocal_r"][0]))
# exchanges beyond the sex calls: AD23 and AD36 hippocampus arrays, and the C63 / C54 control pair (01_calls.py)
N["swap_ad_other_r_min"] = round(min(S["swap_ad_other_r"]), 2)
N["swap_ad_own_r_min"], N["swap_ad_own_r_max"] = round(S["swap_ad_own_r_min"], 2), round(S["swap_ad_own_r_max"], 2)
(N["swap_ad_age"],) = S["swap_ad_age"]
N["swap_ad_mmse_low"], N["swap_ad_mmse_high"] = min(S["swap_ad_mmse"]), max(S["swap_ad_mmse"])
N["swap_ctrl_c63_r_c54_min"] = round(min(S["swap_ctrl_c63_r_c54"]), 2)
N["swap_ctrl_c63_r_c54_max"] = round(max(S["swap_ctrl_c63_r_c54"]), 2)
N["swap_ctrl_c54_own_r_max"] = round(S["swap_ctrl_c54_own_r_max"], 2)
N["yuan_n_c63_c54_in_list"] = int(S["yuan_n_c63_c54_in_list"])
# a further link between two male controls: arrays of C8 whose best fingerprint match is a C93 array and beats their
# own donor's other arrays (fingerprint_cross_donor.tsv, written by 01_calls.py)
fx = T("fingerprint_cross_donor.tsv")
lk = fx[(fx.donor == "C8") & (fx.best_other_donor == "C93") & fx.other_beats_own.astype(bool)]
N["link_c8_c93_n"] = int(len(lk))
N["link_c8_c93_r_min"], N["link_c8_c93_r_max"] = round(lk.best_other_r.min(), 2), round(lk.best_other_r.max(), 2)
N["link_c8_c93_own_max_min"] = round(lk.own_r_max.min(), 2)
N["link_c8_c93_own_max_max"] = round(lk.own_r_max.max(), 2)
# control arrays of the two possible swaps (entorhinal pair and C63 / C54 pair) among Yuan et al.'s exclusions
N["yuan_n_swap_arrays_in_list"] = int(S["yuan_n_ec_pair_in_list"]) + N["yuan_n_c63_c54_in_list"]
cao = T("cao_rerun.tsv").set_index("labels")
for lab in ["deposited", "corrected"]:
    N[f"cao_{lab}_n"] = int(cao.loc[lab, "n_probesets"])
    N[f"cao_{lab}_F"], N[f"cao_{lab}_M"] = int(cao.loc[lab, "n_F"]), int(cao.loc[lab, "n_M"])
null = T("cao_null.tsv").n_probesets.to_numpy()
N["cao_null_draws"] = int(len(null))
N["cao_null_median"] = int(np.median(null))
N["cao_null_p95"] = int(round(np.percentile(null, 95)))
N["cao_corrected_pctile"] = round(100 * float((null < N["cao_corrected_n"]).mean()), 1)
N["cao_fold"] = round(N["cao_corrected_n"] / N["cao_deposited_n"], 1)
it = T("interaction.tsv").set_index("labels")
N["slc_p_deposited"], N["slc_p_corrected"] = round(float(it.loc["deposited", "p"]), 3), round(float(it.loc["corrected", "p"]), 3)
N["slc_n_deposited"], N["slc_n_corrected"] = int(it.loc["deposited", "n"]), int(it.loc["corrected", "n"])
hc = T("hc_limma.tsv").set_index("labels")
for lab in ["deposited", "corrected"]:
    r = hc.loc[lab]
    N[f"hc_{lab}_F"], N[f"hc_{lab}_M"] = int(r.F_AD_vs_F_CT), int(r.M_AD_vs_M_CT)
    N[f"hc_{lab}_ratio"] = round(float(r.ratio_F_over_M), 1)
    for g in ["n_AD_F", "n_AD_M", "n_CT_F", "n_CT_M"]:
        N[f"hc_{lab}_{g}"] = int(r[g])
for lab in ["deposited", "corrected"]:
    N[f"hc_loo_{lab}_ratio_min"] = round(S[f"hc_loo_{lab}_ratio_min"], 1)
    N[f"hc_loo_{lab}_ratio_max"] = round(S[f"hc_loo_{lab}_ratio_max"], 1)
# probe sets expected to pass unadjusted P < 0.05 by chance alone (5% of all probe sets)
N["hc_chance_n"] = int(round(0.05 * N["n_probes"]))
# hippocampus controls: the design keeps controls aged 60 to 99 (01_calls.py); count those left out
ac = T("array_calls.tsv")
hcc = ac[(ac.region == "HC") & ~ac.is_ad.astype(bool)]
young = hcc[~hcc.age.between(60, 99)]
N["hc_ctrl_n_kept"] = int(hcc.age.between(60, 99).sum())
N["hc_ctrl_n_excluded_age"] = len(young)
N["hc_ctrl_excluded_age_min"], N["hc_ctrl_excluded_age_max"] = int(young.age.min()), int(young.age.max())
rec = T("geo_record.tsv").iloc[0]
N["geo_submission_year"] = int(rec.Series_submission_date.split()[-1])
N["geo_update_year"] = int(rec.Series_last_update_date.split()[-1])
N["geo_update_day"] = int(rec.Series_last_update_date.split()[1])
N["geo_submission_day"] = int(rec.Series_submission_date.split()[1])
for k, v in N.items():
    if isinstance(v, (np.integer, np.floating)):
        N[k] = v.item()
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
