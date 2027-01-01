#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (values rounded as displayed, computed here)."""
import json

import pandas as pd

from common import HERE, RES, r


def pct(x, k=1):
    return r(100 * x, k)


def main():
    s = json.load(open(RES / "stats.json"))
    H, L, A, S, G = s["headline"], s["leukocyte"], s["absolute"], s["screen"], s["gene_scan"]
    N = {"n_primary_patients": s["n_primary_patients"]}

    def fit(prefix, f, k=3):
        N[f"{prefix}"] = r(f["interaction"], k)
        N[f"{prefix}_lo"] = r(f["lo"], k)
        N[f"{prefix}_hi"] = r(f["hi"], k)
        N[f"{prefix}_n"] = f["n"]
        N[f"{prefix}_n_del"] = f["n_del"]
        N[f"{prefix}_n_types"] = f["n_types"]
        N[f"{prefix}_neutral_slope"] = r(f["neutral_slope"], 3)

    fit("mtap", H["MTAP"])
    N["mtap_p"] = float(f"{H['MTAP']['p']:.2e}")
    fit("mtap_noGBM", H["MTAP_without_GBM"])
    fit("mtap_called", H["MTAP_called_only"])
    fit("mtap_pge05", H["MTAP_purity_ge_0.5"])
    fit("cdkn2a", H["CDKN2A"])
    fit("rplp0", H["RPLP0"])
    N["n_neutral"] = H["n_neutral"]
    N["types_negative"], N["types_ge20"] = H["types_negative"], H["types_ge20"]
    N["types_ge20_negative"], N["types_ge20_ci_below_0"] = H["types_ge20_negative"], H["types_ge20_ci_below_0"]
    fit("lf_mtap", L["MTAP"])
    fit("lf_mtap_noGBM", L["MTAP_without_GBM"])
    fit("lf_rplp0", L["RPLP0"])

    # gene scan
    for k in ["n_scanned", "n_control", "n_9p", "control_more_negative_than_MTAP", "rank_MTAP_all"]:
        N[f"scan_{k}"] = G[k]
    N["scan_control_q01"] = r(G["control_q01"], 3)
    N["scan_control_q99"] = r(G["control_q99"], 3)
    N["scan_control_median"] = r(G["control_median"], 3)
    N["scan_MTAP_z"] = r(G["MTAP_z"], 1)
    sc = pd.read_csv(RES / "gene_scan_annotated.tsv", sep="\t").set_index("gene")
    N["scan_CDKN2A_rank"] = int((sc["interaction"] < sc.loc["CDKN2A", "interaction"]).sum()) + 1

    # mixture fit among ABSOLUTE clonal homozygous deletions
    N["hd_n"], N["hd_types"] = A["n_hd"], A["n_types_hd"]
    N["hd_median_frac_pct"] = pct(A["median_frac"], 0)
    N["hd_q25_pct"], N["hd_q75_pct"] = pct(A["q25_frac"], 0), pct(A["q75_frac"], 0)
    for lab, f in [("all", A["fit_all"]), ("noGBM", A["fit_without_GBM"])]:
        N[f"mix_{lab}_n"] = f["n"]
        N[f"mix_{lab}_intercept_pct"] = pct(f["intercept"], 1)
        N[f"mix_{lab}_int_lo_pct"] = pct(f["int_lo"], 1)
        N[f"mix_{lab}_int_hi_pct"] = pct(f["int_hi"], 1)
        N[f"mix_{lab}_slope"] = r(f["slope"], 2)
        N[f"mix_{lab}_slope_lo"] = r(f["slope_lo"], 2)
        N[f"mix_{lab}_slope_hi"] = r(f["slope_hi"], 2)
        N[f"mix_{lab}_rho"] = r(f["spearman_purity"], 2)
    W = A["fit_with_leuk"]
    N["mix_leuk_n"] = W["n"]
    N["mix_leuk_coef"], N["mix_leuk_lo"], N["mix_leuk_hi"] = r(W["leuk"], 2), r(W["leuk_lo"], 2), r(W["leuk_hi"], 2)
    N["mix_leuk_nontumour"] = r(W["nontumour"], 2)
    N["mix_all_intercept"] = r(A["fit_all"]["intercept"], 3)
    N["types_ge15"], N["types_ge15_slope_pos"] = A["types_ge15"], A["types_ge15_slope_ci_above_0"]
    for b, v in A["by_bin"].items():
        key = {"<=0.4": "le40", "0.4-0.6": "40_60", "0.6-0.8": "60_80", ">0.8": "gt80"}[b]
        N[f"resid_{key}_median_pct"] = pct(v["median"], 0)
        N[f"resid_{key}_n"] = int(v["n"])
    N["hd_purity_lt_0.2"] = A["n_hd_purity_lt_0.2"]
    N["hd_purity_lt_0.2_pct"] = pct(A["n_hd_purity_lt_0.2"] / A["n_hd"], 1)
    N["hd_purity_le_0.4"] = A["n_hd_purity_le_0.4"]
    ft = pd.read_csv(RES / "residual_fit_by_type.tsv", sep="\t").set_index("type")
    N["mix_PAAD_slope"] = r(ft.loc["PAAD", "slope"], 2)
    N["mix_PAAD_median_frac_pct"] = pct(ft.loc["PAAD", "median_frac"], 0)
    N["mix_slope_min"], N["mix_slope_max"] = r(ft["slope"].min(), 2), r(ft["slope"].max(), 2)

    # markers
    mk = pd.read_csv(RES / "marker_correlations.tsv", sep="\t")
    a = mk[(mk["subset"] == "without_GBM")]
    N["marker_del_r_min"], N["marker_del_r_max"] = r(a.loc[a["class"] == "del", "r"].min(), 2), r(a.loc[a["class"] == "del", "r"].max(), 2)
    N["marker_neu_r_min"], N["marker_neu_r_max"] = r(a.loc[a["class"] == "neu", "r"].min(), 2), r(a.loc[a["class"] == "neu", "r"].max(), 2)
    N["marker_n_del_noGBM"] = int(a.loc[a["class"] == "del", "n"].iloc[0])
    N["marker_n_neu_noGBM"] = int(a.loc[a["class"] == "neu", "n"].iloc[0])
    N["n_markers"] = int(a["marker"].nunique())
    g = mk[(mk["subset"] == "GBM") & (mk["marker"] == "AIF1")].set_index("class")
    N["gbm_aif1_del_r"], N["gbm_aif1_neu_r"] = r(g.loc["del", "r"], 2), r(g.loc["neu", "r"], 2)
    N["gbm_n_del"], N["gbm_n_neu"] = int(g.loc["del", "n"]), int(g.loc["neu", "n"])

    # RNA screen
    N["screen_types"], N["screen_pos"], N["screen_neg"] = S["n_types"], S["n_pos"], S["n_neg"]
    key = {"<=0.4": "le40", "0.4-0.6": "40_60", "0.6-0.8": "60_80", ">0.8": "gt80", "all": "all"}
    for rule, nm in [("call", "fixed"), ("call_rna_purity", "purity"), ("call_rna_markers", "markers"), ("call_rna", "pooled")]:
        for b, v in S[rule].items():
            k = key[b]
            N[f"sens_{nm}_{k}_pct"] = pct(v["sens"], 1)
            N[f"sens_{nm}_{k}_lo_pct"] = pct(v["lo"], 1)
            N[f"sens_{nm}_{k}_hi_pct"] = pct(v["hi"], 1)
            N[f"det_{nm}_{k}"] = int(v["detected"])
            N[f"npos_{k}"] = int(v["n_pos"])
            N[f"nneg_{k}"] = int(v["n_neg"])
            N[f"spec_{nm}_{k}_pct"] = pct(v["spec"], 1)
    N["sens_drop_pts"] = pct(S["sens_drop"], 1)
    N["sens_drop_lo_pts"] = pct(S["sens_drop_lo"], 1)
    N["sens_drop_hi_pts"] = pct(S["sens_drop_hi"], 1)
    N["screen_fisher_p"] = float(f"{S['fisher_low_vs_high']:.2e}")
    N["high_detected"], N["high_n"] = S["high_detected"], S["high_n"]
    N["missed_n"] = S["missed_n"]
    N["missed_median_purity"], N["detected_median_purity"] = r(S["missed_median_purity"], 2), r(S["detected_median_purity"], 2)
    N["missed_low_n"] = N["npos_le40"] - N["det_fixed_le40"]
    N["recovered_by_purity_le40"] = N["det_purity_le40"] - N["det_fixed_le40"]
    N["gistic_conc_low_det"], N["gistic_conc_low_n"] = S["gistic_concordant_low"]
    N["gistic_conc_low_pct"] = pct(S["gistic_concordant_low"][0] / S["gistic_concordant_low"][1], 0)
    N["sens_noPAAD_le40_pct"] = pct(S["sens_without_PAAD_low"], 0)
    N["det_noPAAD_le40"], N["n_noPAAD_le40"] = S["detected_without_PAAD_low"], S["n_without_PAAD_low"]
    P = S["PAAD"]
    N["paad_n"], N["paad_hd"], N["paad_detected"] = P["n"], P["n_hd"], P["detected"]
    N["paad_missed"] = P["n_hd"] - P["detected"]
    N["paad_detected_pct"] = pct(P["detected"] / P["n_hd"], 0)
    N["paad_detected_lo_pct"], N["paad_detected_hi_pct"] = pct(P["detected_ci"][0], 0), pct(P["detected_ci"][1], 0)
    N["paad_detected_purity_aware"] = P["detected_purity_aware"]
    N["paad_spec_pct"], N["paad_spec_purity_aware_pct"] = pct(P["spec"], 1), pct(P["spec_purity_aware"], 1)
    N["paad_median_purity_hd"], N["paad_median_purity_all"] = r(P["median_purity_hd"], 2), r(P["median_purity_all"], 2)
    N["paad_missed_median_purity"], N["paad_detected_median_purity"] = r(P["missed_median_purity"], 2), r(P["detected_median_purity"], 2)
    N["paad_hd_share_pct"] = pct(P["n_hd"] / P["n"], 0)
    N["paad_neg"] = P["n"] - P["n_hd"]
    pt = pd.read_csv(RES / "per_type_interaction.tsv", sep="\t").set_index("type")
    N["coad_n_del"], N["thym_n_del"] = int(pt.loc["COAD", "n_del"]), int(pt.loc["THYM", "n_del"])
    N["positive_types"] = sorted(pt.index[pt["interaction"] > 0].tolist())
    bt = pd.read_csv(RES / "screen_by_type.tsv", sep="\t")
    N["types_sens_ge_0.9"] = int((bt["sens"] >= 0.9).sum())
    with open(HERE / "numbers.json", "w") as fh:
        json.dump(N, fh, indent=1, sort_keys=True)
    print(f"wrote {len(N)} numbers")


if __name__ == "__main__":
    main()
