"""Step 04. Collect the values shown on the page into numbers.json (rounding done here, from results/)."""
import json

import pandas as pd

from common import GENES, HERE, OXQ, RES, load

h, s, dm = load("hap1.json"), load("screens.json"), load("depmap.json")
q = pd.read_csv(RES / "hap1_queries.tsv", sep="\t")
pq = q[q.gene == "PGP"].set_index("query")


def r(x, n):
    return None if x is None else round(float(x), n)


def pct(x, n=1):
    """Fraction to percent, rounded."""
    return round(100 * float(x), n)


# Analysis parameters (the 1.5-fold and 0.25 matching windows are set in 01_hap1.py) are listed in
# cited_numbers.tsv and are not copied here; the masking cut below is applied in this script.
CI_MASK_CUT = 0.01

gw = h["genome_wide"]
P = h["PGP"]
num = {
    "hap1": {
        "n_queries": h["n_queries"], "n_oxphos_queries": h["n_oxphos_queries"],
        "n_nonmito_queries": h["n_nonmito_queries"], "n_other_mito_queries": h["n_other_mito_queries"],
        "n_mito_queries": h["n_mito_queries"],
        "n_genes": gw["n_genes_all_queries"],
        "pgp_calls_oxphos": P["k_test"], "pgp_calls_nonmito": P["k_ref"], "pgp_p": float(f"{P['p_onesided']:.2g}"),
        "pgp_called_queries": P["called"],
        "pgp_qgi": {k: r(pq.at[k, "qGI"], 2) for k in OXQ},
        "pgp_fdr_nsun3": r(pq.at["NSUN3", "FDR"], 2),
        "got1_calls_oxphos": h["GOT1"]["k_test"], "got1_calls_nonmito": h["GOT1"]["k_ref"],
        "got1_p": float(f"{h['GOT1']['p_onesided']:.2g}"),
        "pfkp_calls_oxphos": h["PFKP"]["k_test"], "pfkp_calls_nonmito": h["PFKP"]["k_ref"],
        "pfkp_p": r(h["PFKP"]["p_onesided"], 4),
        "pgp_neg_rate_nonmito_pct": pct(P["neg_rate_nonmito"]),
        "pgp_neg_rate_percentile": round(100 * gw["PGP"]["neg_rate_pct_among_genes"]),
        "pgp_any_call_pct": round(100 * P["any_call_rate_all"]),
        "pgp_d_baseline": r(pq.loc[[x for x in pq.index if pq.at[x, "class"] == "nonmito"], "d"].median(), 2),
        "pgp_d_called_min": r(pq.loc[P["called"], "d"].min(), 2),
        "pgp_d_called_max": r(pq.loc[P["called"], "d"].max(), 2),
        "pgp_rank_by_p": gw["PGP"]["rank_by_p"], "got1_rank_by_p": gw["GOT1"]["rank_by_p"],
        "pfkp_rank_by_p": gw["PFKP"]["rank_by_p"],
        "n_genes_ge8": gw["n_genes_ge8_of_10"],
        "freq_matched_n": gw["freq_matched"]["n"], "freq_matched_lo_pct": pct(gw["freq_matched"]["lo"]),
        "freq_matched_hi_pct": pct(gw["freq_matched"]["hi"]), "freq_matched_median": gw["freq_matched"]["median_k_ox"],
        "freq_matched_n_ge8": gw["freq_matched"]["n_ge8"],
        "freq_matched_n_ge6": sum(v for k, v in gw["freq_matched"]["k_ox_counts"].items() if int(k) >= 6),
        "d_matched_n": gw["d_matched"]["n"], "d_matched_median": gw["d_matched"]["median_k_ox"],
        "d_matched_n_ge8": gw["d_matched"]["n_ge8"],
        "query_neg_calls_median_oxphos": h["query_neg_calls"]["median_oxphos"],
        "query_neg_calls_median_nonmito": h["query_neg_calls"]["median_nonmito"],
        "query_neg_calls_min_oxphos": min(h["query_neg_calls"]["per_oxphos_query"].values()),
        "query_neg_calls_max_oxphos": max(h["query_neg_calls"]["per_oxphos_query"].values()),
        "pgp_calls_other_mito": P["other_mito"]["k_test"], "pgp_p_other_mito": r(P["other_mito"]["p_onesided"], 2),
        "pgp_other_mito_called": P["other_mito"]["called"],
        "rule_set_calls": P["rule_set"]["k_test"], "rule_set_n": P["rule_set"]["n_test"],
        "rule_set_p": float(f"{P['rule_set']['p_onesided']:.2g}"),
        "pgp_qgi_tmem126a": r(q[(q.gene == "PGP") & (q["query"] == "TMEM126A")].qGI.iloc[0], 2),
        "ci_masked_queries": sorted(k for k in OXQ if h["ci_masking_control"][k]["p_ci_higher"] < CI_MASK_CUT),
        "ci_masked_n": sum(h["ci_masking_control"][k]["p_ci_higher"] < CI_MASK_CUT for k in OXQ),
        "pgp_calls_in_masked": sum(h["ci_masking_control"][k]["p_ci_higher"] < CI_MASK_CUT and k in P["called"] for k in OXQ),
        "tmem126a_mask_p": r(h["ci_masking_control"]["TMEM126A"]["p_ci_higher"], 2),
        "rank2_symbol": gw["top5_by_p"][1]["symbol"],
        "no_self_n_nonmito": P["no_self_query"]["n_ref"], "no_self_p": float(f"{P['no_self_query']['p_onesided']:.2g}"),
    },
    "hek293": {
        "n_genes": s["hek293"]["CAP"]["n_genes"], "n_ribo": s["hek293"]["n_ribo"],
        "control_p": float(f"{s['hek293']['CAP']['control_ribo_higher_p']:.2g}"),
        "pgp_cap_score": r(s["hek293"]["CAP"]["PGP"]["score"], 3),
        "pgp_cap_pct": pct(s["hek293"]["CAP"]["PGP"]["pct"], 2),
        "pgp_actcap_pct": pct(s["hek293"]["ACTCAP"]["PGP"]["pct"], 1),
        "pgp_act_pct": pct(s["hek293"]["ACT"]["PGP"]["pct"], 0),
        "pgp_beta_etoh": r(s["hek293"]["abs_EtOH"]["PGP"]["beta"], 3),
        "pgp_beta_cap": r(s["hek293"]["abs_CAP"]["PGP"]["beta"], 3),
        "pgp_beta_cap_pct": pct(s["hek293"]["abs_CAP"]["PGP"]["pct"], 1),
        "pgp_beta_etoh_pct": pct(s["hek293"]["abs_EtOH"]["PGP"]["pct"], 0),
        "got1_cap_pct": pct(s["hek293"]["CAP"]["GOT1"]["pct"], 0),
        "pc_cap_pct": pct(s["hek293"]["CAP"]["PC"]["pct"], 0),
        "pfkp_cap_pct": pct(s["hek293"]["CAP"]["PFKP"]["pct"], 2),
        "pfkp_beta_etoh": r(s["hek293"]["abs_EtOH"]["PFKP"]["beta"], 2),
        "pfkp_beta_cap": r(s["hek293"]["abs_CAP"]["PFKP"]["beta"], 2),
        "got1_beta_etoh": r(s["hek293"]["abs_EtOH"]["GOT1"]["beta"], 2),
        "got1_beta_cap": r(s["hek293"]["abs_CAP"]["GOT1"]["beta"], 2),
        "pc_beta_etoh": r(s["hek293"]["abs_EtOH"]["PC"]["beta"], 2),
        "pc_beta_cap": r(s["hek293"]["abs_CAP"]["PC"]["beta"], 2),
    },
    "k562": {k: {"dZ": r(v["PGP"]["dZ"], 2), "pct": pct(v["PGP"]["pct"], 2), "hit": v["PGP"]["hit"]}
             for k, v in s["k562_to2019"].items()},
    "mubritinib": {"RANKS": r(s["mubritinib"]["RANKS"], 2), "pct": pct(s["mubritinib"]["pct"], 2),
                   "FDR": r(s["mubritinib"]["FDR"], 2)},
    "onc": {k: {"pgp_pct": pct(v["PGP"]["pct"], 1), "clpp_pct": pct(v["CLPP"]["pct"], 1)} for k, v in s["onc"].items()},
    "imt1": {"lfc": r(s["imt1"]["lfc"], 2), "p": r(s["imt1"]["p"], 2), "pct": pct(s["imt1"]["pct"], 0)},
    "depmap": {
        "n_lines": dm["n_lines"], "n_low": dm["n_low"], "n_rest": dm["n_lines"] - dm["n_low"],
        "n_ci_proteins": dm["n_ci_proteins"], "low_pct": round(100 * dm["low_quantile"]),
        "control_p": r(dm["control_ci_less_essential_p"], 4),
        "pgp_p": r(dm["PGP"]["p_more_essential_in_low"], 3),
        "pgp_mean_low": r(dm["PGP"]["raw_mean_low"], 2), "pgp_mean_rest": r(dm["PGP"]["raw_mean_rest"], 2),
        "pgp_rank": dm["PGP"]["rank_among_genes"], "n_genes": dm["n_genes_baserate"],
        "got1_p": r(dm["GOT1"]["p_more_essential_in_low"], 2), "pfkp_p": r(dm["PFKP"]["p_more_essential_in_low"], 4),
        "baserate_pct": pct(dm["baserate_p_more_essential_lt_0.05"], 1),
    },
}
with open(HERE / "numbers.json", "w") as fh:
    json.dump(num, fh, indent=1, sort_keys=True)
    fh.write("\n")
print(json.dumps(num, indent=1)[:4000])
