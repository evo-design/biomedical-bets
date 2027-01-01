"""Step 09. Add the values shown for Figure 3 (evidence text, prior art and caption) to numbers.json, under "pfk".
Runs after 04_numbers.py, which writes the rest of numbers.json. Rounding is done here, from results/ only."""
import json

from common import CIQ, CVQ, HERE, ISOFORMS, load

h, dm = load("pfk_hap1.json"), load("pfk_depmap.json")


def r(x, n):
    return round(float(x), n)


def pct(x, n=0):
    v = round(100 * float(x), n)
    return int(v) if n == 0 else v


P, L, M = h["PFKP"], h["PFKL"], h["PFKM"]
k = h["k562_to2019"]
kd = {g: [k[d][g]["dZ"] for d in k] for g in ISOFORMS}
x = dm["expression"]
num = {
    "hap1": {
        "n_queries": h["n_queries"], "n_oxphos_queries": h["n_oxphos_queries"],
        "n_nonmito_queries": h["n_nonmito_queries"], "n_other_mito_queries": h["n_other_mito_queries"],
        "n_queries_not_oxphos": h["n_queries"] - h["n_oxphos_queries"],
        "n_library_genes": h["n_library_genes"],
        "n_scored_ci": sorted({h[f"n_scored_{q}"] for q in CIQ}),
        "pfkp_qgi_ndufa2": r(P["qgi_NDUFA2"], 2), "pfkp_qgi_foxred1": r(P["qgi_FOXRED1"], 2),
        "pfkp_fdr_ndufa2": float(f"{P['fdr_NDUFA2']:.2g}"), "pfkp_fdr_foxred1": float(f"{P['fdr_FOXRED1']:.2g}"),
        "pfkp_rank_ndufa2": P["rank_NDUFA2"], "pfkp_rank_foxred1": P["rank_FOXRED1"],
        "pfkp_nonmito_min": r(P["nonmito_min"], 2), "pfkp_nonmito_min_query": P["nonmito_min_query"],
        "pfkp_nonmito_p5": r(P["nonmito_p5"], 2),
        "pfkp_ci_below_nonmito_min": P["ci_below_nonmito_min"],
        "pfkp_calls_oxphos": P["oxphos_k_neg"], "pfkp_calls_nonmito": P["nonmito_k_neg"],
        "pfkp_called_queries": P["oxphos_called"],
        "pfkp_qgi_cv": {q: r(P[f"qgi_{q}"], 2) for q in CVQ},
        "pfkl_qgi": {q: r(L[f"qgi_{q}"], 2) for q in CIQ},
        "pfkm_qgi": {q: r(M[f"qgi_{q}"], 2) for q in CIQ},
        "pfkl_calls_oxphos": L["oxphos_k_neg"], "pfkm_calls_oxphos": M["oxphos_k_neg"],
        "pfkl_calls_nonmito": L["nonmito_k_neg"], "pfkm_calls_nonmito": M["nonmito_k_neg"],
        "pfkl_rank_ndufa2": L["rank_NDUFA2"], "pfkm_rank_ndufa2": M["rank_NDUFA2"],
        "pfkp_d_baseline": r(P["d_baseline_median_nonmito"], 2),
        "pfkl_d_baseline": r(L["d_baseline_median_nonmito"], 2),
        "pfkm_d_baseline": r(M["d_baseline_median_nonmito"], 2),
        "got1_rank_ndufa2": h["GOT1"]["rank_NDUFA2"], "got1_rank_foxred1": h["GOT1"]["rank_FOXRED1"],
        "n_genes_ci_called_below_own_nonmito_min": h["n_genes_ci_both_called_and_below_own_nonmito_min"],
        "genes_ci_called_below_own_nonmito_min": h["genes_ci_both_called_and_below_own_nonmito_min"],
    },
    "k562": {
        "n_drugs": len(k),
        "pfkp_dz_min": r(min(kd["PFKP"]), 2), "pfkp_dz_max": r(max(kd["PFKP"]), 2),
        "pfkl_dz_min": r(min(kd["PFKL"]), 2), "pfkl_dz_max": r(max(kd["PFKL"]), 2),
        "pfkm_dz_min": r(min(kd["PFKM"]), 2), "pfkm_dz_max": r(max(kd["PFKM"]), 2),
    },
    "rna": {
        "hap1_log2tpm1": {g: r(x["HAP1"][g]["log2tpm1"], 2) for g in ISOFORMS},
        "hap1_pfkm_pct_among_lines": pct(x["HAP1"]["PFKM"]["pct_among_lines"]),
        "hap1_pfkp_share_pct": pct(x["HAP1"]["PFKP_share"]),
        "k562_log2tpm1": {g: r(x["K562"][g]["log2tpm1"], 2) for g in ISOFORMS},
        "n_lines_rna": x["n_lines_rna"],
        "pfkp_mrna_low_median": r(x["PFKP_mrna_low_median"], 2),
        "pfkp_mrna_rest_median": r(x["PFKP_mrna_rest_median"], 2),
        "pfkp_mrna_p": r(x["PFKP_mrna_p_twosided"], 3),
        "pfkp_share_vs_effect_rho": r(x["PFKP_share_vs_effect_all_lines"]["rho"], 2),
        "pfkp_share_vs_effect_p": r(x["PFKP_share_vs_effect_all_lines"]["p"], 2),
        "pfkp_ci_low_p_high_share": r(x["PFKP_ci_low_p_high_share"], 3),
        "pfkp_ci_low_p_low_share": r(x["PFKP_ci_low_p_low_share"], 3),
    },
    "depmap": {
        "n_lines": dm["n_lines"], "n_low": dm["n_low"], "n_rest": dm["n_rest"], "low_pct": pct(dm["low_quantile"]),
        "n_ci_proteins": dm["n_ci_proteins"], "control_p": float(f"{dm['control_ci_less_essential_p']:.2g}"),
        "pfkp_p": float(f"{dm['PFKP']['p_more_essential_in_low']:.2g}"),
        "pfkl_p": r(dm["PFKL"]["p_more_essential_in_low"], 2),
        "pfkm_p": r(dm["PFKM"]["p_more_essential_in_low"], 2),
        "pfkp_median_low": r(dm["PFKP"]["raw_median_low"], 3), "pfkp_median_rest": r(dm["PFKP"]["raw_median_rest"], 3),
        "pfkp_rank": dm["PFKP"]["rank_among_genes"], "n_genes": dm["n_genes_baserate"],
        "baserate_pct": pct(dm["baserate_p_more_essential_lt_0.05"], 1),
        "pfkp_p_cut10": float(f"{dm['PFKP']['p_more_essential_cut10']:.2g}"),
        "pfkp_p_cut25": float(f"{dm['PFKP']['p_more_essential_cut25']:.2g}"),
        "pfkp_spearman_rho": r(dm["PFKP"]["spearman_rho_ci_score"], 3),
        "pfkp_spearman_p": r(dm["PFKP"]["spearman_p_ci_score"], 3),
        "alt_rankcentred_pfkp_p": float(f"{dm['alt_residualisations']['rankcentred_no_pooling']['PFKP']:.2g}"),
        "alt_meancentred_pfkp_p": float(f"{dm['alt_residualisations']['meancentred_raw_effects']['PFKP']:.2g}"),
        "alt_unadjusted_pfkp_p": float(f"{dm['alt_residualisations']['unadjusted']['PFKP']:.2g}"),
        "alt_rankcentred_pfkl_p": r(dm["alt_residualisations"]["rankcentred_no_pooling"]["PFKL"], 2),
        "alt_rankcentred_pfkm_p": r(dm["alt_residualisations"]["rankcentred_no_pooling"]["PFKM"], 2),
    },
}
with open(HERE / "numbers.json") as fh:
    allnum = json.load(fh)
if "hap1" not in allnum:
    raise RuntimeError("numbers.json lacks the values of 04_numbers.py; run it first")
allnum["pfk"] = num
with open(HERE / "numbers.json", "w") as fh:
    json.dump(allnum, fh, indent=1, sort_keys=True)
    fh.write("\n")
print(json.dumps(num, indent=1, sort_keys=True))
