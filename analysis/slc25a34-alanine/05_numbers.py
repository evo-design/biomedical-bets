"""Step 05: collect every number shown on the page into numbers.json (raw values and display roundings)."""
import json
import math
from pathlib import Path

import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def sci(p, d=1):
    """P value rounded to d decimals of the mantissa, e.g. 4.58e-12 -> 4.6e-12."""
    return float(f"{p:.{d}e}")


def r(x, d):
    return round(float(x), d)


def pval(p):
    """P values as shown on the page: two significant digits below 0.1 (scientific below 0.001), else two decimals."""
    p = float(p)
    if p < 0.001:
        return sci(p)
    return float(f"{p:.2g}") if p < 0.1 else round(p, 2)


N = {}
# ------------------------------------------------------------------ gene burden, 249 NMR measures
B = pd.read_csv(RES / "burden_slc25a34.tsv", sep="\t")
T = pd.read_csv(RES / "burden_by_trait.tsv", sep="\t").set_index("trait")
ala = B[B.trait == "Alanine levels"].set_index("mask")
m4 = ala.loc["M4b.0.005"]
m1 = ala.loc["M1.0.005"]
dz = (m4.beta - m1.beta) / math.sqrt(m4.se ** 2 + m1.se ** 2)
other = ala.loc[["M3a.0.005", "M3b.0.005", "M4a.0.005"], "z"]
sig = T[T.best_mlog10p >= 6]
nxt = T[T.index != "Alanine levels"].sort_values("best_mlog10p", ascending=False).iloc[0]
N["burden"] = {
    "n_people": int(pd.to_numeric(ala.loc["M4b.0.005", "n"])), "n_measures": int(len(T)), "n_sig_1e6": int(len(sig)), "sig_measures": sorted(sig.index),
    "n_sig_1e3": int((T.best_mlog10p >= 3).sum()),
    "ala_beta": r(m4.beta, 3), "ala_se": r(m4.se, 3), "ala_z": r(m4.z, 2), "ala_p": sci(10 ** -m4.mlog10p),
    "ala_beta_raw": float(m4.beta), "ala_se_raw": float(m4.se), "ala_mlog10p": float(m4.mlog10p),
    "ala_acat_p": sci(10 ** -ala.loc["ACAT", "mlog10p"]),
    "other_missense_z_min": r(other.min(), 2), "other_missense_z_max": r(other.max(), 2),
    "lof_beta": r(m1.beta, 3), "lof_se": r(m1.se, 3), "lof_p": r(10 ** -m1.mlog10p, 2),
    "diff_z": r(dz, 2), "diff_p": r(2 * stats.norm.sf(abs(dz)), 3),
    "carriers_missense_mask": int(round(1 / m4.se ** 2, -2)), "carriers_lof_mask": int(round(1 / m1.se ** 2, -1)),
    "next_trait": nxt.name, "next_z": r(nxt.best_z, 2), "next_p": sci(10 ** -nxt.best_mlog10p),
    "z_m4b": {t.replace(" levels", "").lower(): r(T.loc[t, "z_M4b.0.005"], 2) for t in
              ["Pyruvate levels", "Lactate levels", "Glutamine levels", "Glycine levels", "Citrate levels",
               "Glucose levels", "3-Hydroxybutyrate levels"]},
    "p_m4b_pyruvate": r(10 ** -T.loc["Pyruvate levels", "mlog10p_M4b.0.005"], 4),
    "p_m4b_glutamine": r(10 ** -T.loc["Glutamine levels", "mlog10p_M4b.0.005"], 4),
    "z_p1e6": r(stats.norm.isf(0.5e-6), 2),
}

# ------------------------------------------------------------------ single variants
V = json.load(open(RES / "variants_summary.json"))
C = pd.read_csv(RES / "exwas_classes.tsv", sep="\t").set_index("class")
ex = V["ukb_exwas_r233w"]
N["exwas"] = {
    "r233w_beta": r(ex["beta"], 3), "r233w_se": r(ex["se"], 3), "r233w_p": sci(ex["p"]),
    "r233w_freq_pct": r(100 * ex["eaf"], 2), "r233w_carriers": int(round(2 * ex["eaf"] * ex["n"], -2)),
    "n_rare_variants": V["n_rare_variants"],
    "classes": {k: {"n": int(C.loc[k, "n_var"]), "beta": r(C.loc[k, "beta"], 3), "se": r(C.loc[k, "se"], 3),
                    "z": r(C.loc[k, "z"], 2), "p": (sci(C.loc[k, "p"]) if C.loc[k, "p"] < 1e-3 else r(C.loc[k, "p"], 2))}
                for k in C.index},
    "sift": ex["sift"], "polyphen": ex["polyphen"],
}
M = pd.read_csv(RES / "r233w_metabolites.tsv", sep="\t").set_index("trait")
meta_r = V["region_meta"]
N["meta"] = {
    "r233w_beta": r(meta_r["r233w"]["beta"], 3), "r233w_se": r(meta_r["r233w"]["se"], 3),
    "r233w_p": sci(meta_r["r233w"]["p"]), "r233w_eaf_pct": r(100 * meta_r["r233w"]["eaf"], 2),
    "r233w_rank": meta_r["r233w_rank"], "n_variants_region": meta_r["n_variants"],
    "common_beta": r(meta_r["common"]["beta"], 4), "common_p": sci(meta_r["common"]["p"]),
    "traits": {t: {"beta": r(M.loc[t, "meta_beta"], 3), "p": pval(M.loc[t, "meta_p"]),
                   "z": r(M.loc[t, "meta_z"], 2)} for t in M.index},
}
N["metsim"] = {
    "traits": {t: {"beta": r(M.loc[t, "metsim_beta"], 3), "p": float(M.loc[t, "metsim_p"]),
                   "n": int(M.loc[t, "metsim_n"])} for t in M.index if not pd.isna(M.loc[t, "metsim_beta"])},
    "n_measures": V["metsim_n_measures"], "alanine_rank": V["metsim_alanine_rank"],
    "top_name": V["metsim_top"][0]["phenostring"], "top_beta": V["metsim_top"][0]["beta"],
    "top_p": sci(V["metsim_top"][0]["pval"]),
    "akg": V["metsim_alpha-ketoglutarate"], "aspartate": V["metsim_aspartate"], "malate": V["metsim_malate"],
}
ug = V["region_ukb_gwas"]
N["ukb_gwas"] = {"lead": ug["lead_vid"], "common_beta": r(ug["common"]["beta"], 4), "common_p": sci(ug["common"]["p"]),
                 "common_eaf_pct": r(100 * ug["common"]["eaf"], 1), "n_variants_region": ug["n_variants"]}
N["r2_max_ukb"] = r(V["r2_max_ukb"], 3)
N["r2_max_meta"] = r(V["r2_max_meta"], 2)


def rare_share(rare, common):
    """Largest share of the common allele's effect that the rare allele could produce if every copy of the rare allele
    sat on a haplotype carrying the common allele (D' = 1): induced beta = beta_rare * f_rare / f_common."""
    return rare["beta"] * rare["eaf"] / common["eaf"] / common["beta"]


N["rare_share_of_common"] = {"ukb_pct": r(100 * rare_share(V["ukb_exwas_r233w"], ug["common"]), 0),
                             "meta_pct": r(100 * rare_share(V["region_meta"]["r233w"], V["region_meta"]["common"]), 0),
                             "r233w_meta_eaf_pct": r(100 * V["region_meta"]["r233w"]["eaf"], 1),
                             "meta_over_ukb_eaf": r(V["region_meta"]["r233w"]["eaf"] / V["ukb_exwas_r233w"]["eaf"], 0)}
g = V["gnomad"]
N["gnomad"] = {"fin_pct": r(100 * g["fin"], 2), "nfe_pct": r(100 * g["nfe"], 2), "all_pct": r(100 * g["all"], 2),
               "fin_over_nfe": r(g["fin_over_nfe"], 0)}

FG = pd.read_csv(RES / "finngen.tsv", sep="\t").set_index("endpoint")
N["finngen"] = {
    "n_endpoints": V["finngen_n_endpoints"],
    "endpoints": {e: {"OR": r(FG.loc[e, "OR"], 3), "lo": r(FG.loc[e, "OR_lo"], 3), "hi": r(FG.loc[e, "OR_hi"], 3),
                      "p": (sci(FG.loc[e, "p"]) if FG.loc[e, "p"] < 1e-3 else r(FG.loc[e, "p"], 4 if FG.loc[e, "p"] < 0.01 else 3)),
                      "cases": int(FG.loc[e, "n_cases"])} for e in FG.index},
    "af_pct": r(100 * FG.loc["T2D", "af"], 2),
    "bonferroni_12": r(0.05 / V["finngen_n_endpoints"], 4),
    "common_t2d_OR": r(math.exp(V["finngen_t2d_rs3817269"]["beta"]), 3),
    "common_t2d_p": r(V["finngen_t2d_rs3817269"]["p"], 3),
}
pu = V["panukb_t2d"]
N["panukb_t2d"] = {"logor": r(pu["beta"], 3), "se": r(pu["se"], 3), "OR": r(math.exp(pu["beta"]), 2),
                   "lo": r(math.exp(pu["beta"] - 1.96 * pu["se"]), 2), "hi": r(math.exp(pu["beta"] + 1.96 * pu["se"]), 2),
                   "p": r(pu["p"], 2), "freq_pct": r(100 * pu["af_controls"], 2)}

# ------------------------------------------------------------------ structure
S = json.load(open(RES / "structure.json"))
N["structure"] = {
    "family_n": S["family"]["n"], "family_arg": S["family"]["n_arg"], "family_rank": S["family"]["identity_rank"],
    "n_positions": S["family"]["n_positions"], "family_counts": S["family"]["counts"],
    "orth_n": S["orthologs"]["n"], "orth_arg": S["orthologs"]["n_arg"], "orth_non_arg": S["orthologs"]["non_arg"],
    "aac1_pos": S["aligned"]["SLC25A4"][0], "ucp1_pos": S["aligned"]["UCP1"][0], "slc25a35_pos": S["aligned"]["SLC25A35"][0],
    "sasa": r(S["model"]["sasa_r233"], 1), "plddt": r(S["model"]["plddt_r233"], 1),
    "salt_bridge_d1": min(c["dist"] for c in S["model"]["salt_bridge"]),
    "salt_bridge_d2": max(c["dist"] for c in S["model"]["salt_bridge"]),
    "salt_bridge_d2_1": r(max(c["dist"] for c in S["model"]["salt_bridge"]), 1),
    "salt_bridge_res": S["model"]["salt_bridge"][0]["res"],
    "contacts": sorted({c["res"] for c in S["model"]["contacts"]}),
    "am_r233w": r(S["alphamissense"]["r233w"], 2), "am_rank": S["alphamissense"]["r233_rank"],
    "am_mean_r233": r(S["alphamissense"]["r233_mean"], 2),
    "motif": S["motif_slc25a34_226_233"],
}
# ------------------------------------------------------------------ expression
E = json.load(open(RES / "expression.json"))
N["gtex"] = {
    "n_tissues": E["eqtl_slc25a34_n_tissues"], "n_negative": E["eqtl_slc25a34_n_negative"],
    "nes_min": r(E["eqtl_slc25a34_nes_min"], 2), "nes_max": r(E["eqtl_slc25a34_nes_max"], 2),
    "top_tissue": E["eqtl_slc25a34_top_tissue"], "top_nes": r(E["eqtl_slc25a34_top_nes"], 2),
    "top_p": sci(E["eqtl_slc25a34_p_min"], 0),
    "muscle_nes": r(E["dyn_Muscle_Skeletal"]["nes"], 3), "muscle_p": r(E["dyn_Muscle_Skeletal"]["p"], 4),
    "muscle_n": E["dyn_Muscle_Skeletal"]["n"],
    "liver_nes": r(E["dyn_Liver"]["nes"], 3), "liver_p": r(E["dyn_Liver"]["p"], 2), "liver_n": E["dyn_Liver"]["n"],
    "kidney_nes": r(E["dyn_Kidney_Cortex"]["nes"], 2), "kidney_p": r(E["dyn_Kidney_Cortex"]["p"], 2),
    "kidney_n": E["dyn_Kidney_Cortex"]["n"],
    "muscle_sqtl_nes": r(E["sqtl_slc25a34_muscle"]["nes"], 2), "muscle_sqtl_p": sci(E["sqtl_slc25a34_muscle"]["p"]),
    "muscle_sqtl_skip_first": E["sqtl_slc25a34_muscle"]["skipped_residue_first"],
    "muscle_sqtl_skip_last": E["sqtl_slc25a34_muscle"]["skipped_residue_last"],
    "plekhm2_sqtl_tissues": E["sqtl_by_gene"]["PLEKHM2"]["n_tissues"],
    "plekhm2_eqtl_tissues": E["eqtl_other_genes"]["PLEKHM2"]["n"],
    "tpm_muscle": r(E["median_tpm"]["Muscle_Skeletal"], 1), "tpm_liver": r(E["median_tpm"]["Liver"], 1),
    "tpm_kidney": r(E["median_tpm"]["Kidney_Cortex"], 1), "tpm_top": r(E["median_top"]["tpm"], 1),
    "tpm_top_tissue": E["median_top"]["tissue"], "muscle_rank": E["median_muscle_rank"],
}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1))
