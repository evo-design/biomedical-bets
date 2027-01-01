"""Collect every number shown on the page into numbers.json: raw values from the result tables and the rounded or
derived values used in the text."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import HERE, RES  # noqa: E402


def sig(x, n=2):
    """Round to n significant digits (P values written as m x 10^e)."""
    if x == 0 or not math.isfinite(x):
        return x
    return float(f"{x:.{n - 1}e}")


def r(x, d):
    return round(float(x), d)


sets = pd.read_csv(RES / "angpt2_credible_sets.tsv", sep="\t")
mem = pd.read_csv(RES / "ppp1r3b_set_members.tsv", sep="\t")
fl = pd.read_csv(RES / "finngen_lead.tsv", sep="\t").iloc[0]
co = pd.read_csv(RES / "coloc.tsv", sep="\t")
pu = pd.read_csv(RES / "panukbb.tsv", sep="\t").set_index("trait")
al = pd.read_csv(RES / "allelic_series.tsv", sep="\t")
asum = pd.read_csv(RES / "allelic_summary.tsv", sep="\t")
vs = pd.read_csv(RES / "rs4841133_summary.tsv", sep="\t", dtype={"ot_release": str}).iloc[0]
prot = pd.read_csv(RES / "rs4841133_proteins.tsv", sep="\t")

N = {}
# ------------------------------------------------------------------ the ANGPT2 study and its credible sets
lead_set = sets[sets["lead"] == "8_9326154_A_G"].iloc[0]
prox = sets[(~sets["isTransQtl"]) & (sets["lead"] != "8_9326154_A_G")]
N["angpt2_study"] = {
    "n": int(sets["study_n"].iloc[0]), "n_sets": len(sets), "n_trans": int(sets["isTransQtl"].sum()),
    "n_not_trans": int((~sets["isTransQtl"]).sum()), "n_proximal": len(prox),
    "proximal_dist_kb_range": [r(prox["dist_to_tss_mb"].min() * 1000, 0), r(prox["dist_to_tss_mb"].max() * 1000, 0)],
    "ppp1r3b_set": {"beta": lead_set["beta_alt"], "beta_3dp": r(lead_set["beta_alt"], 3), "p": sig(lead_set["p"]),
                    "mlog10p": lead_set["mlog10p"], "n_members": int(lead_set["n_members"]),
                    "dist_mb": lead_set["dist_to_tss_mb"], "dist_mb_2dp": r(lead_set["dist_to_tss_mb"], 2),
                    "dist_mb_1dp": r(lead_set["dist_to_tss_mb"], 1)},
    "members": {m["rsid"]: {"pp": m["posterior_probability"], "pp_2dp": r(m["posterior_probability"], 2),
                            "logBF": m["logBF"]} for _, m in mem.iterrows()},
    "ot_release": vs["ot_release"],
}
# ------------------------------------------------------------------ FinnGen and colocalisation
main = co[(co["fill"] == "logBF 0 outside the set") & (co["p12"] == 1e-5)].iloc[0]
alt = co[(co["fill"] == "logBF 0 outside the set") & (co["p12"] == 5e-6)].iloc[0]
N["finngen"] = {"beta": fl["beta_alt"], "beta_3dp": r(fl["beta_alt"], 3), "se": fl["se"], "p": sig(fl["p"]),
                "or": fl["or_alt"], "or_2dp": r(fl["or_alt"], 2), "pct_lower_odds": r((1 - fl["or_alt"]) * 100, 1),
                "af_G": fl["af_alt"], "af_G_2dp": r(fl["af_alt"], 2),
                "n_cases": int(fl["n_cases"]), "n_controls": int(fl["n_controls"]),
                "window_variants": int(fl["window_variants"]), "region_top_is_lead": fl["region_top"] == "8_9326154_A_G"}
N["coloc"] = {"H4": main["H4"], "H4_3dp": r(main["H4"], 3), "H3": main["H3"], "H3_3dp": r(main["H3"], 3),
              "H4_p12_5e-6": alt["H4"], "H4_p12_5e-6_3dp": r(alt["H4"], 3),
              "H4_min_fill_range_3dp": [r(co["H4"].min(), 3), r(co["H4"].max(), 3)],
              "n_variants": int(main["n_variants"]),
              "priors": {"p1": float(main["p1"]), "p2": float(main["p2"]), "p12": float(main["p12"]),
                         "p12_sensitivity": float(alt["p12"])}}
# ------------------------------------------------------------------ Pan-UK Biobank
t2 = pu.loc["Type 2 diabetes (phecode 250.2)"]
hb = pu.loc["HbA1c (rank-normalised)"]
N["panukbb"] = {"t2d": {"beta": t2["beta_G"], "beta_3dp": r(t2["beta_G"], 3), "se": t2["se"], "p": t2["p"],
                        "p_2sf": sig(t2["p"]), "n_cases": int(t2["n_cases_EUR"]), "n_controls": int(t2["n_controls_EUR"])},
                "hba1c": {"beta": hb["beta_G"], "beta_3dp": r(hb["beta_G"], 3), "se": hb["se"], "p": sig(hb["p"]),
                          "n": int(hb["n_cases_EUR"])},
                "af_G_EUR": t2["af_G_EUR"], "af_G_2dp": r(t2["af_G_EUR"], 2)}
# ------------------------------------------------------------------ allelic series
four = asum[asum["n_sets"] == 4].iloc[0]
five = asum[asum["n_sets"] == 5].iloc[0]
N["allelic"] = {"ivw": four["ivw"], "ivw_3dp": r(four["ivw"], 3), "ivw_2dp": r(four["ivw"], 2),
                "ivw_se": four["ivw_se"], "ivw_se_3dp": r(four["ivw_se"], 3),
                "ivw_p": four["ivw_p"], "ivw_p_2dp": r(four["ivw_p"], 2),
                "q": four["cochran_q"], "q_1dp": r(four["cochran_q"], 1), "q_p": four["cochran_q_p"],
                "q_p_2dp": r(four["cochran_q_p"], 2), "n_sets": int(four["n_sets"]),
                "ppp1r3b_wald": four["ppp1r3b_wald"], "ppp1r3b_wald_2dp": r(four["ppp1r3b_wald"], 2),
                "ppp1r3b_wald_se": four["ppp1r3b_wald_se"], "ppp1r3b_wald_se_2dp": r(four["ppp1r3b_wald_se"], 2),
                "z": four["z_difference"], "z_1dp": r(four["z_difference"], 1), "p_diff": sig(four["p_difference"]),
                "five_sets": {"ivw": five["ivw"], "ivw_2dp": r(five["ivw"], 2), "ivw_p": five["ivw_p"],
                              "ivw_p_2dp": r(five["ivw_p"], 2), "z_1dp": r(five["z_difference"], 1)},
                "p_threshold": 1e-8}
for _, a in al.iterrows():
    N["allelic"][a["rsid"]] = {"pqtl_beta": a["pqtl_beta"], "pqtl_beta_2dp": r(a["pqtl_beta"], 2),
                               "pqtl_beta_ot": a["pqtl_beta_ot"], "pqtl_beta_ot_3dp": r(a["pqtl_beta_ot"], 3),
                               "ot_over_marginal": a["pqtl_beta_ot"] / a["pqtl_beta"],
                               "pqtl_af_nfe": a["pqtl_af_nfe"],
                               "pqtl_beta_3dp": r(a["pqtl_beta"], 3), "pqtl_p": sig(a["pqtl_p"]),
                               "fg_beta": a["fg_beta"], "fg_beta_3dp": r(a["fg_beta"], 3), "fg_se": a["fg_se"],
                               "fg_p": sig(a["fg_p"]), "fg_p_2dp": r(a["fg_p"], 2),
                               "wald": a["wald"], "wald_se": a["wald_se"], "dist_kb": r(a["dist_to_angpt2_tss_mb"] * 1000, 0),
                               "expected_fg_beta": a["expected_fg_beta"], "expected_fg_beta_3dp": r(a["expected_fg_beta"], 3),
                               "expected_fg_beta_2dp": r(a["expected_fg_beta"], 2),
                               "expected_or": math.exp(a["expected_fg_beta"]),
                               "expected_pct_lower_odds": r((1 - math.exp(a["expected_fg_beta"])) * 100, 0),
                               "expected_z": a["expected_fg_beta"] / a["fg_se"],
                               "obs_vs_expected_z": (a["fg_beta"] - a["expected_fg_beta"]) / a["fg_se"],
                               "obs_vs_expected_z_0dp": r((a["fg_beta"] - a["expected_fg_beta"]) / a["fg_se"], 0)}
# how much more the strongest gene-proximal lead moves ANGPT2 than rs4841133 does (ratio of absolute approximate
# marginal pQTL effects)
_pq = al.set_index("rsid")["pqtl_beta"]
N["allelic"]["rs1968586_over_rs4841133_pqtl"] = abs(_pq["rs1968586"]) / abs(_pq["rs4841133"])
N["allelic"]["rs1968586_over_rs4841133_pqtl_1dp"] = r(N["allelic"]["rs1968586_over_rs4841133_pqtl"], 1)
# gene-proximal leads (P <= 1e-8) whose approximate marginal ANGPT2 effect exceeds that of rs4841133
_prox = al[al["role"] == "gene-proximal"]
N["allelic"]["n_proximal_stronger_than_rs4841133"] = int((_prox["pqtl_beta"].abs() > abs(_pq["rs4841133"])).sum())
# ------------------------------------------------------------------ second diabetes peak in the colocalisation window
fr = pd.read_csv(RES / "finngen_region.tsv", sep="\t")
far = fr[(fr["pos"] - 9326154).abs() > 200_000].sort_values("pval").iloc[0]
N["finngen"]["second_peak"] = {"pos": int(far["pos"]), "pos_mb_2dp": r(far["pos"] / 1e6, 2), "p": sig(far["pval"]),
                               "kb_from_lead": r(abs(far["pos"] - 9326154) / 1000, 0),
                               "mb_from_lead_1dp": r(abs(far["pos"] - 9326154) / 1e6, 1)}
# ------------------------------------------------------------------ the shared variant
angpt2_rank = int(prot.reset_index().query("target == 'ANGPT2'")["index"].iloc[0]) + 1
N["shared"] = {"credible_sets": int(vs["credible_sets_total"]), "gwas_sets": int(vs["gwas_sets"]),
               "ukbppp_proteins": int(vs["ukbppp_proteins"]), "ukbppp_other": int(vs["ukbppp_proteins"]) - 1,
               "not_trans": int(vs["ukbppp_proteins_not_trans"]), "other_chrom": int(vs["ukbppp_proteins_other_chrom"]),
               "molqtl_genes": int(vs["molqtl_genes"]), "molqtl_other": int(vs["molqtl_genes_other_than_angpt2"]),
               "angpt2_rank_by_p": angpt2_rank,
               "dist_angpt2_mb": vs["dist_to_angpt2_tss_mb"], "dist_angpt2_mb_2dp": r(vs["dist_to_angpt2_tss_mb"], 2),
               "dist_angpt2_mb_1dp": r(vs["dist_to_angpt2_tss_mb"], 1),
               "dist_ppp1r3b_kb": vs["dist_to_ppp1r3b_tss_kb"], "dist_ppp1r3b_kb_0dp": r(vs["dist_to_ppp1r3b_tss_kb"], 0),
               "r2_rs4841132": vs["r2_rs4841132_EUR"], "r2_rs4841132_3dp": r(vs["r2_rs4841132_EUR"], 3),
               "r2_rs4841132_2dp": r(vs["r2_rs4841132_EUR"], 2),
               "dprime_rs4841132": vs["dprime_rs4841132_EUR"]}
# The cis and trans windows (UKB-PPP 1 Mb, Open Targets 5 Mb) are cited conventions, listed in cited_numbers.tsv.
vsets = pd.read_csv(RES / "rs4841133_sets.tsv", sep="\t")
expr = vsets[vsets["studyType"].isin(["eqtl", "sqtl"])]
N["shared"]["expression_genes"] = int(expr["target"].nunique())
N["shared"]["expression_genes_all_liver"] = bool(expr["study"].str.contains("_liver_").all())
N["shared"]["gwas_sets_gcst"] = int(vs["gwas_sets_gcst"])
N["shared"]["gwas_sets_finngen"] = int(vs["gwas_sets_finngen"])
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, default=lambda o: o.item())
print(open(HERE / "numbers.json").read()[:6000])
