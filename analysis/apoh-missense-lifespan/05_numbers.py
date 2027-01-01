"""Step 5: collect every number shown on the page into numbers.json (raw values and the rounded or derived values
used in the text)."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import HERE, RES  # noqa: E402


def sig(x, n=2):
    """Round to n significant digits."""
    x = float(x)
    if x == 0 or not math.isfinite(x):
        return x
    return float(f"{x:.{n - 1}e}")


def r(x, d):
    return round(float(x), d)


life = pd.read_csv(RES / "lifespan_signals.tsv", sep="\t").set_index("rank")
summ = pd.read_csv(RES / "lifespan_summary.tsv", sep="\t").iloc[0]
lv = pd.read_csv(RES / "lead_vs_signal2.tsv", sep="\t").set_index("outcome")
plat = pd.read_csv(RES / "platforms.tsv", sep="\t").iloc[0]
cs = pd.read_csv(RES / "coloc_summary.tsv", sep="\t")
sets = pd.read_csv(RES / "ot_sets.tsv", sep="\t")
mem = pd.read_csv(RES / "members_vep.tsv", sep="\t")
annot = json.load(open(RES / "locus_annotation.json"))   # written by 03_harmonize.py

N = {}
# ------------------------------------------------------------------ the APOH pQTL signals
ol = sets[sets["studyId"].str.startswith("UKB_PPP")]
lead_m = mem[(mem["rank"] == 1) & mem["is_lead"]].iloc[0]
s2_m = mem[(mem["rank"] == 2) & mem["is_lead"]].iloc[0]
s3_mis = mem[(mem["rank"] == 3) & (mem["most_severe"] == "missense_variant")].iloc[0]
N["pqtl"] = {
    "n_olink": int(ol["nSamples"].iloc[0]), "n_signals": len(ol),
    "lead": {"beta": lead_m["reportedBeta"], "beta_2dp": r(lead_m["reportedBeta"], 2), "se": lead_m["reportedStandardError"],
             "eaf": lead_m["effectAlleleFrequency"], "eaf_pct_1dp": r(100 * lead_m["effectAlleleFrequency"], 1),
             "pip": lead_m["posteriorProbability"], "pip_3dp": r(lead_m["posteriorProbability"], 3),
             "aa": lead_m["aa"], "protein_pos": int(lead_m["protein_pos"])},
    "s2": {"beta": s2_m["reportedBeta"], "beta_2dp": r(s2_m["reportedBeta"], 2), "eaf": s2_m["effectAlleleFrequency"],
           "eaf_pct_1dp": r(100 * s2_m["effectAlleleFrequency"], 1), "pip_2dp": r(s2_m["posteriorProbability"], 2),
           "consequence": s2_m["most_severe"],
           "ratio_to_lead": s2_m["reportedBeta"] / lead_m["reportedBeta"],
           "ratio_to_lead_2dp": r(s2_m["reportedBeta"] / lead_m["reportedBeta"], 2)},
    "s3_missense": {"variant": s3_mis["variantId"], "aa": s3_mis["aa"], "protein_pos": int(s3_mis["protein_pos"]),
                    "pip": s3_mis["posteriorProbability"], "pip_2dp": r(s3_mis["posteriorProbability"], 2),
                    "beta_2dp": r(s3_mis["reportedBeta"], 2)},
    "n_members": len(mem), "n_coding_members": int(mem["coding"].sum()),
}
# ------------------------------------------------------------------ parental lifespan
L = {}
for rank, x in life.iterrows():
    L[f"s{rank}"] = {"variant": x["variantId"], "proxy": bool(x["proxy"]), "b_exp": x["b_exp"], "b_exp_2dp": r(x["b_exp"], 2),
                     "wald": x["wald"], "wald_3dp": r(x["wald"], 3), "wald_4dp": r(x["wald"], 4), "se": x["wald_se"],
                     "se_4dp": r(x["wald_se"], 4), "p": x["wald_p"], "p_2sf": sig(x["wald_p"]),
                     "p_2dp": r(x["wald_p"], 2), "p_3dp": r(x["wald_p"], 3),
                     "ci95": [r(x["wald"] - 1.959964 * x["wald_se"], 3), r(x["wald"] + 1.959964 * x["wald_se"], 3)],
                     "deelen_wald": x["deelen_wald"], "deelen_wald_4dp": r(x["deelen_wald"], 4),
                     "deelen_se_3dp": r(x["deelen_wald_se"], 3), "deelen_p_2dp": r(x["deelen_wald_p"], 2)}
lead = life.loc[1]
L["lead_per_allele"] = {"beta": summ["lead_per_allele_beta"], "beta_3dp": r(summ["lead_per_allele_beta"], 3),
                        "se": summ["lead_per_allele_se"],
                        "hr": math.exp(-summ["lead_per_allele_beta"]), "hr_2dp": r(math.exp(-summ["lead_per_allele_beta"]), 2),
                        "hr_pct_0dp": r(100 * (math.exp(-summ["lead_per_allele_beta"]) - 1), 0)}
L["s2_test"] = {"expected_beta": summ["s2_expected_beta_per_allele"], "expected_beta_3dp": r(summ["s2_expected_beta_per_allele"], 3),
                "observed_beta": summ["s2_observed_beta_per_allele"], "observed_beta_4dp": r(summ["s2_observed_beta_per_allele"], 4),
                "se": summ["s2_se_per_allele"], "se_4dp": r(summ["s2_se_per_allele"], 4),
                "expected_z": summ["s2_expected_z"], "expected_z_1dp": r(summ["s2_expected_z"], 1),
                "power": summ["s2_power"], "power_2dp": r(summ["s2_power"], 2),
                "z_vs_lead": summ["z_lead_vs_s2"], "z_vs_lead_2dp": r(summ["z_lead_vs_s2"], 2),
                "p_vs_lead": summ["p_lead_vs_s2"], "p_vs_lead_3dp": r(summ["p_lead_vs_s2"], 3)}
L["s3_test"] = {"z_vs_lead": summ["z_lead_vs_s3"], "z_vs_lead_2dp": r(summ["z_lead_vs_s3"], 2),
                "p_vs_lead": summ["p_lead_vs_s3"], "p_vs_lead_4dp": r(summ["p_lead_vs_s3"], 4)}
L["ivw_other"] = {"n": int(summ["n_other"]), "est": summ["ivw_other"], "est_4dp": r(summ["ivw_other"], 4),
                  "est_3dp": r(summ["ivw_other"], 3), "se": summ["ivw_other_se"], "se_4dp": r(summ["ivw_other_se"], 4),
                  "p": summ["ivw_other_p"], "p_2dp": r(summ["ivw_other_p"], 2),
                  "ci95": [r(summ["ivw_other"] - 1.959964 * summ["ivw_other_se"], 3),
                           r(summ["ivw_other"] + 1.959964 * summ["ivw_other_se"], 3)]}
L["q"] = {"q": summ["q_all"], "q_1dp": r(summ["q_all"], 1), "df": int(summ["q_df"]), "p": summ["q_p"], "p_3dp": r(summ["q_p"], 3),
          "n_signals": int(summ["n_signals"])}
L["q_other"] = {"q": summ["q_other"], "q_1dp": r(summ["q_other"], 1), "df": int(summ["q_other_df"]),
                "p": summ["q_other_p"], "p_2dp": r(summ["q_other_p"], 2)}
L["s2_test"].update({"expected_z_lead_lo95": summ["s2_expected_z_lead_lo95"],
                     "power_lead_lo95": summ["s2_power_lead_lo95"],
                     "power_lead_lo95_pct_0dp": r(100 * summ["s2_power_lead_lo95"], 0)})
N["lifespan"] = L
# ------------------------------------------------------------------ lead against signal 2, other traits
T = {}
for o, x in lv.iterrows():
    T[o] = {"lead": x["lead_wald"], "lead_3dp": r(x["lead_wald"], 3), "lead_p": x["lead_p"], "lead_p_2sf": sig(x["lead_p"]),
            "s2": x["s2_wald"], "s2_3dp": r(x["s2_wald"], 3), "s2_4dp": r(x["s2_wald"], 4), "s2_p": x["s2_p"],
            "s2_p_2sf": sig(x["s2_p"]), "s2_p_2dp": r(x["s2_p"], 2), "s2_variant": x["s2_variant"],
            "z": x["z_diff"], "z_1dp": r(x["z_diff"], 1), "p_diff": x["p_diff"], "p_diff_2sf": sig(x["p_diff"])}
N["traits"] = T
# nominal lipid and statin associations of the weaker signals (signal 6 and signal 3)
wald = pd.read_csv(RES / "wald.tsv", sep="\t")
N["weak_signals"] = {f"s{rank}_{o}": {"wald": x["wald"], "wald_3dp": r(x["wald"], 3), "p": x["wald_p"],
                                      "p_2sf": sig(x["wald_p"])}
                     for (rank, o) in ((6, "PU_30790"), (6, "PU_30640"), (3, "FG_RX_STATIN"))
                     for _, x in wald[(wald["rank"] == rank) & (wald["outcome"] == o)].iterrows()}
N["finngen_counts"] = {ep: {"cases": annot["finngen_counts"][ep]["num_cases"],
                             "controls": annot["finngen_counts"][ep]["num_controls"]}
                       for ep in ("RX_STATIN", "I9_AF")}
# ------------------------------------------------------------------ platforms
N["platforms"] = {"olink_beta_2dp": r(plat["olink_beta"], 2), "olink_se_3dp": r(plat["olink_se"], 3),
                  "olink_n": int(plat["olink_n"]),
                  "soma_beta": plat["soma_beta"], "soma_beta_2dp": r(plat["soma_beta"], 2), "soma_se_3dp": r(plat["soma_se"], 3),
                  "soma_n": int(plat["soma_n"]), "soma_mlog10p": plat["soma_mlog10p"],
                  "coloc_h4": plat["coloc_h4"], "coloc_h4_4dp": r(plat["coloc_h4"], 4), "coloc_sign": plat["coloc_sign"]}
# ------------------------------------------------------------------ colocalisation
C = {}
for rank in (1, 2):
    g = cs[cs["rank"] == rank].set_index("trait")
    C[f"s{rank}"] = {t: {"n_rows": int(x["n_rows"]), "n_h4_08": int(x["n_h4_08"]),
                         "n_studies_h4_08": int(x["n_studies_h4_08"]),
                         "max_h4": None if pd.isna(x["max_h4"]) else float(x["max_h4"]),
                         "max_h4_3dp": None if pd.isna(x["max_h4"]) else r(x["max_h4"], 3),
                         "max_h4_2dp": None if pd.isna(x["max_h4"]) else r(x["max_h4"], 2),
                         "sign": None if pd.isna(x["sign_at_max"]) else float(x["sign_at_max"])}
                     for t, x in g.iterrows()}
lip = cs[(cs["rank"] == 1) & cs["trait"].isin(["LDL cholesterol", "Apolipoprotein B", "Total cholesterol",
                                                "Lipoprotein(a)"])]
C["s1_lipid_min_h4"] = float(lip["max_h4"].min())
C["s1_lipid_min_h4_floor3"] = math.floor(lip["max_h4"].min() * 1000) / 1000
N["coloc"] = C



def clean(x):
    """Plain Python types for JSON; NaN becomes null."""
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if hasattr(x, "item"):
        x = x.item()
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


out = HERE / "numbers.json"
out.write_text(json.dumps(clean(N), indent=1, sort_keys=True, allow_nan=False) + "\n")
print(f"wrote {out}")
