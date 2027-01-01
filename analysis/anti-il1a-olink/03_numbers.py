"""Step 3: collect every number shown on the page into numbers.json (from results/ only)."""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HERE, RES, dump  # noqa: E402

A = json.load(open(RES / "assoc_summary.json"))
L = json.load(open(RES / "ld_summary.json"))
spec = pd.read_csv(RES / "antibody_specificity.tsv", sep="\t").set_index("trait")
plat = pd.read_csv(RES / "platform_tests.tsv", sep="\t").set_index("dataset")
fam = pd.read_csv(RES / "il1_family_ukb.tsv", sep="\t")
kr = pd.read_csv(RES / "krishna_rows.tsv", sep="\t").set_index("table")
fits = pd.read_csv(RES / "haplotype_fits.tsv", sep="\t")

N = {}
# 1000 Genomes reference
p = L["eur"]["freq_DRB1_1302"]
N["kg"] = {"n_eur": L["eur"]["n_samples"], "n_afr": L["afr"]["n_samples"], "n_eur_typed": L["eur_typed"]["n_samples"],
           "n_eur_snps": L["eur"]["n_snps"], "freq_1302_eur": p, "freq_1302_afr": L["afr"]["freq_DRB1_1302"],
           "carrier_freq_1302_eur": 1 - (1 - p) ** 2, "freq_0604_eur": L["eur"]["freq_DQB1_0604"],
           "r_1302_0604_all": L["eur"]["r_DRB1_1302_DQB1_0604"], "r_1302_0604_typed": L["eur_typed"]["r_DRB1_1302_DQB1_0604"],
           "n_eur_tags": A["n_eur_tags"], "n_afr_tags": A["n_afr_tags"], "afr_max_r2": A["afr_max_r2"],
           "n_1302_carriers_eur": L["eur"]["n_DRB1_1302_carriers"]}
# antibody (DBDS)
others = spec.drop(index="IL1a")
# n: the per-SNP sample size at the tag in the anti-IL-1 alpha file (the paper's whole-cohort N is 7,769)
N["antibody"] = {"z_tag": spec.loc["IL1a", "z_tag"], "p_tag": spec.loc["IL1a", "p_tag"], "n": int(spec.loc["IL1a", "N_tag"]),
                 "zbar_tags": spec.loc["IL1a", "zbar_tags"], "n_tags": int(spec.loc["IL1a", "n_tags"]),
                 "others_min": others["z_tag"].min(), "others_max": others["z_tag"].max(),
                 "others_max_abs": others["z_tag"].abs().max(), "n_other_traits": len(others),
                 "z_tag_by_trait": spec["z_tag"].to_dict(), "lead_p": A["dbds_il1a_lead"]["p"],
                 "lead_r_1302": A["dbds_il1a_lead"]["r_1302"], "lead_z": A["dbds_il1a_lead"]["z_abs"],
                 "tag_pos38": A["tag"]["pos38"], "tag_pos37": A["tag"]["pos37"], "tag_r2": A["tag"]["r2_1302"],
                 "n_dbds_min": int(spec["N"].min()), "n_dbds_max": int(spec["N"].max())}
# Krishna et al. tables
N["krishna"] = {
    "st1_beta": kr.loc["discovery (ST1)", "beta_std"], "st1_mlog10p": kr.loc["discovery (ST1)", "minus_log10P"],
    "st1_n": int(kr.loc["discovery (ST1)", "N"]),
    "st11_beta": kr.loc["combined (ST11)", "beta_std"], "st11_mlog10p": kr.loc["combined (ST11)", "minus_log10P"],
    "st11_n": int(kr.loc["combined (ST11)", "N"]), "st11_var_explained": kr.loc["combined (ST11)", "var_explained"],
    "st6_beta": kr.loc["European replication (ST6)", "beta_std"], "st6_mlog10p": kr.loc["European replication (ST6)", "minus_log10P"],
    "st6_n": int(kr.loc["European replication (ST6)", "N"]),
    "st8_beta": kr.loc["Central/South Asian (ST8)", "beta_std"],
    "st8_p": 10 ** -kr.loc["Central/South Asian (ST8)", "minus_log10P"], "st8_n": int(kr.loc["Central/South Asian (ST8)", "N"]),
    "st2_beta": kr.loc["conditional (ST2)", "beta_std"], "st2_mlog10p": kr.loc["conditional (ST2)", "minus_log10P"],
    "beta_sd_per_allele": A["beta_sd_per_allele"], "n_il1family_led_by_1302": A["krishna_ST11_n_led_by_1302"],
    "st5_top_position_mlog10p": A["krishna_ST5_IL1A_positions"][0]["minus_log10P"]}
# platform contrast
N["platform"] = {d: {"zbar": r["zbar"], "z_expected": r["z_expected"], "n_tags": int(r["n_tags"]), "N": int(r["N"]),
                     "N_catalog": int(r["N_catalog"]),
                     "cis_min_p": r["cis_min_p"]} for d, r in plat.iterrows()}
N["somascan_combined_eur"] = {k: A["somascan_combined_eur"][k] for k in ("z", "z_expected")}
N["somascan_combined_all5"] = {k: A["somascan_combined_all5"][k] for k in ("z", "z_expected")}
soma = plat[plat["platform"] == "SomaScan"]
N["somascan_range"] = {"zbar_min": soma["zbar"].min(), "zbar_max": soma["zbar"].max(), "n_cohorts": len(soma),
                       "n_total": int(soma["N"].sum()), "cis_min_p_min": soma["cis_min_p"].min(),
                       "cis_min_p_max": soma["cis_min_p"].max()}
N["olink_cis_min_p"] = {"ukb": plat.loc["LOYA_IL1A", "cis_min_p"], "scallop": plat.loc["SCALLOP_IL1A", "cis_min_p"],
                        "uganda": plat.loc["SOREMEKUN_IL1A", "cis_min_p"]}
# IL-1 family specificity
u = fam[fam["cohort"] == "UK Biobank"].set_index("protein")
s = fam[fam["cohort"] == "SCALLOP"].set_index("protein")
N["family"] = {"ukb_il1a": u.loc["IL1A", "zbar"], "ukb_n_other": int(len(u) - 1),
               "ukb_other_max_abs": u.drop(index="IL1A")["zbar"].abs().max(),
               "ukb_other_min": u.drop(index="IL1A")["zbar"].min(), "ukb_other_max": u.drop(index="IL1A")["zbar"].max(),
               "scallop_min": s["zbar"].min(), "scallop_max": s["zbar"].max(), "zbar_ukb": u["zbar"].to_dict(), "zbar_scallop": s["zbar"].to_dict()}
# cross-allele and mirror
N["cross_allele"] = A["cross_allele"]
N["mirror_scallop"] = A["mirror_scallop"]
N["mirror_ukb"] = A["mirror_ukb"]
oth = pd.Series(A["mirror_scallop_other_antibodies"])
N["mirror_controls"] = {"min_abs": oth.abs().min(), "max_abs": oth.abs().max(), "n": len(oth)}
# haplotype fits
f = fits.set_index(["trait", "marker"])
N["fits"] = {"ab_0604": f.loc[("DBDS_IL1a", "DQB1*06:04"), "R2"], "ab_1302": f.loc[("DBDS_IL1a", "DRB1*13:02"), "R2"],
             "scallop_1302": f.loc[("SCALLOP_IL1A", "DRB1*13:02"), "R2"], "scallop_0604": f.loc[("SCALLOP_IL1A", "DQB1*06:04"), "R2"],
             "ukb_1302": f.loc[("LOYA_IL1A", "DRB1*13:02"), "R2"], "ukb_0604": f.loc[("LOYA_IL1A", "DQB1*06:04"), "R2"],
             "ukb_dq5": f.loc[("LOYA_IL1A", "DQB1*05(1f)"), "R2"],
             "ab_dq5": f.loc[("DBDS_IL1a", "DQB1*05(1f)"), "R2"], "n_snps_ab": int(f.loc[("DBDS_IL1a", "DRB1*13:02"), "n_snps"]),
             "ab_dq4": f.loc[("DBDS_IL1a", "DQB1*04(1f)"), "R2"], "ukb_dq4": f.loc[("LOYA_IL1A", "DQB1*04(1f)"), "R2"],
             "ab_aa71AD": f.loc[("DBDS_IL1a", "DQB1_aa71_AD"), "R2"], "ukb_aa71AD": f.loc[("LOYA_IL1A", "DQB1_aa71_AD"), "R2"],
             "scallop_aa71AD": f.loc[("SCALLOP_IL1A", "DQB1_aa71_AD"), "R2"],
             "lambda_ab_aa71AD": f.loc[("DBDS_IL1a", "DQB1_aa71_AD"), "lambda"],
             "lambda_ukb_aa71AD": f.loc[("LOYA_IL1A", "DQB1_aa71_AD"), "lambda"]}


def rnd(x):
    if isinstance(x, dict):
        return {str(k): rnd(v) for k, v in x.items()}
    if isinstance(x, list):
        return [rnd(v) for v in x]
    if isinstance(x, float):
        return float(f"{x:.6g}")
    return x


dump(rnd(N), HERE / "numbers.json")
print("numbers.json written")
