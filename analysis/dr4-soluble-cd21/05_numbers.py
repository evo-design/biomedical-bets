"""Collect every number shown on the page into numbers.json (rounding is done here, from results/)."""
import json
import math
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def r(x, d):
    return round(float(x), d)


def sci(p):
    """P value rounded to three significant figures (shown on the page as, e.g., 8.1 x 10^-18)."""
    return float(f"{p:.3g}")


k = pd.read_csv(RES / "krishna_cr2.tsv", sep="\t", dtype={"conditioned_on": str}).fillna({"conditioned_on": ""})
led = pd.read_csv(RES / "krishna_dr4_led.tsv", sep="\t", dtype={"conditioned_on": str}).fillna({"conditioned_on": ""})
xs = pd.read_csv(RES / "xplat_summary.tsv", sep="\t").set_index("cohort")
fen = pd.read_csv(RES / "fenland_catalog_row.tsv", sep="\t").iloc[0]
carriers = json.load(open(RES / "drb1_marker_carriers.json"))
freq = json.load(open(RES / "dr4_freq.json"))
p = freq["dr4_freq"]


def krow(table, allele=None, cond=""):
    d = k[(k["table"] == table) & (k["conditioned_on"] == cond)]
    if allele:
        d = d[d["allele"] == allele]
    if len(d) != 1:
        raise RuntimeError(f"{table} {allele} {cond}: {len(d)} rows")
    return d.iloc[0]


def olink(row):
    """One Olink row of Krishna et al. 2024. The tabulated beta is a standardized coefficient (protein values were
    rank-normalized and scaled to SD 1, and var_explained equals beta squared in every row), so it is reported as is;
    no percent change per allele can be derived from it. SD per allele is computed below from z, N, and frequency."""
    z = row["beta"] / row["SE"]
    return {"allele": row["allele"], "beta": r(row["beta"], 4), "beta3": r(row["beta"], 3), "beta2": r(row["beta"], 2),
            "ci_low": r(row["beta_CI_low"], 3), "ci_high": r(row["beta_CI_high"], 3), "se": r(row["SE"], 5),
            "mlog10p": r(row["minus_log10P"], 1), "var_explained_pct": r(100 * row["var_explained"], 2),
            "var_explained_pct1": r(100 * row["var_explained"], 1), "z": r(z, 2), "n": int(row["N"]),
            "p": sci(10 ** -row["minus_log10P"])}


N = {}
N["olink"] = {
    "discovery_pos33": olink(krow("ST1")),
    "combined_pos_minus24": olink(krow("ST11")),
    "eur_replication": olink(krow("ST6")),
    "classical_drb1_04": olink(krow("ST19", "HLA_DRB1_04")),
    "second_drb1_15": olink(krow("ST19", "HLA_DRB1_15", "HLA_DRB1_04")),
    "without_hla_disease": olink(krow("ST4")),
    "class1_adjusted": olink(krow("ST13")),
}
d = N["olink"]["discovery_pos33"]
z = krow("ST1")["beta"] / krow("ST1")["SE"]
se_sd = 1 / math.sqrt(2 * p * (1 - p) * d["n"])
N["olink"]["discovery_pos33"].update({
    "sd_per_allele": r(z * se_sd, 2), "sd_ci_low": r((z - 1.96) * se_sd, 2), "sd_ci_high": r((z + 1.96) * se_sd, 2),
    "z2_over_n": r(z ** 2 / d["n"], 4), "z2_over_n_pct": r(100 * z ** 2 / d["n"], 1)})
# the same conversion for the European replication subset (position -24 lead, also carried by every DR4 group)
rep = krow("ST6")
zr = rep["beta"] / rep["SE"]
se_r = 1 / math.sqrt(2 * p * (1 - p) * rep["N"])
N["olink"]["eur_replication"].update({
    "sd_per_allele": r(zr * se_r, 2), "sd_ci_low": r((zr - 1.96) * se_r, 2), "sd_ci_high": r((zr + 1.96) * se_r, 2),
    "z2_over_n": r(zr ** 2 / rep["N"], 4),
    "z2_over_n_pct": r(100 * zr ** 2 / rep["N"], 1)})
# Scale of the Olink effects: in every unconditioned CR2 row, var_explained equals beta squared and SE equals
# sqrt((1 - beta^2) / N), the signature of a coefficient between standardized variables (a correlation).
u = k[k["conditioned_on"] == ""]
N["olink_scale"] = {
    "n_rows": int(len(u)),
    "max_rel_diff_var_explained_beta_sq": float(f"{((u['var_explained'] / u['beta'] ** 2) - 1).abs().max():.1e}"),
    "max_rel_diff_se_standardized": float(f"{((u['SE'] * (u['N'] ** 0.5) / (1 - u['beta'] ** 2) ** 0.5) - 1).abs().max():.1e}"),
}
N["olink"]["discovery_replication_total"] = N["olink"]["combined_pos_minus24"]["n"]
N["olink"]["replication_n"] = N["olink"]["combined_pos_minus24"]["n"] - d["n"]

N["drb1"] = {
    "n_eur": carriers["n_eur_samples"], "dr4_freq": r(carriers["dr4"]["eur_freq"], 3),
    "dr4_freq_pct": r(100 * carriers["dr4"]["eur_freq"], 1),
    "dr4_carrier_pct": r(100 * carriers["dr4"]["carrier_frac"], 1),
    "pos33_groups_all_dr4": carriers["pos33_H_or_T"]["all_drb1_04"],
    "pos_minus24_groups_all_dr4": carriers["pos_minus24_F"]["all_drb1_04"],
    "pos33_freq": r(carriers["pos33_H_or_T"]["eur_freq"], 3), "n_dr4_groups": len(carriers["dr4"]["groups"]),
    "n_ref_snps": freq["n_snps"],
}

coh = {}
for c in xs.index:
    x = xs.loc[c]
    coh[c] = {
        "n": int(x["tag_n"]), "tag_beta": r(x["tag_beta_dr4"], 3), "tag_se": r(x["tag_se"], 3),
        "tag_z": r(x["tag_z_dr4"], 2), "tag_p": sci(10 ** -x["tag_mlog10p"]),
        "tag_freq": r(x["tag_freq"], 3), "tag_r_dr4": r(x["tag_r_dr4"], 2), "sd_per_allele": r(x["sd_per_allele"], 2),
        "sd_ci_low": r(x["sd_ci_low"], 2), "sd_ci_high": r(x["sd_ci_high"], 2),
        "z2_over_n": r(x["z2_over_n"], 4), "z2_over_n_pct": r(100 * x["z2_over_n"], 2),
        "mhc_lead": x["mhc_lead_rsid"], "mhc_lead_p": sci(10 ** -x["mhc_lead_mlog10p"]),
        "mhc_lead_mlog10p": r(x["mhc_lead_mlog10p"], 1), "mhc_lead_r_dr4": r(x["mhc_lead_r_dr4"], 2),
        "cis_lead": x["cis_lead_rsid"], "cis_p": sci(10 ** -x["cis_lead_mlog10p"]),
        "cis_mlog10p": r(x["cis_lead_mlog10p"], 1),
        "n_aligned": int(x["n_aligned"]),
    }
    if not x["truncated_p05"]:
        coh[c].update({"n_tags": int(x["n_tags_r2_06"]), "mean_z_tags": r(x["mean_z_tags"], 2),
                       "corr_z_vs_r": r(x["corr_z_vs_r"], 2)})
N["cohorts"] = coh
full = [c for c in coh if "corr_z_vs_r" in coh[c]]
nonolink = [coh[c]["z2_over_n"] for c in coh]
N["magnitude"] = {
    "nonolink_z2n_min_pct": r(100 * min(nonolink), 1), "nonolink_z2n_max_pct": r(100 * max(nonolink), 1),
    "nonolink_sd_min": min(coh[c]["sd_per_allele"] for c in coh), "nonolink_sd_max": max(coh[c]["sd_per_allele"] for c in coh),
    "olink_to_fenland_z2n": r(N["olink"]["discovery_pos33"]["z2_over_n"] / coh["fenland"]["z2_over_n"], 1),
    "n_cohorts_nonolink": len(coh), "n_cohorts_all": len(coh) + 1,
    "n_total_nonolink": int(sum(coh[c]["n"] for c in coh)),
    "corr_min": min(coh[c]["corr_z_vs_r"] for c in full), "corr_max": max(coh[c]["corr_z_vs_r"] for c in full),
    "n_full_cohorts": len(full),
    "n_lead_dr4_proxy": int(sum(abs(coh[c]["mhc_lead_r_dr4"]) >= 0.98 for c in coh)),
}
# rs3997872 is an A/T SNP, so its effect allele is matched to the 1000 Genomes alt allele by frequency: both must be
# minor and close in frequency (the other strand would give about 1 - 0.155)
if not (fen["effect_allele"] == fen["kg_alt"] and abs(fen["lookup_eaf"] - fen["kg_alt_af"]) < 0.1
        and max(fen["lookup_eaf"], fen["kg_alt_af"]) < 0.4):
    raise RuntimeError("Fenland catalog SNP: effect allele cannot be matched to the 1000 Genomes allele by frequency")
N["fenland_catalog"] = {
    "rsid": fen["rsid"], "beta": r(fen["lookup_beta"], 3), "p": sci(fen["lookup_p"]), "r_dr4": r(fen["kg_r_alt_dr4"], 2),
    "n": int(fen["lookup_n"]), "catalog_p": sci(fen["catalog_p"]),
    "eaf_fenland": r(fen["lookup_eaf"], 3), "alt_af_1000g_eur": r(fen["kg_alt_af"], 3),
}

first = led[(led["conditioned_on"] == "") & led["allele"].str.startswith("HLA_DRB1_04")].copy()
first["absb"] = first["beta"].abs()
first = first.sort_values("absb", ascending=False).reset_index(drop=True)
bc = {}
for prot, allele, cond in [("FCRL1", "HLA_DRB1_04", ""), ("FCER2", "HLA_DQA1_03_01", ""),
                           ("CD22", "HLA_DRB1_04", "HLA_DRB1_15_01,HLA_C_07")]:
    row = led[(led["protein"] == prot) & (led["allele"] == allele) & (led["conditioned_on"] == cond)]
    if len(row) != 1:
        raise RuntimeError(f"{prot} {allele}")
    row = row.iloc[0]
    bc[prot] = {"allele": allele, "beta": r(row["beta"], 3), "mlog10p": r(row["minus_log10P"], 1),
                "p": sci(10 ** -row["minus_log10P"])}
N["dr4_proteins"] = {
    "n_first_round_dr4": len(first),
    "cr2_rank_abs_beta": int(first.index[first["protein"] == "CR2"][0]) + 1,
    "bcell": bc,
}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
