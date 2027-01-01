"""Collect every number shown on the page into numbers.json (rounding is done here, from results/)."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
CORE = ["IGF2R", "ADA2", "RNASE6", "RNASET2"]
OLINK = ["ADA2", "IGF2R", "RNASE6", "RNASET2", "CPVL", "PLA2G15", "CTSC"]


def r(x, d):
    return round(float(x), d)


def sci(p):
    """P value rounded to three significant figures (shown on the page as, e.g., 6.3 x 10^-14)."""
    return float(f"{p:.3g}")


k = pd.read_csv(RES / "krishna_module.tsv", sep="\t", dtype={"conditioned_on": str}).fillna({"conditioned_on": ""})
apt = pd.read_csv(RES / "somascan_aptamers.tsv", sep="\t")
zc = pd.read_csv(RES / "zprofile_corr.tsv", sep="\t")
fl = pd.read_csv(RES / "fenland_rs2187668.tsv", sep="\t").set_index("protein")
pos77 = json.load(open(RES / "drb1_pos77.json"))
tags = pd.read_csv(RES / "dr3_tags_1000g.tsv.gz", sep="\t")
sm = pd.read_csv(HERE / "study_map.tsv", sep="\t")  # GWAS Catalog sample sizes of the SomaScan files


# Krishna et al. inverse-rank normalized and scaled each protein, and the reported effects are standardized on both sides:
# for every single-marker row, beta^2 equals the variance explained and SE equals sqrt((1 - beta^2) / (N - 2)), so beta is
# SD of protein per SD of allele dosage (a correlation), not log2 NPX per copy. Stop if a row breaks this.
single = k[(k["table"] != "ST19") | (k["conditioned_on"] == "")]
if not (np.allclose(single["beta"] ** 2, single["var_explained"], rtol=1e-3)
        and np.allclose(single["SE"], np.sqrt((1 - single["beta"] ** 2) / (single["N"] - 2)), rtol=1e-3)):
    raise RuntimeError("Krishna effects are not standardized as assumed")
F77 = pos77["n77_freq"]                    # 1000 Genomes European N77 frequency, for approximate per-copy effects
SD77 = np.sqrt(2 * F77 * (1 - F77))


def krow(table, prot, cond=""):
    d = k[(k["table"] == table) & (k["protein"] == prot) & (k["conditioned_on"] == cond)]
    if len(d) != 1:
        raise RuntimeError(f"{table} {prot} {cond!r}: {len(d)} rows")
    return d.iloc[0]


def olink(row):
    same = row["beta"] == row["beta_n77"]  # tested residues include asparagine
    return {"allele": row["allele"], "residues": row["allele"].split("_")[-1], "beta": r(row["beta"], 4),
            "beta_n77": r(row["beta_n77"], 4), "beta_n77_3": r(row["beta_n77"], 3), "beta_n77_2": r(row["beta_n77"], 2),
            "ci_low_n77": r(row["beta_CI_low"] if same else -row["beta_CI_high"], 5),
            "ci_high_n77": r(row["beta_CI_high"] if same else -row["beta_CI_low"], 5),
            "mlog10p": r(row["minus_log10P"], 2), "mlog10p1": r(row["minus_log10P"], 1),
            "var_explained_pct": r(100 * row["var_explained"], 2), "var_explained_pct1": r(100 * row["var_explained"], 1),
            "n": int(row["N"]),
            # approximate SD of protein per N77 copy: standardized effect divided by the SD of dosage at F77
            "sd_per_copy_approx": r(row["beta_n77"] / SD77, 2)}


N = {"olink_combined": {p: olink(krow("ST11", p)) for p in OLINK},
     "olink_discovery": {p: olink(krow("ST1", p)) for p in OLINK},
     "olink_class1_adjusted": {p: olink(krow("ST13", p)) for p in OLINK}}
# The class I conditional (ST13) and disease-removed (ST4) analyses used the discovery cohort only, so their effects are
# compared with the discovery lead (ST1), not with the combined discovery and replication estimate (ST11).
# These are standardized partial effects, so collinearity of N77 with the class I alleles alone shrinks them.
N["olink_class1_shrink_pct"] = {p: int(round(100 * (1 - N["olink_class1_adjusted"][p]["beta_n77"] / N["olink_discovery"][p]["beta_n77"])))
                                for p in OLINK}
N["olink_class1_shrink_pct_core_ex_igf2r"] = [min(N["olink_class1_shrink_pct"][p] for p in CORE if p != "IGF2R"),
                                              max(N["olink_class1_shrink_pct"][p] for p in CORE if p != "IGF2R")]
N["olink_combined_core_ve_pct_range"] = [min(N["olink_combined"][p]["var_explained_pct1"] for p in CORE),
                                         max(N["olink_combined"][p]["var_explained_pct1"] for p in CORE)]
N["olink_combined_core_sd_per_copy_range"] = [min(N["olink_combined"][p]["sd_per_copy_approx"] for p in CORE),
                                              max(N["olink_combined"][p]["sd_per_copy_approx"] for p in CORE)]
N["olink_discovery_n_range"] = [min(N["olink_discovery"][p]["n"] for p in CORE),
                                max(N["olink_discovery"][p]["n"] for p in CORE)]
N["olink_eur_replication"] = {p: olink(krow("ST6", p)) for p in CORE}
N["olink_without_hla_disease"] = {p: olink(krow("ST4", p)) for p in CORE}
st19 = k[(k["table"] == "ST19") & (k["conditioned_on"] == "")]
N["olink_classical_first"] = {row["protein"]: {"allele": row["allele"], "beta": r(row["beta"], 5),
                                               "beta2": r(row["beta"], 2), "mlog10p": r(row["minus_log10P"], 2)}
                              for _, row in st19.iterrows()}
N["olink_n_range"] = [min(v["n"] for v in N["olink_combined"].values()),
                      max(v["n"] for v in N["olink_combined"].values())]
N["drb1"] = {"n_eur": pos77["n_eur_samples"], "n77_freq": r(pos77["n77_freq"], 4),
             "n77_freq3": r(pos77["n77_freq"], 3), "drb1_0301_freq": r(pos77["drb1_0301_freq"], 4),
             "drb1_0301_freq3": r(pos77["drb1_0301_freq"], 3), "n77_groups": pos77["n77_groups"],
             "pos77_residues_eur": sorted(x for x in pos77["pos77_freq"] if x != "?")}
t = tags[tags["rsid"] == "rs2187668"].iloc[0]
if t["alt"] != "T":
    raise RuntimeError("rs2187668 alt allele is not T in 1000 Genomes")
N["drb1"]["rs2187668_r_dr3"] = r(t["r_alt_dr3"], 2)
N["drb1"]["rs2187668_t_freq"] = r(t["alt_af_eur"], 3)
N["drb1"]["n_ref_snps"] = int(len(tags))

som = {}
for _, a in apt.iterrows():
    key = f"{a['protein']}_{a['cohort']}_{a['accession']}"
    som[key] = {"protein": a["protein"], "cohort": a["cohort"], "accession": a["accession"],
                "mhc_min_p": sci(a["mhc_min_p"]), "cis_min_p": sci(a["cis_min_p"]), "cis_valid": bool(a["cis_valid"]),
                "rs2187668_z_T": r(a["rs2187668_z_T"], 2),
                "mhc_lead_r_dr3": None if pd.isna(a["mhc_lead_r_dr3"]) else r(a["mhc_lead_r_dr3"], 2),
                "mhc_lead_r2_dr3": None if pd.isna(a["mhc_lead_r_dr3"]) else r(a["mhc_lead_r_dr3"] ** 2, 2),
                # r with DR3 of the lead SNP's protein-raising allele (the file's effect allele is arbitrary)
                "mhc_lead_r_dr3_raising": None if pd.isna(a["mhc_lead_r_dr3"])
                else r(a["mhc_lead_r_dr3"] * np.sign(a["mhc_lead_z"]), 2),
                "corr_z_r_dr3": r(a["corr_z_r_dr3"], 2),
                "n_snps_1000g": int(a["n_snps_1000g"])}
N["somascan"] = som
zs = apt["rs2187668_z_T"]
N["somascan_summary"] = {
    "n_files": int(len(apt)), "n_tag_positive": int((zs > 0).sum()), "tag_z_min": r(zs.min(), 2),
    "tag_z_max": r(zs.max(), 2),
    "ages_n_below_1e5": int(((apt["cohort"] == "AGES") & (apt["accession"] != "GCST90087643")
                             & (apt["mhc_min_p"] < 1e-5)).sum()),
    "interval_n_below_1e5": int(((apt["cohort"] == "INTERVAL") & (apt["mhc_min_p"] < 1e-5)).sum()),
    "n_cis_valid": int(apt["cis_valid"].sum()),
    "ages_n_min": int(sm.loc[sm["study"] == "AGES_Soma", "n"].min()),
    "ages_n_max": int(sm.loc[sm["study"] == "AGES_Soma", "n"].max()),
    "interval_n": int(sm.loc[sm["study"] == "INTERVAL_Soma", "n"].max()),
}
med = zc[zc["protein_a"] == "median"].set_index("set")
N["zprofile"] = {s: {"median_r": r(med.loc[s, "r"], 4), "median_r2": r(med.loc[s, "r"], 2),
                     "n_snps": int(med.loc[s, "n_snps"])} for s in med.index}
pair = zc[zc["protein_a"] != "median"]
N["zprofile"]["INTERVAL_cis_valid"]["pairs"] = {f"{a}-{b}": r(x, 2) for a, b, x in
                                               pair[pair["set"] == "INTERVAL_cis_valid"][["protein_a", "protein_b", "r"]].values}
N["fenland"] = {p: {"effect_sd": r(fl.loc[p, "effect_sd_T"], 3), "se": r(fl.loc[p, "se"], 4), "z": r(fl.loc[p, "z"], 2),
                    "p": sci(fl.loc[p, "p"])} for p in fl.index}
# Cis status was not assessed in Fenland; where a Fenland aptamer is the same SOMAmer as an INTERVAL file (study_map
# trait, e.g. CPVL.8891.7.3), carry over the INTERVAL cis status so that Fig. 1C can draw it the same way.
int_cis = {}
for _, row in sm[sm["study"] == "INTERVAL_Soma"].iterrows():
    seq = row["trait"].split("(")[-1].rstrip(")").split(".")
    v = apt[(apt["cohort"] == "INTERVAL") & (apt["accession"] == row["accession"])]
    if len(v) != 1:
        raise RuntimeError(f"INTERVAL file {row['accession']} not found once in somascan_aptamers.tsv")
    int_cis[f"{seq[1]}_{seq[2]}"] = bool(v["cis_valid"].iloc[0])
for p in fl.index:
    N["fenland"][p]["aptamer"] = str(fl.loc[p, "aptamer"])
    N["fenland"][p]["interval_cis_valid"] = int_cis.get(str(fl.loc[p, "aptamer"]))
N["fenland_core_sd_range"] = [min(N["fenland"][p]["effect_sd"] for p in CORE), max(N["fenland"][p]["effect_sd"] for p in CORE)]
# Proposed immunoassay study (terms): power per protein for DR3 carriers against non-carriers, 1,000 per group, two-sided
# alpha 0.05, if the true difference equals the Fenland per-copy effect (most carriers have one copy); SE in SD units.
NPG = 1000
se_d = np.sqrt(2 / NPG)
N["proposal"] = {"n_per_group": NPG, "se_sd": r(se_d, 3),
                 "power_pct": {p: int(round(100 * norm.cdf(fl.loc[p, "effect_sd_T"] / se_d - norm.isf(0.025))))
                               for p in CORE},
                 "ci_halfwidth_sd": r(norm.isf(0.025) * se_d, 2)}
N["proposal"]["power_pct_range"] = [min(N["proposal"]["power_pct"].values()), max(N["proposal"]["power_pct"].values())]
N["fenland_n"] = int(fl["n"].iloc[0])
N["fenland_t_freq"] = r(fl["freq_T"].iloc[0], 3)
N["n_core"] = len(CORE)
N["n_somascan_cohorts"] = 3  # AGES, INTERVAL, Fenland
N["n_somascan_proteins_ages_interval"] = int(apt["protein"].nunique())
json.dump(N, open(HERE / "numbers.json", "w"), indent=1)
print(json.dumps(N, indent=1))
