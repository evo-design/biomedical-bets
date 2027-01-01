"""Collect every number shown on the page into numbers.json (rounded in code)."""
import json
import re

import numpy as np
import pandas as pd

from common import HERE, RES

ot_sets = pd.read_csv(RES / "ot_sets.tsv", sep="\t")
ot_mem = pd.read_csv(RES / "ot_members.tsv", sep="\t")
ot_co = pd.read_csv(RES / "ot_coloc.tsv", sep="\t")
clsa = pd.read_csv(RES / "clsa_instruments.tsv", sep="\t").set_index("rsid")
loci = pd.read_csv(RES / "clsa_loci.tsv", sep="\t")
prot = pd.read_csv(RES / "catalog_rs2706762_protein.tsv", sep="\t").set_index("study")
cat = pd.read_csv(RES / "catalog_pcyox1_fad.tsv", sep="\t", dtype=str)
qsox = pd.read_csv(RES / "catalog_qsox1_rs12371.tsv", sep="\t", dtype=str).set_index("STUDY ACCESSION")
ins = pd.read_csv(RES / "instruments.tsv", sep="\t").set_index("rsid")
isum = json.load(open(RES / "instrument_summary.json"))
spec = json.load(open(RES / "specificity.json"))
ctx = json.load(open(RES / "context.json"))


def g2(x):
    return float(f"{x:.2g}")


def r2(x):
    return round(float(x), 2)


def r3(x):
    return round(float(x), 3)


def ci_se(text, beta):
    """Standard error from a catalog 95% interval text such as '[0.92-0.99] unit decrease'."""
    lo, hi = map(float, re.findall(r"\[([\d.]+)-([\d.]+)\]", text)[0])
    return (hi - lo) / (2 * 1.96)


def member(study, variant):
    sid = ot_sets.loc[(ot_sets.studyId == study) & (ot_sets.leadVariantId == variant), "id"].iloc[0]
    m = ot_mem[(ot_mem.credibleSetId == sid) & (ot_mem.variantId == variant)].iloc[0]
    n = int(ot_sets.loc[ot_sets.id == sid, "nSamples"].iloc[0])
    return m, n


m_clsa, n_clsa = member("GCST90200376", "2_70261338_C_T")
m_met, n_met = member("GCST90139668", "2_70261338_C_T")
m_fen, n_fen = member("GCST90248900", "2_70261338_C_T")
co = ot_co[(ot_co.fad_study == "GCST90200376") & (ot_co.protein_study == "GCST90248900")].iloc[0]
co_met = ot_co[(ot_co.fad_study == "GCST90139668") & (ot_co.protein_study == "GCST90248900")].iloc[0]
cis2 = ot_sets[(ot_sets.studyId == "GCST90200376") & (ot_sets.leadVariantId != "2_70261338_C_T")].iloc[0]
cis2_m = ot_mem[(ot_mem.credibleSetId == cis2.id) & (ot_mem.variantId == "2_70200444_C_T")]

# rs2706762-T effect on PCYOX1 protein in six datasets (harmonised files for CSF and mass spectrometry)
forest = []
for study, label, platform in [("GCST90248900", "Fenland", "SomaScan, plasma"), ("GCST006585", "AGES", "SomaScan, serum"),
                               ("GCST90089422", "Iceland", "SomaScan, serum"),
                               ("GCST90441554", "Shetland", "SomaScan, plasma"),
                               ("GCST90426696", "CSF", "SomaScan, CSF"),
                               ("GCST90453398", "Mass spectrometry", "plasma")]:
    if study == "GCST90248900":
        b, se, p = float(m_fen.reportedBeta), float(m_fen.reportedStandardError), float(f"{m_fen.pValueMantissa}e{int(m_fen.pValueExponent)}")
    elif study == "GCST90426696":
        r = ins.loc["rs2706762"]; b, se, p = r.csf_beta, r.csf_se, r.csf_p
    elif study == "GCST90453398":
        r = ins.loc["rs2706762"]; b, se, p = r.ms_beta, r.ms_se, r.ms_p
    else:
        r = prot.loc[study]; b, se, p = r.beta_T, ci_se(r.ci, r.beta_T), r.p
    forest.append(dict(study=study, label=label, platform=platform, beta=b, se=se, p=p, ratio=clsa.loc["rs2706762", "beta"] / b))
forest = pd.DataFrame(forest)
forest.to_csv(RES / "forest_rs2706762.tsv", sep="\t", index=False, float_format="%.6g")

f = clsa.loc["rs2706762"]
vexp = 2 * f.allele_freq * (1 - f.allele_freq) * f.beta ** 2


def inst(rs):
    r = ins.loc[rs]
    out = {"fad_beta": r3(r.fad_beta), "fad_p": g2(r.fad_p), "fad_z": round(float(r.fad_beta / r.fad_se), 1),
           "ms_beta": r2(r.ms_beta), "ms_p": g2(r.ms_p), "ratio_ms": r2(r.ratio_ms)}
    if not np.isnan(r.fenland_beta):
        out["fenland_beta"] = r3(r.fenland_beta)
    if not np.isnan(r.csf_beta):
        out.update(csf_beta=r2(r.csf_beta), csf_p=g2(r.csf_p))
    return out


def n_text(study):
    """Sample size from the catalog's INITIAL SAMPLE SIZE text, e.g. '1,909 European ancestry individuals'."""
    return int(re.match(r"([\d,]+) ", prot.loc[study, "n_text"]).group(1).replace(",", ""))


eq2 = dict(ctx["eqtlgen_rs72902450_genes"])   # gene -> z of rs72902450-T, strongest first
left = isum["fenland_left_out"]
if set(left) != {"rs188247550"} or left["rs188247550"]["in_ms"]:
    raise SystemExit(f"unexpected Fenland variants left out: {left}")
fen_rare = cat[(cat["STUDY ACCESSION"] == "GCST90248900") & (cat.SNPS == "rs188247550")].iloc[0]
fen_tm = cat[(cat["STUDY ACCESSION"] == "GCST90248900") & (cat.SNPS == "rs58542926")].iloc[0]
ice2 = cat[(cat["STUDY ACCESSION"] == "GCST90089422") & (cat.SNPS == "rs72902450")].iloc[0]
qsox_l = loci[loci.rsid == "rs12371"].iloc[0]
n = {
    "clsa": {"n": n_clsa, "beta": r3(f.beta), "se": round(float(f.se), 4), "p": g2(f.p), "z": round(float(f.z), 1),
             "allele_freq": r2(f.allele_freq), "pip": r2(m_clsa.posteriorProbability), "variance_explained": round(float(vexp), 3),
             "carrier_frac": r2(1 - (1 - f.allele_freq) ** 2)},
    "metsim": {"n": n_met, "beta": r2(m_met.reportedBeta), "se": round(float(m_met.reportedStandardError), 4), "p": g2(float(f"{m_met.pValueMantissa}e{int(m_met.pValueExponent)}")),
               "pip": r2(m_met.posteriorProbability)},
    "coloc_clsa_fenland_clpp": r2(co.clpp), "coloc_clsa_fenland_h4": r2(co.h4), "coloc_metsim_fenland_clpp": r2(co_met.clpp),
    "fenland": {"n": n_fen, "beta": r3(m_fen.reportedBeta), "p_exponent": int(m_fen.pValueExponent),
                "p_mantissa": int(m_fen.pValueMantissa), "pip": r2(m_fen.posteriorProbability)},
    "forest": {r.label: {"beta": r2(r.beta), "p": g2(r.p), "ratio": r2(r.ratio)} for r in forest.itertuples()},
    "ratio_cis_min": r2(forest.ratio.min()), "ratio_cis_max": r2(forest.ratio.max()), "n_protein_datasets": len(forest),
    "ms_n": n_text("GCST90453398"), "shetland_n": n_text("GCST90441554"),
    "cis2": {"clsa_set_variants": int(cis2.n_variants), "distance_kb": round((70261338 - 70200444) / 1000), "rs72902450_in_set": bool(len(cis2_m) == 1),
             "iceland_beta": r3(float(ice2["OR or BETA"])), "iceland_p": g2(float(ice2["P-VALUE"])),
             "ld_r2_with_missense_below": 0.05, "ld_r2_fenland_marker": r2(ctx["ld_r2"]["rs72902450_rs12614299"])},
    "mhc_ld_r2": r2(ctx["ld_r2"]["rs62395307_rs17200081"]),
    "instruments": {rs: inst(rs) for rs in ins.index},
    "tm6sf2": {"fenland_beta": r3(-float(fen_tm["OR or BETA"])), "fenland_p": g2(float(fen_tm["P-VALUE"])),
               "expected_z": round(isum["tm6sf2"]["expected_z"], 1), "observed_z": round(isum["tm6sf2"]["observed_z"], 1),
               "expected_beta": r2(isum["tm6sf2"]["expected_fad_beta"])},
    "ivw_all": {"slope": r2(isum["all"]["slope"]), "se": r3(isum["all"]["se"]), "q": round(isum["all"]["q"], 1),
                "q_df": isum["all"]["q_df"], "q_p": g2(isum["all"]["q_p"])},
    "ivw_trans": {"slope": r2(isum["trans"]["slope"]), "se": r3(isum["trans"]["se"])},
    "ivw_all_first_order": {"slope": r2(isum["all_first_order"]["slope"]), "se": r3(isum["all_first_order"]["se"]),
                            "q": round(isum["all_first_order"]["q"], 1), "q_p": g2(isum["all_first_order"]["q_p"])},
    "ms_f": {rs: round(f, 1) for rs, f in isum["ms_f"].items()},
    "n_instruments": isum["n"], "n_same_sign": isum["same_sign"],
    "genome": {"n_loci_p_1e6": len(loci), "n_loci_gws": int((loci.p <= 5e-8).sum()),
               "qsox1_p": g2(qsox_l.p), "qsox1_fad_beta_G": r3(clsa.loc["rs12371", "beta"]),
               "qsox1_sun_beta_G": r2(float(qsox.loc["GCST90242912", "beta_G"])),
               "qsox1_suhre_beta_G": r2(float(qsox.loc["GCST90570896", "beta_G"])),
               "qsox1_western_beta_G": r2(float(qsox.loc["GCST90426591", "beta_G"])),
               "qsox1_kuliesius_beta_G": r2(float(qsox.loc["GCST90438287", "beta_G"])),
               "qsox1_niu_beta_G": r2(float(qsox.loc["GCST90453008", "beta_G"])),
               "qsox1_niu_p": g2(float(qsox.loc["GCST90453008", "P-VALUE"]))},
    "specificity": {"n_loci": spec["n_loci"], "n_traits_at_pcyox1": spec["n_traits_at_pcyox1"],
                    "frac_other_single": r2(spec["frac_other_loci_single_trait"])},
    "eqtlgen": {"rs2706762_z": r2(ctx["eqtlgen"]["rs2706762"]["z"]), "rs72902450_z": round(ctx["eqtlgen"]["rs72902450"]["z"], 1),
                "n": ctx["eqtlgen"]["rs72902450"]["n"],
                "rs72902450_C2orf42_z": round(eq2["C2orf42"], 1), "rs72902450_TIA1_z": round(eq2["TIA1"], 1),
                "rs72902450_PCYOX1_rank": 1 + list(eq2).index("PCYOX1"), "rs72902450_n_genes": len(eq2)},
    "fenland_left_out_rs188247550": {"fad_beta": r3(clsa.loc["rs188247550", "beta"]), "fad_p": g2(clsa.loc["rs188247550", "p"]),
                                     "allele_freq": round(float(clsa.loc["rs188247550", "allele_freq"]), 3),
                                     "fenland_beta": r3(-float(fen_rare["OR or BETA"])) if "decrease" in fen_rare["95% CI (TEXT)"]
                                     else r3(float(fen_rare["OR or BETA"])), "allele": fen_rare["STRONGEST SNP-RISK ALLELE"].split("-")[-1]},
    "stoich": {"fad_1999_nM": 57.9, "fad_2002_nM": 74, "pcyox1_mg_per_L": round(ctx["hpa_pcyox1_pg_per_L"] * 1e-9, 2), "pcyox1_nM": round(ctx["pcyox1_nM"], 1),
               "share_1999": r2(ctx["share_of_fad"]["Hustad 1999"]), "share_2002": round(ctx["share_of_fad"]["Hustad 2002"], 3),
               "pct_1999": round(100 * ctx["share_of_fad"]["Hustad 1999"]), "pct_2002": round(100 * ctx["share_of_fad"]["Hustad 2002"]),
               "implied_drop_nM": round(ctx["implied_drop_nM_per_T"], 1),
               "implied_share_capacity": r2(ctx["implied_drop_share_of_capacity"]),
               "implied_pct_capacity": round(100 * ctx["implied_drop_share_of_capacity"])},
}
json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1))
