"""Step 3: numbers.json, every value shown on the page, computed from results/ (seconds)."""
import json
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, RES, SIX  # noqa: E402


def t(name):
    return pd.read_csv(RES / name, sep="\t", dtype={"chr": str})


def sci(log10p):
    """Mantissa (1 decimal place) and exponent of a P value given as -log10 P."""
    e = math.floor(-log10p)
    m = 10 ** (-log10p - e)
    if round(m, 1) >= 10:
        m, e = m / 10, e + 1
    return {"mantissa": round(m, 1), "exponent": e, "value": round(m, 1) * 10.0 ** e}


def r(x, d=3):
    return round(float(x), d)


ms = t("lead_ms.tsv").set_index("gene")
cov = t("coverage.tsv")
aff = t("lead_affinity.tsv")
disc = t("lead_affinity_disc.tsv")
scr = t("complex_screen.tsv")
cx = t("dynein_complex.tsv").iloc[0]
st = t("site_targets.tsv")
ext = t("external.tsv")
ld = t("ld.tsv")
ser = t("allelic_series.tsv")
bt = t("blood_traits.tsv")

N = {}
lead = ms.iloc[0]
N["cohort"] = {"n": int(lead.N), "eaf": r(lead.EAF), "eaf_pct": r(100 * lead.EAF, 0), "eaf_nfe": r(lead.EAF_NFE),
               "eaf_nfe_pct": r(100 * lead.EAF_NFE, 0)}
N["lead_ms"] = {g: {"beta": r(x.BETA, 2), "beta3": r(x.BETA), "lo": r(x.lo, 2), "hi": r(x.hi, 2),
                    "log10p": r(x.LOG10P, 1), "p": sci(x.LOG10P), "pip": r(x.PIP, 2)} for g, x in ms.iterrows()}
N["lead_ms_summary"] = {"n_targets": len(ms), "beta_min": r(ms.BETA.min(), 2), "beta_max": r(ms.BETA.max(), 2),
                        "log10p_min": r(ms.LOG10P.min(), 1), "p_max": sci(ms.LOG10P.min()), "p_min": sci(ms.LOG10P.max())}

dy = cov[cov.group == "dynein-1"]
pa = cov[cov.group != "dynein-1"]
well = dy[dy.gwas_tested]
N["coverage"] = {
    "dynein_tested": int(well.shape[0]), "dynein_tested_listed": int(well.listed_at_lead.sum()),
    "dynein_tested_max_missing_pct": r(well["missing.per.mac5"].max(), 1),
    "dynein_not_tested": sorted(dy[dy.measured & ~dy.gwas_tested].hgnc_symbol.tolist()),
    "missing_pct": {g: r(m, 0) for g, m in zip(dy.hgnc_symbol, dy["missing.per.mac5"]) if pd.notna(m)},
    "partners_tested": int(pa.gwas_tested.sum()), "partners_tested_listed": int(pa[pa.gwas_tested].listed_at_lead.sum()),
    "partners_max_missing_pct": r(pa[pa.gwas_tested]["missing.per.mac5"].max(), 1),
}

N["affinity"] = {"n": len(aff), "agree": int(aff.agrees.sum()), "n_trans_lookups": int(aff.n_trans_lookups.iloc[0]),
                 "rows": {f"{g}_{p}": {"beta": r(b, 2), "log10p": r(lp, 1), "p": sci(lp), "rho": r(rho, 2)}
                          for g, p, b, lp, rho in zip(aff.gene, aff.platform, aff["BETA.affinity"],
                                                      aff["LOG10P.affinity"], aff["Spearman corr."])}}
nd = disc[~disc.dynein]
N["affinity_discovered"] = {"n": len(disc), "n_dynein": int(disc.dynein.sum()), "n_other": len(nd),
                            "other_genes": sorted(nd.gene), "other_beta_min": r(nd["BETA.affinity"].min(), 2),
                            "other_beta_max": r(nd["BETA.affinity"].max(), 2),
                            "other_ms_abs_beta_max": r(nd["BETA.mass.spec"].abs().max(), 2)}

lead_scr = scr[(scr.chr == "1") & (scr.pos == 247875992)].set_index("background")
others = scr[~((scr.chr == "1") & (scr.pos == 247875992))]
N["complex"] = {
    "n_sites": int(scr[scr.background == "all"].shape[0]), "n_complexes": int(lead_scr.n_tests.iloc[0] // scr[scr.background == "all"].shape[0]),
    "n_tests": int(lead_scr.n_tests.iloc[0]), "n_members": int(cx.n_members), "members": cx.members.split(),
    "M_all": int(lead_scr.loc["all", "M"]), "M_platelet": int(lead_scr.loc["platelet", "M"]),
    "p_all": float(lead_scr.loc["all", "P"]), "p_platelet": float(lead_scr.loc["platelet", "P"]),
    "bonf_all": float(lead_scr.loc["all", "bonferroni"]), "bonf_platelet": float(lead_scr.loc["platelet", "bonferroni"]),
    "next_best_all_p": float(others[others.background == "all"].P.min()),
    "next_best_all_bonf": float(others[others.background == "all"].bonferroni.min()),
    "next_best_platelet_bonf": float(others[others.background == "platelet"].bonferroni.min()),
    "n_sites_bonf_below_005": {b: int((g.bonferroni < 0.05).sum()) for b, g in scr.groupby("background")},
    "bonferroni_alpha": 0.05,
}

ar = st[st.site == "ARHGEF3"]
ard = ar[ar.dynein]
N["arhgef3"] = {"n_targets": len(ar), "n_dynein": len(ard), "dynein_beta_min": r(ard.beta_allele.min(), 2),
                "dynein_beta_max": r(ard.beta_allele.max(), 2), "dynein_abs_min": r(ard.beta_allele.abs().min(), 2),
                "dynein_abs_max": r(ard.beta_allele.abs().max(), 2), "all_lower": bool((ard.beta_allele < 0).all()),
                "n_other": int((~ar.dynein).sum())}

ext["key"] = ext.rsid + "_" + ext.trait.str.split().str[0] + "_" + ext.cohort.str.split().str[0]
N["external"] = {k: {"beta": r(b), "beta2": r(b, 2), "p_mantissa": int(m), "p_exponent": int(e), "log10p": r(lp, 1),
                     "p_value": float(m) * 10.0 ** int(e)}
                 for k, b, m, e, lp in zip(ext.key, ext.beta, ext.p_mantissa, ext.p_exponent, ext.log10p)}

eo = t("external_other.tsv")
N["external_other"] = {"n": len(eo), "cohorts": sorted(eo.cohort.unique()),
                       "rows": {tr: {"beta": r(b, 2), "p_mantissa": int(m), "p_exponent": int(e)}
                                for tr, b, m, e in zip(eo.trait, eo.beta, eo.p_mantissa, eo.p_exponent)}}


def ldv(s1, s2, pop):
    x = ld[(ld.snp1 == s1) & (ld.snp2 == s2) & (ld.population == pop)].iloc[0]
    return {"r": r(x.r, 2), "r2": r(x.r2, 2), "freq1": r(x.freq1, 2), "freq2": r(x.freq2, 2)}


N["ld"] = {f"{a}_{b}_{p}": ldv(a, b, p) for a, b in ld[["snp1", "snp2"]].drop_duplicates().itertuples(index=False)
           for p in ["PJL+BEB", "EUR"]}
N["ld_samples"] = {p: int(g.n_haplotypes.iloc[0] // 2) for p, g in ld.groupby("population")}
N["ld_samples"]["all_1000g"] = int(t("samples_1000g.tsv").n_samples.iloc[0])  # phase 3 samples (02_compute.py checks each file)
indep = ld[(ld.snp1 == "rs1339847") & ld.snp2.isin(["rs10749636", "rs11204523"])]
N["ld_summary"] = {"lead_vs_trim58_haplotype_r2_max": r(indep.r2.max(), 3),
                   "lead_vs_trim58_haplotype_r2_max_sas": r(indep[indep.population == "PJL+BEB"].r2.max(), 3)}
hp = ld[(ld.snp1 == "rs11204523") & (ld.population == "PJL+BEB")]
N["ld_summary"]["trim58_up_vs_dynein_down_r_min"] = r(hp.r.min(), 2)
N["ld_summary"]["trim58_up_vs_dynein_down_r_max"] = r(hp.r.max(), 2)
N["ld_summary"]["trim58_up_vs_dynein_down_r2_min"] = r(hp.r2.min(), 2)
N["ld_summary"]["trim58_up_vs_dynein_down_r2_max"] = r(hp.r2.max(), 2)

s2 = ser[ser.on_trim58_haplotype]
dyn2 = s2[s2["Protein coding gene"] != "TRIM58"]
oth = ser[~ser.on_trim58_haplotype & ser["Protein coding gene"].isin(SIX)]   # other dynein rows in the region
N["allelic_series"] = {
    "trim58_ms": r(s2[(s2["Protein coding gene"] == "TRIM58") & (s2.platform == "MS")].BETA.iloc[0], 2),
    "trim58_ms_log10p": r(s2[(s2["Protein coding gene"] == "TRIM58") & (s2.platform == "MS")].LOG10P.iloc[0], 1),
    "trim58_olink": r(s2[(s2["Protein coding gene"] == "TRIM58") & (s2.platform == "Olink")].BETA.iloc[0], 2),
    "trim58_olink_log10p": r(s2[(s2["Protein coding gene"] == "TRIM58") & (s2.platform == "Olink")].LOG10P.iloc[0], 1),
    "dynein": {g: {"beta": r(b, 2), "log10p": r(lp, 1)} for g, b, lp in zip(dyn2["Protein coding gene"], dyn2.BETA, dyn2.LOG10P)},
    "dynein_beta_min": r(dyn2.BETA.min(), 2), "dynein_beta_max": r(dyn2.BETA.max(), 2), "n_dynein": len(dyn2),
    "source_table_r2_min": r(dyn2["LD proxy"].min(), 2), "source_table_r2_max": r(dyn2["LD proxy"].max(), 2),
    "max_r2_other_haplotype": r(dyn2.max_r2_if_on_other_haplotype.max(), 2),
    "other_signals": {f"{g}_{v}": {"beta": r(b, 2), "log10p": r(lp, 1), "ld_proxy": px}
                      for g, v, b, lp, px in zip(oth["Protein coding gene"], oth["Variant ID"], oth.BETA, oth.LOG10P,
                                                 oth["ID LD-proxy"])},
}
pip = t("allelic_series_pip.tsv")
N["allelic_series"]["dynein_pip_min"] = r(pip.PIP.min(), 2)
N["allelic_series"]["dynein_pip_max"] = r(pip.PIP.max(), 2)

def bv(allele, trait, flip=False):
    x = bt[(bt.effect_allele == allele) & (bt.trait == trait)].iloc[0]
    return {"beta": r(-x.beta if flip else x.beta, 2), "p_mantissa": int(x.p_mantissa), "p_exponent": int(x.p_exponent),
            "p_value": float(x.p_mantissa) * 10.0 ** int(x.p_exponent)}


N["blood_traits"] = {"reticulocyte_fraction": bv("rs1339847-A", "Reticulocyte fraction of red cells"),
                     "reticulocyte_count": bv("rs1339847-A", "Reticulocyte count"),
                     "pdw": bv("rs1339847-A", "Platelet distribution width"),
                     "mpv": bv("rs1339847-A", "Mean platelet volume"),
                     # ARHGEF3 lead, expressed per T allele (the allele that lowers dynein in plasma)
                     "arhgef3_T_mpv": bv("rs1354034-C", "Mean platelet volume", flip=True),
                     "arhgef3_T_platelet_count": bv("rs1354034-C", "Platelet count", flip=True)}

# TRIM58 domain boundaries and the rs1339847 residue from the UniProt entry (figure schematic, panel A)
dom = t("trim58_uniprot.tsv").set_index("feature")
N["trim58_uniprot"] = {"length": int(dom.loc["length", "end"]),
                       **{k: [int(dom.loc[k, "start"]), int(dom.loc[k, "end"])]
                          for k in ("ring", "bbox", "coiled_coil", "pry_spry")},
                       "rs1339847_residue": int(dom.loc["rs1339847_residue", "start"])}

json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print("wrote numbers.json")
