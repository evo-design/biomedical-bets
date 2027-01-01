"""Step 3: numbers.json, every value shown on the page, computed from results/ (seconds)."""
import json
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, LEAD, RES  # noqa: E402


def t(name):
    return pd.read_csv(RES / name, sep="\t")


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
aff = t("affinity.tsv")
disc = t("affinity_disc.tsv")
cov = t("coverage.tsv")
ld = t("ld.tsv")
gw = t("region_gwas.tsv")
gt = t("gtex.tsv")
genes = t("genes.tsv").set_index("gene")

N = {}
lead = ms.iloc[0]
N["cohort"] = {"n": int(lead.N), "eaf": r(lead.EAF), "eaf_pct": r(100 * lead.EAF, 0), "eaf_nfe": r(lead.EAF_NFE),
               "eaf_nfe_pct": r(100 * lead.EAF_NFE, 0), "n_trans_targets": len(ms),
               "eaf_ratio": r(lead.EAF / lead.EAF_NFE, 1)}
N["lead_ms"] = {g: {"beta": r(x.BETA, 2), "beta3": r(x.BETA), "lo": r(x.lo, 2), "hi": r(x.hi, 2),
                    "log10p": r(x.LOG10P, 1), "p": sci(x.LOG10P), "pip": r(x.PIP, 2),
                    "cs_variants": int(x["Variants in CS"]), "peptides": int(x["Number supporting peptides"])}
                for g, x in ms.iterrows()}
eq = lead["eQTL summary (gene - maximum PIP - number of tissues)"].split(" - ")
N["source_annotation"] = {"effector_gene": lead["Top effector gene(s) pQTL"], "effector_score": r(lead["Effector gene score"], 1),
                          "eqtl_gene_id": eq[0], "eqtl_pip": r(eq[1], 2), "eqtl_tissues": int(eq[2])}

N["affinity"] = {f"{x.gene}_{x.platform}": {
    "beta": r(x["BETA.affinity"], 2), "beta3": r(x["BETA.affinity"]), "log10p": r(x["LOG10P.affinity"], 1),
    "p": sci(x["LOG10P.affinity"]), "n": int(x["N.affinity"]), "spearman": r(x["Spearman corr."], 2),
    "lo": r(x["BETA.affinity"] - 1.959964 * x["SE.affinity"], 2), "hi": r(x["BETA.affinity"] + 1.959964 * x["SE.affinity"], 2),
    "significant": bool(x.significant)} for _, x in aff.iterrows()}
N["affinity_threshold"] = {"n_trans_lookups": int(aff.n_trans_lookups.iloc[0]),
                           "log10p": r(-math.log10(0.05 / aff.n_trans_lookups.iloc[0]), 2)}
c = disc[disc.gene == "CCDC115"].iloc[0]
N["ccdc115_disc"] = {"variant": c.ID, "eaf": r(c["EAF.affinity"], 2), "n_soma": int(c["N.affinity"]),
                     "beta_soma": r(c["BETA.affinity"], 2),
                     "log10p_soma": r(c["LOG10P.affinity"], 1), "p_soma": sci(c["LOG10P.affinity"]),
                     "beta_ms": r(c["BETA.mass.spec"], 2), "log10p_ms": r(c["LOG10P.mass.spec"], 1),
                     "p_ms": sci(c["LOG10P.mass.spec"])}
# the highest r2 two variants can reach given their allele frequencies in the study's MS sample (lead A, rs11571337-T)
pa, pt = float(lead.EAF), float(c["EAF.mass.spec"])
lo, hi = min(pa, pt), max(pa, pt)
N["ccdc115_disc"].update({"eaf_ms": r(pt, 3), "lead_eaf_ms": r(pa, 3),
                          "r2_max_from_study_eaf": r(lo * (1 - hi) / (hi * (1 - lo)), 2)})
a = disc[disc.gene == "ALOX12"].iloc[0]
N["alox12_disc"] = {"variant": a.ID, "beta_soma": r(a["BETA.affinity"], 2), "log10p_soma": r(a["LOG10P.affinity"], 1),
                    "beta_ms": r(a["BETA.mass.spec"], 2), "log10p_ms": r(a["LOG10P.mass.spec"], 1)}

sub = cov[(cov.role == "subunit") & cov.gwas_tested]
sub_genes = sorted(set(sub.hgnc_symbol))
moved = sorted(set(sub[sub.target_at_lead].hgnc_symbol))
N["coverage"] = {"subunits_tested": len(sub_genes), "subunits_moved": moved, "n_subunits_other": len(sub_genes) - len(moved),
                 "subunits_other": [g for g in sub_genes if g not in moved],
                 "subunits_other_max_missing_pct": r(sub[~sub.target_at_lead]["missing.per.mac5"].max(), 1),
                 "vma21_missing_pct": r(cov[cov.hgnc_symbol == "VMA21"]["missing.per.mac5"].iloc[0], 1),
                 "missing_pct": {x.hgnc_symbol: r(x["missing.per.mac5"], 1) for _, x in cov.iterrows() if x.gwas_tested}}

N["ld"] = {f"{x.snp}_{x.population}": {"r": r(x.r, 2), "r2": r(x.r2, 2), "dprime": r(x.dprime, 2), "n": int(x.n_samples),
                                       "freq_lead": r(x.freq_lead_A, 2)} for _, x in ld.iterrows()}
al = ld[ld.snp.isin(["rs2271316", "rs434844"])]
shown = al[al.population.isin(["PJL+BEB", "EUR"])]  # the populations on the page and in Fig. 1D
N["ld_summary"] = {"alox12_r2_min": r(shown.r2.min(), 2), "alox12_r2_max": r(shown.r2.max(), 2),
                   "alox12_r2_max_sas_superpopulation": r(al[al.population == "SAS"].r2.max(), 2),
                   "samples": {p: int(ld[ld.population == p].n_samples.iloc[0]) for p in ld.population.unique()}}
N["ld_summary"]["samples_total"] = int(t("kg_panel_counts.tsv").n_samples.sum())
# D' = 1 means rs312462-A lies only on haplotypes carrying the ALOX12 and platelet alleles, so r2 sits at the
# largest value the two allele frequencies allow, p1(1 - p2) / ((1 - p1) p2) with p1 <= p2
ceil = al.freq_lead_A * (1 - al.freq_allele) / ((1 - al.freq_lead_A) * al.freq_allele)
if not (al.freq_lead_A <= al.freq_allele).all():
    raise SystemExit("expected the lead allele to be the rarer one")
N["ld_summary"]["alox12_dprime_min"] = r(al.dprime.min(), 2)
N["ld_summary"]["alox12_r2_over_ceiling_min"] = r((al.r2 / ceil).min(), 2)

N["region_gwas"] = [{"rsid": x.rsid, "trait": x.trait, "allele": x.effect_allele, "beta": x.beta,
                     "p": {"mantissa": int(x.p_mantissa), "exponent": int(x.p_exponent),
                           "value": float(f"{int(x.p_mantissa)}e{int(x.p_exponent)}")}} for _, x in gw.iterrows()]
N["gtex"] = {f"{x.gene}_{x.tissue}": {"nes": r(x.nes, 2), "p": {"value": float(f"{x.p:.2g}")}} for _, x in gt.iterrows()}
N["gtex_summary"] = {"n_pairs": len(gt), "n_rnasek": int((gt.gene == "RNASEK").sum()),
                     "n_other": int((gt.gene != "RNASEK").sum()), "n_genes": int(gt.gene.nunique())}
N["genes"] = {g: {"start": int(x.start), "end": int(x.end)} for g, x in genes.iterrows()}
N["genes"]["lead_to_rnasek_kb"] = r((genes.loc["RNASEK", "start"] - LEAD[1]) / 1e3, 1)

out = A / "numbers.json"
out.write_text(json.dumps(N, indent=1) + "\n")
print(f"wrote {out}")
