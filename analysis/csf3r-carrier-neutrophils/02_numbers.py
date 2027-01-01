#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (reads results/ only)."""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import AN, RES

N = {}


def p2(p):
    return float(f"{p:.2g}")


bk = pd.read_csv(RES / "backman_rows.tsv", sep="\t")
az = pd.read_csv(RES / "az_rows.tsv", sep="\t")
pq = pd.read_csv(RES / "pqtl_rows.tsv", sep="\t", keep_default_na=False)
aou = pd.read_csv(RES / "aou_rows.tsv", sep="\t")


def b(gene, trait, mask):
    x = bk[(bk.gene == gene) & (bk.trait == trait) & (bk["mask"] == mask)]
    assert len(x) == 1, (gene, trait, mask, len(x))
    return x.iloc[0]


# --- CSF3R in Backman et al. (UK Biobank exomes) ---
# Mask suffixes give the alternate-allele frequency limit in percent with the decimal point dropped: M1.1 = pLoF
# variants below 1%, M1.01 below 0.1%, M1.001 below 0.01%, M1.0001 below 0.001%.
for trait in ["Neutrophils", "WBC", "Lymphocytes", "Monocytes", "Eosinophils", "Platelets", "RBC"]:
    r = b("CSF3R", trait, "M1.1")
    k = trait.lower()
    N[f"csf3r_{k}_beta"] = round(r.beta, 3)
    N[f"csf3r_{k}_p"] = p2(r.p)
    N[f"csf3r_{k}_z"] = round(r.beta / r.se, 2)
r = b("CSF3R", "Neutrophils", "M1.1")
N["csf3r_neut_beta4"] = round(r.beta, 4)
N["csf3r_neut_se"] = round(r.se, 3)
N["csf3r_neut_lo"] = round(r.beta - 1.96 * r.se, 2)
N["csf3r_neut_hi"] = round(r.beta + 1.96 * r.se, 2)
N["csf3r_m11_aaf_pct"] = round(100 * r.aaf, 3)
# the 0.1% mask holds the same CSF3R alleles as the 1% mask (identical rows), so it is not shown separately
r01 = b("CSF3R", "Neutrophils", "M1.01")
N["csf3r_m101_same_as_m11"] = bool((r01[["beta", "se", "aaf", "p"]] == r[["beta", "se", "aaf", "p"]]).all())
for mask, k in [("M1.001", "m1001"), ("M1.0001", "m10001"), ("M1.singleton", "single")]:
    r = b("CSF3R", "Neutrophils", mask)
    N[f"csf3r_neut_{k}_beta"] = round(r.beta, 3)
    N[f"csf3r_neut_{k}_p"] = p2(r.p)
    N[f"csf3r_neut_{k}_se"] = round(r.se, 2)
    N[f"csf3r_{k}_aaf_pct"] = round(100 * r.aaf, 3)
# other receptors (Backman, M1.1)
for gene, trait, k in [("CSF1R", "Monocytes", "csf1r_mono"), ("CSF1R", "Eosinophils", "csf1r_eos"),
                       ("CSF1R", "Neutrophils", "csf1r_neut"), ("MPL", "Platelets", "mpl_plt"),
                       ("EPOR", "RBC", "epor_rbc"), ("FLT3", "Monocytes", "flt3_mono"),
                       ("CSF2RB", "Eosinophils", "csf2rb_eos"), ("IL5RA", "Eosinophils", "il5ra_eos"),
                       ("CSF3", "Neutrophils", "csf3_neut")]:
    r = b(gene, trait, "M1.1")
    N[f"{k}_beta"] = round(r.beta, 3)
    N[f"{k}_p"] = p2(r.p)
N["csf1r_m11_aaf_pct"] = round(100 * b("CSF1R", "Monocytes", "M1.1").aaf, 4)


# --- AstraZeneca PheWAS (UK Biobank 500K genomes), ptv collapsing model ---
def a(gene, phen, model="ptv"):
    x = az[(az.gene == gene) & (az.phenotype == phen) & (az.model == model)]
    assert len(x) == 1, (gene, phen, model, len(x))
    return x.iloc[0]


for gene, phen, k in [("CSF3R", "Neutrophils", "az_csf3r_neut"), ("CSF3R", "CSF3", "az_csf3r_gcsf"),
                      ("CSF3R", "CSF3R", "az_csf3r_scsf3r"), ("CSF1R", "Monocytes", "az_csf1r_mono"),
                      ("CSF1R", "Monocyte %", "az_csf1r_monopct"), ("CSF1R", "CSF1", "az_csf1r_csf1"),
                      ("CSF1R", "CSF1R", "az_csf1r_csf1r"), ("CSF1R", "Eosinophils", "az_csf1r_eos"),
                      ("EPOR", "EPO", "az_epor_epo"), ("EPOR", "RBC", "az_epor_rbc"),
                      ("FLT3", "FLT3LG", "az_flt3_flt3lg"), ("FLT3", "Monocytes", "az_flt3_mono"),
                      ("MPL", "THPO", "az_mpl_thpo"), ("MPL", "Platelets", "az_mpl_plt")]:
    r = a(gene, phen)
    N[f"{k}_beta"] = round(r.beta, 2)
    N[f"{k}_se"] = round(r.se, 2)
    N[f"{k}_p"] = p2(r.p)
    N[f"{k}_n"] = int(r.n_carriers)
N["az_csf3r_neut_ntotal"] = int(a("CSF3R", "Neutrophils").n_total)
N["az_csf3r_gcsf_ntotal"] = int(a("CSF3R", "CSF3").n_total)
# synonymous control: no released association (P >= 0.1) for the lineage count or the ligand
syn = az[az.model == "syn"]
for gene, phens, k in [("CSF3R", ["Neutrophils", "CSF3"], "csf3r"), ("CSF1R", ["Monocytes", "CSF1"], "csf1r"),
                       ("MPL", ["Platelets", "THPO"], "mpl")]:
    hit = syn[(syn.gene == gene) & syn.phenotype.isin(phens)]
    N[f"az_syn_{k}_released"] = int(len(hit))
N["az_p_release_threshold"] = 0.1

# --- pQTL browser: single CSF3R stop-gain alleles ---
def v(protein, change):
    x = pq[(pq.gene == "CSF3R") & (pq.protein == protein) & (pq.protein_change == change) & (pq.model == "dominant")]
    assert len(x) == 1, (protein, change, len(x))
    return x.iloc[0]


for prot, pk in [("CSF3", "gcsf"), ("CSF3R", "scsf3r")]:
    for ch in ["Trp547Ter", "Gln114Ter"]:
        r = v(prot, ch)
        k = f"pq_{ch.lower()}_{pk}"
        N[f"{k}_beta"] = round(r.beta, 2)
        N[f"{k}_p"] = p2(r.p)
        N[f"pq_{ch.lower()}_maf_pct"] = round(100 * float(r.maf), 3)
col = pq[(pq.gene == "CSF3R") & (pq.protein == "CSF3") & (pq.analysis == "collapsing") & (pq.model == "ptv")].iloc[0]
N["pq_csf3r_ptv_gcsf_beta"] = round(col.beta, 2)
N["pq_csf3r_ptv_gcsf_p"] = p2(col.p)

# --- All of Us (pLoF burden, max MAF 0.1%, all ancestries) ---
def o(gene, trait, maf=0.001):
    x = aou[(aou.gene == gene) & (aou.trait == trait) & (aou.max_maf == maf)]
    assert len(x) == 1, (gene, trait, len(x))
    return x.iloc[0]


for gene, trait, k in [("CSF1R", "Monocyte %", "aou_csf1r_monopct"), ("CSF1R", "Monocytes", "aou_csf1r_mono"),
                       ("CSF1R", "Eosinophils", "aou_csf1r_eos"), ("CSF1R", "Neutrophils", "aou_csf1r_neut"),
                       ("MPL", "Platelets", "aou_mpl_plt"), ("CSF3R", "Neutrophils", "aou_csf3r_neut")]:
    r = o(gene, trait)
    N[f"{k}_p"] = p2(r.p_burden)
    N[f"{k}_mac"] = int(r.mac)
    N[f"{k}_dir"] = r.direction
N["aou_max_maf_pct"] = 0.1
N["aou_csf3r_mac_min"] = int(aou[(aou.gene == "CSF3R") & (aou.max_maf == 0.001)].mac.min())
N["aou_csf3r_mac_max"] = int(aou[(aou.gene == "CSF3R") & (aou.max_maf == 0.001)].mac.max())
# p.Trp547Ter alone in All of Us (single-variant test, neutrophil count, SD units)
av = pd.read_csv(RES / "aou_csf3r_variants.tsv", sep="\t")
r = av[av.hgvsp == "p.Trp547Ter"]
assert len(r) == 1, len(r)
r = r.iloc[0]
N["aou_trp547ter_neut_beta"] = round(r.beta, 2)
N["aou_trp547ter_neut_se"] = round(r.se, 2)
N["aou_trp547ter_neut_p"] = p2(r.p)
N["aou_trp547ter_neut_ac"] = int(r.association_ac)
N["az_csf3r_neut_se3"] = round(a("CSF3R", "Neutrophils").se, 3)

# ligand rises in every receptor tested (AstraZeneca ptv)
N["n_receptors_ligand_up"] = int(sum(N[f"az_{k}_beta"] > 0 for k in
                                     ["csf3r_gcsf", "csf1r_csf1", "epor_epo", "flt3_flt3lg", "mpl_thpo"]))
# lineage count (Fig. 1D y axis) rises for how many of the five receptors (AstraZeneca ptv)
N["n_receptors_count_up"] = int(sum(N[f"az_{k}_beta"] > 0 for k in
                                    ["csf3r_neut", "csf1r_mono", "epor_rbc", "flt3_mono", "mpl_plt"]))
N["ci_z"] = round(float(stats.norm.ppf(0.975)), 2)
(AN / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
