#!/usr/bin/env python3
"""Protein-level check in CPTAC tumour and normal-adjacent tissue (LinkedOmics tables), reported without a threshold.

For six cohorts (lung adenocarcinoma, lung squamous, endometrial, ovarian, colon and pancreatic cancer) this step
  - lists the eIF2alpha (EIF2S1) phosphosites present in the phosphosite tables, to see whether the gate's input,
    serine 51 (S52 in UniProt numbering, which counts the initiator methionine), was measured;
  - takes tumour minus normal within patients for each of the ten ATF4 targets detected in both samples and averages
    these differences per patient (median paired difference, log2 units), and does the same for MKI67/TOP2A
    (proliferation) and total EIF2S1.
Writes results/cptac.tsv.
"""
import gzip
import re

import numpy as np
import pandas as pd

from common import ISR10, OWN, RESULTS

D = OWN / "cptac"
COH = {
    "LUAD": ("CPTAC-LUAD/HS_CPTAC_LUAD_proteome_ratio_NArm_TUMOR.cct", "CPTAC-LUAD/HS_CPTAC_LUAD_proteome_ratio_NArm_NORMAL.cct",
             "CPTAC-LUAD/HS_CPTAC_LUAD_phosphoproteome_ratio_norm_NArm_TUMOR.cct",
             "CPTAC-LUAD/HS_CPTAC_LUAD_phosphoproteome_ratio_norm_NArm_NORMAL.cct"),
    "LSCC": ("CPTAC-LSCC/HS_CPTAC_LSCC_2020_proteome_ratio_NArm_TUMOR.cct", "CPTAC-LSCC/HS_CPTAC_LSCC_2020_proteome_ratio_NArm_NORMAL.cct",
             "CPTAC-LSCC/HS_CPTAC_LSCC_2020_phospho_ratio_norm_NArm_TUMOR.cct",
             "CPTAC-LSCC/HS_CPTAC_LSCC_2020_phospho_ratio_norm_NArm_NORMAL.cct"),
    "UCEC": ("CPTAC-UCEC/HS_CPTAC_UCEC_Proteomics_TMT_gene_level_Tumor.cct", "CPTAC-UCEC/HS_CPTAC_UCEC_Proteomics_TMT_gene_level_Normal.cct",
             "CPTAC-UCEC/HS_CPTAC_UCEC_Phosphoproteomics_site_level_log2_Tumor.cct",
             "CPTAC-UCEC/HS_CPTAC_UCEC_Phosphoproteomics_site_level_log2_Normal.cct"),
    "OV": ("CPTAC-OV/HS_CPTAC_OV_proteome_gene_tumor.cct", "CPTAC-OV/HS_CPTAC_OV_proteome_gene_normal.cct",
           "CPTAC-OV/HS_CPTAC_OV_phosphoproteome_site_tumor.cct", "CPTAC-OV/HS_CPTAC_OV_phosphoproteome_site_normal.cct"),
    "COAD": ("CPTAC-COAD/Human__CPTAC_COAD__PNNL__Proteome__TMT__03_01_2017__BCM__Gene__PNNL_Tumor_TMT_UnsharedLogRatio.cct",
             "CPTAC-COAD/Human__CPTAC_COAD__PNNL__Proteome__TMT__03_01_2017__BCM__Gene__PNNL_Normal_TMT_UnsharedLogRatio.cct",
             "CPTAC-COAD/Human__CPTAC_COAD__PNNL__Phosphoproteome__TMT__03_01_2017__BCM__Site__Tumor_PNNL_TMT_LogRatio.cct.gz",
             "CPTAC-COAD/Human__CPTAC_COAD__PNNL__Phosphoproteome__TMT__03_01_2017__BCM__Site__Normal_PNNL_TMT_LogRatio.cct.gz"),
    "PDAC": ("CPTAC-PDAC/proteomics_gene_level_MD_abundance_tumor.cct", "CPTAC-PDAC/proteomics_gene_level_MD_abundance_normal.cct",
             "CPTAC-PDAC/phosphoproteomics_site_level_MD_abundance_tumor.cct",
             "CPTAC-PDAC/phosphoproteomics_site_level_MD_abundance_normal.cct"),
}
NAMES = {"LUAD": "Lung adenocarcinoma", "LSCC": "Lung squamous", "UCEC": "Endometrial", "OV": "Ovarian", "COAD": "Colon",
         "PDAC": "Pancreatic"}


def lines(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        for ln in f:
            if ln.strip():
                yield [c.strip().strip('"') for c in ln.rstrip("\n").split("\t")]


def norm_id(c):
    c = c.replace(".", "-")
    return c[:-1] if re.match(r"^\d\dCO\d+N$", c) else c


def proteome(path, genes):
    """Rows for the requested gene symbols as a genes x samples float table."""
    it = lines(D / path)
    hdr = next(it)
    rows = {}
    for p in it:
        if len(p) == len(hdr) + 1:       # header without a row-name column
            hdr = ["id"] + hdr
        if p[0] in genes:
            rows[p[0]] = [np.nan if v in ("NA", "", "NaN") else float(v) for v in p[1:]]
    cols = [norm_id(c) for c in hdr[1:]]
    return pd.DataFrame.from_dict(rows, orient="index", columns=cols)


def eif2s1_sites(path):
    sites = set()
    for p in lines(D / path):
        key = " ".join(p[:2])
        if "EIF2S1" in key or "NP_004085" in key:
            m = re.findall(r"([STY])(\d+)", p[0])
            if m:
                sites.add(m[-1][0] + m[-1][1])
    return sites


def paired(t, n, genes):
    g = [x for x in genes if x in t.index and x in n.index]
    ids = sorted(set(t.columns) & set(n.columns))
    # mean over the proteins detected in both samples of a patient of the tumour-minus-normal difference, so that
    # each pair compares the same proteins
    d = (t.loc[g, ids] - n.loc[g, ids]).mean(axis=0, skipna=True).dropna()
    return g, d


def main():
    rows = []
    want = set(ISR10) | {"MKI67", "TOP2A", "EIF2S1"}
    for coh, (pt, pn, ft, fn) in COH.items():
        t, n = proteome(pt, want), proteome(pn, want)
        sites = sorted(eif2s1_sites(ft) | eif2s1_sites(fn), key=lambda s: int(s[1:]))
        gi, di = paired(t, n, ISR10)
        gp, dp = paired(t, n, ["MKI67", "TOP2A"])
        ge, de = paired(t, n, ["EIF2S1"])
        rows.append(dict(cohort=coh, name=NAMES[coh], eif2s1_sites=",".join(sites),
                         s51_measured=any(s in ("S51", "S52") for s in sites),
                         isr_proteins=",".join(gi), n_isr_proteins=len(gi), n_pairs=len(di),
                         median_d_isr=float(di.median()), fold_isr=float(2 ** di.median()),
                         frac_tumour_higher=float((di > 0).mean()),
                         median_d_prolif=float(dp.median()), median_d_eif2s1=float(de.median()) if len(de) else np.nan))
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(RESULTS / "cptac.tsv", sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
