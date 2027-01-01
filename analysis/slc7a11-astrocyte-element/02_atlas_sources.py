#!/usr/bin/env python3
"""List the public studies behind the atlas populations used here (results/atlas_sources.tsv).

For every source study family with a population in one of the groups (results/populations.tsv), count populations
per group and add an accession link (GEO, ArrayExpress, ENCODE, CELLxGENE) where the family name is an accession, or
the public landing page of the data release for the four families whose names are not accessions (LANDING).
"""
import re

import pandas as pd

import groups as G


# Families whose names are not accessions: public data releases (and the paper, where one describes the release).
LANDING = {
    # ENCODE single-nucleus ATAC-seq experiments from the Snyder lab (released experiments; portal search).
    "ENCODE_Snyder_snATAC": "https://www.encodeproject.org/search/?type=Experiment&assay_title=snATAC-seq"
                            "&lab.title=Michael+Snyder%2C+Stanford",
    # Human skeletal muscle ageing atlas (Lai et al. 2024, Nature): snATAC-seq fragments in NGDC OMIX.
    "HMA2024": "https://ngdc.cncb.ac.cn/omix/release/OMIX004305; https://ngdc.cncb.ac.cn/omix/release/OMIX006021; "
               "https://doi.org/10.1038/s41586-024-07348-6",
    # Human Pancreas Analysis Program snATAC-seq, as distributed through PanKBase.
    "PanKBase_HPAP_snATAC_v1": "https://hpap.pmacs.upenn.edu/; https://pankbase.org/",
    # TCGA single-cell ATAC-seq publication page at the NCI Genomic Data Commons.
    "TCGA-ATAC-Seq-2024": "https://gdc.cancer.gov/about-data/publications/TCGA-ATAC-Seq-2024",
}


def link(fam: str) -> str:
    if fam in LANDING:
        return LANDING[fam]
    if re.fullmatch(r"GSE\d+", fam):
        return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={fam}"
    if fam.startswith("E-MTAB-"):
        return f"https://www.ebi.ac.uk/biostudies/arrayexpress/studies/{fam}"
    if fam.startswith("ENCSR"):
        return f"https://www.encodeproject.org/experiments/{fam}/"
    if fam.startswith("cxg_"):
        return f"https://cellxgene.cziscience.com/e/{fam[4:]}.cxg/"
    return ""


def main():
    p = pd.read_csv(G.RESULTS / "populations.tsv", sep="\t", usecols=["family", "group"])
    tab = p.groupby(["family", "group"]).size().unstack(fill_value=0)
    tab.insert(0, "accession_link", [link(f) for f in tab.index])
    tab = tab.reset_index().sort_values("family")
    tab.to_csv(G.RESULTS / "atlas_sources.tsv", sep="\t", index=False)
    print(f"{len(tab)} study families")


if __name__ == "__main__":
    main()
