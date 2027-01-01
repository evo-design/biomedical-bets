#!/usr/bin/env python3
"""Download the public Genebass results used by this analysis (called by fetch_data.sh).

Genebass (main.genebass.org; Karczewski et al. 2022, UK Biobank 394,841 exomes) serves, through its public web API:
  phewas/<ENSG>?burdenSet=<mask>              gene-burden results of the gene for every phenotype (4,528 rows) for the
                                              pLoF, missense|LC and synonymous masks
  gene/<ENSG>/variant-qc                      per-variant annotation and QC records (VEP consequence, LOFTEE, HGVS)
  gene/<ENSG>/gene-analysis-qc                per-mask carrier frequency and gene QC
  gene/<ENSG>/variant-associations/<id>       single-variant results of every variant in the gene for one phenotype
  gene/<ENSG>/analysis/<id>                   the gene's burden rows for one phenotype, with the variant ids in each mask
Ensembl GRCh37 REST (grch37.rest.ensembl.org): the gene's GRCh37 coordinates.
Ensembl REST (rest.ensembl.org): coding sequence (and, where configured, exon structure) of the canonical transcript.
Pan-UK Biobank (pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/): genome-wide summary statistics of the
  configured fields (GRCh37), read by remote tabix for the gene +- 1 Mb; the rows are saved as panukb_<field>_region.tsv.gz.
Files are written to DATA/<slug>/dl/genebass/; existing non-empty files are kept, so a second run downloads nothing.
"""
import urllib.parse

import config as C
import json

from gb_common import DL, MASKS, aid, fetch, fetch_json, fetch_panukb, mask_file

q = lambda s: urllib.parse.quote(s, safe="")
for m in MASKS:
    fetch(f"phewas/{C.ENSG}?burdenSet={q(m)}", f"phewas_{mask_file(m)}.json")
fetch(f"gene/{C.ENSG}/variant-qc", "variant_qc.json")
fetch(f"gene/{C.ENSG}/gene-analysis-qc", "gene_analysis_qc.json")
for code in C.VARIANT_TRAITS:
    fetch(f"gene/{C.ENSG}/variant-associations/{q(aid(code))}", f"varassoc_{aid(code)}.json")
    fetch(f"gene/{C.ENSG}/analysis/{q(aid(code))}", f"analysis_{aid(code)}.json")
if getattr(C, "ENSEMBL38_CDS", None):
    fetch_json(C.ENSEMBL38_CDS, "ensembl_canonical_cds.json")
if getattr(C, "ENSEMBL38_TX", None):
    fetch_json(C.ENSEMBL38_TX, "ensembl_canonical_transcript.json")
if getattr(C, "PANUKB_TRAITS", None):
    fetch_json(C.ENSEMBL37, "ensembl_grch37_gene.json")
    g = json.loads((DL / "ensembl_grch37_gene.json").read_text())
    for code in C.PANUKB_TRAITS:
        fetch_panukb(code, g["seq_region_name"], int(g["start"]), int(g["end"]))
print("00_fetch_genebass: done")
