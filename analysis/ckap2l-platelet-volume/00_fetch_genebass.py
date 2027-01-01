#!/usr/bin/env python3
"""Download the public Genebass results used by this analysis (called by fetch_data.sh).

Genebass (main.genebass.org; Karczewski et al. 2022, UK Biobank 394,841 exomes) serves, through its public web API:
  phewas/<ENSG>?burdenSet=<mask>              gene-burden results of the gene for every phenotype (4,528 rows) for the
                                              pLoF, missense|LC and synonymous masks
  gene/<ENSG>/variant-qc                      per-variant annotation and QC records (VEP consequence, LOFTEE, HGVS)
  gene/<ENSG>/gene-analysis-qc                per-mask carrier frequency and gene QC
  gene/<ENSG>/variant-associations/<id>       single-variant results of every variant in the gene for one phenotype
  gene/<ENSG>/analysis/<id>                   the gene's burden rows for one phenotype, with the variant ids in each mask
  top-associations/<mask>                     exome-wide gene-burden associations with P below about 1e-6 (if configured)
Files are written to DATA/<slug>/dl/genebass/; existing non-empty files are kept, so a second run downloads nothing.
"""
import urllib.parse

import config as C
from gb_common import MASKS, aid, fetch, mask_file

q = lambda s: urllib.parse.quote(s, safe="")
for m in MASKS:
    fetch(f"phewas/{C.ENSG}?burdenSet={q(m)}", f"phewas_{mask_file(m)}.json")
fetch(f"gene/{C.ENSG}/variant-qc", "variant_qc.json")
fetch(f"gene/{C.ENSG}/gene-analysis-qc", "gene_analysis_qc.json")
for code in C.VARIANT_TRAITS:
    fetch(f"gene/{C.ENSG}/variant-associations/{q(aid(code))}", f"varassoc_{aid(code)}.json")
    fetch(f"gene/{C.ENSG}/analysis/{q(aid(code))}", f"analysis_{aid(code)}.json")
for m in getattr(C, "TOP_MASKS", []):
    fetch(f"top-associations/{q(m)}", f"top_{mask_file(m)}.json")
print("00_fetch_genebass: done")
