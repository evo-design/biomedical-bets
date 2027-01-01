#!/usr/bin/env bash
# Download every public input of analysis/parathyroid-1p32 into ${BB_DATA:-data}/parathyroid-1p32/.
#
# Run from the repository root. Existing non-empty files are kept, so a second run downloads nothing. Every input is
# public and needs no login or data access agreement:
#   Pan-UK Biobank (2021 flat files, GRCh37)      https://pan.ukbb.broadinstitute.org/  (s3://pan-ukb-us-east-1)
#     full calcium file (2.3 GB, genome-wide lead scan) and 1p32 region extracts (tabix) of 11 other phenotypes
#   FinnGen release 12 summary statistics         https://storage.googleapis.com/finngen-public-data-r12/  (tabix)
#   FinnGen PheWeb release 12 variant API         https://r12.finngen.fi/api/variant/1:51115799-C-T
#   GWAS Catalog harmonised summary statistics    http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/  (tabix)
#     Million Veteran Program (Verma et al. 2024), INTERVAL SomaScan PTH (Sun et al. 2018), BioVU phosphate
#     (Dennis et al. 2021), UK Biobank genomes E21 (2025); study metadata from the GWAS Catalog REST API v2
#   UK Biobank Olink plasma PTH (Loya et al. 2025, GCST90470372; 387 MB, md5-checked)
#   BioVU calcium, PTH and 25-hydroxyvitamin D (Dennis et al. 2021; GCST90012622, GCST90012708, GCST90012780)
#   ENCODE histone ChIP-seq peak files            https://www.encodeproject.org/
#   Human Protein Atlas 26.0 consensus tissue RNA https://v26.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip
#   GTEx v8 portal API (single-tissue eQTL/sQTL)  https://gtexportal.org/api/v2/
#   Ensembl REST pairwise LD (1000 Genomes phase 3, EUR and FIN) for the lead and its two proxies (00b_fetch_ld.py)
#   GENCODE v44 annotation                        https://www.gencodegenes.org/human/release_44.html
# Full local copies of the Pan-UKBB and FinnGen files may be placed (or linked) in ${BB_DATA:-data}/parathyroid-1p32/full/
# to avoid remote tabix; otherwise the public URLs are read directly. About 3.5 GB in total.
# Needs curl, gzip and tabix (htslib) on PATH, and Python 3 (BB_PYTHON, default python3).
set -euo pipefail
A=analysis/parathyroid-1p32
PY="${BB_PYTHON:-python3}"
"$PY" "$A/00_fetch.py"
"$PY" "$A/00b_fetch_ld.py"
echo "fetch_data.sh: done"
