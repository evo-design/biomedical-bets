#!/usr/bin/env bash
# Download every public input used by analysis/r3hdm4-reticulocytes.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/r3hdm4-reticulocytes/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public summary statistics served by public web services; none needs a login or a data
# access agreement. About 7 MB in total.
#
#   bash analysis/r3hdm4-reticulocytes/fetch_data.sh
#
# Sources (see 00_fetch.py for every URL):
#   Genebass browser API (UK Biobank 394,841 exomes)   https://main.genebass.org/api/...
#     pLoF gene-burden PheWAS of R3HDM4, ANK1 and SPTB; R3HDM4 variant QC/annotation and single-variant results for
#     UK Biobank fields 30240, 30280 and 30290 (retrieved 25 December 2026)
#   FinnGen release 12 public lab-value GWAS, reticulocytes (OMOP 3027945), rows inside R3HDM4 by remote tabix
#     https://storage.googleapis.com/finngen-public-data-r12/lab_values/summary_stats/finngen_R12_3027945.gz
#   Ensembl REST (GRCh38): gene lookup of ENSG00000198858 and VEP consequences of the FinnGen variants
#
# Needs Python 3 with pysam (remote tabix), numpy and pandas (BB_PYTHON, default python3).
set -euo pipefail
A=analysis/r3hdm4-reticulocytes
PY="${BB_PYTHON:-python3}"
"$PY" "$A/00_fetch.py"
echo "fetch_data.sh: done"
