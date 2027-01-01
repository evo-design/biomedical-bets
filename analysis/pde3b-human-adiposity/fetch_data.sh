#!/usr/bin/env bash
# Download every public input used by analysis/pde3b-human-adiposity (run from the repository root).
#
# Destination: ${BB_DATA:-data}/pde3b-human-adiposity/dl (see shared/paths.py). Existing non-empty files are kept,
# so a second run downloads nothing. Inputs (about 65 MB):
#   GWAS Catalog: Backman et al. 2021 UK Biobank exome gene-burden summary statistics for height, weight, fat-free
#                 mass, BMI, body fat percentage, IGF-1, triglycerides, and HDL cholesterol (md5-checked)
#   All of Us All-by-All API: PDE3B gene-burden PheWAS and the p.Arg783Ter variant PheWAS. The API is live and
#                 unversioned (the browser is built on participant data as of July 1, 2022); the copies used here
#                 were retrieved on December 27, 2026, with md5 sums
#                   aou_pde3b_gene_phewas.json    941a2aa3034f1c9e340a70bea5d14c75
#                   aou_r783x_phewas_exome.json   faa18b4780f4115f75b6a647883b282f
#                 (each response carries a query-time field, so a fresh download never matches these sums byte
#                 for byte; compare the association rows instead)
#   FinnGen R12 summary statistics (public bucket, remote tabix): p.Arg783Ter in BMI, weight, and height
#   IMPC Solr: Pde3b body composition results
#
#   bash analysis/pde3b-human-adiposity/fetch_data.sh
# Set BB_PYTHON to choose the interpreter (needs pysam for the remote tabix step).
set -euo pipefail
DATA="${BB_DATA:-data}"
"${BB_PYTHON:-python3}" -I analysis/pde3b-human-adiposity/fetch_api.py "$DATA/pde3b-human-adiposity/dl"
