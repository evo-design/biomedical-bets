#!/usr/bin/env bash
# Download every public input used by analysis/trim10-reticulocyte-direction.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/trim10-reticulocyte-direction/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public: an open-access article and summary statistics served by public web services; none
# needs a login or a data access agreement. About 15 MB in total.
#
#   bash analysis/trim10-reticulocyte-direction/fetch_data.sh
#
# Sources (see 00_fetch.py for every URL; all retrieved 25 December 2026):
#   Europe PMC full-text XML of Chen et al. 2025, Science Progress (PMC12696314), whose Table 2 is checked
#   AstraZeneca PheWAS Portal API (https://azphewas.com/api/...): TRIM10 gene-level (collapsing) results for
#     continuous traits, every model, UK Biobank dataset 6319c068-fd59-46d8-85ee-82d82482eb14, and the model list
#   Genebass browser API (UK Biobank 394,841 exomes)   https://main.genebass.org/api/...
#     pLoF gene-burden PheWAS of TRIM10; variant QC/annotation and single-variant results for UK Biobank fields
#     30260, 30250, 30240 and 30040
#   IMPC statistical results (Solr): hematology procedure, Trim10 knockout line
#   Ensembl REST (GRCh38): gene lookup of ENSG00000204613
#   FinnGen release 12 public lab-value GWAS, reticulocyte percentage (OMOP 3027945) and mean corpuscular volume
#     (OMOP 3024731), rows within 1 Mb of TRIM10 by remote tabix
#     https://storage.googleapis.com/finngen-public-data-r12/lab_values/summary_stats/finngen_R12_<id>.gz
#
# Needs Python 3 with pysam (remote tabix), numpy and pandas (BB_PYTHON, default python3).
set -euo pipefail
A=analysis/trim10-reticulocyte-direction
PY="${BB_PYTHON:-python3}"
"$PY" "$A/00_fetch.py"
echo "fetch_data.sh: done"
