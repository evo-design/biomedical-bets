#!/usr/bin/env bash
# Download every public input used by analysis/tmprss6-oral-iron.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/tmprss6-oral-iron/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are open-access summary statistics; none needs a login or a data access agreement. About 20 MB, mostly tabix indices.
#
#   bash analysis/tmprss6-oral-iron/fetch_data.sh
#
# Sources (see 00_fetch_api.py for every URL):
#   All of Us "All by All" public browser API (Curated Data Repository version 8)  https://allbyall.researchallofus.org/api/...
#   Pan-UK Biobank flat files and phenotype manifest (rows read by tabix over HTTPS)
#     https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/ and .../sumstats_release/phenotype_manifest.tsv.bgz
#   FinnGen release 12 summary statistics and manifest (rows read by tabix over HTTPS)
#     https://storage.googleapis.com/finngen-public-data-r12/summary_stats/
#
# Needs Python 3 with the standard library and tabix from htslib (on PATH, or next to BB_PYTHON).
set -euo pipefail
A=analysis/tmprss6-oral-iron
PY="${BB_PYTHON:-python3}"
"$PY" "$A/00_fetch_api.py"
echo "fetch_data.sh: done"
