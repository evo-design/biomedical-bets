#!/usr/bin/env bash
# Download every public input used by analysis/tmprss6-carriers.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/tmprss6-carriers/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public summary statistics served by public web services; none needs a login or a data
# access agreement. About 5 MB in total.
#
#   bash analysis/tmprss6-carriers/fetch_data.sh
#
# Sources (see 00_fetch_api.py for every URL):
#   Genebass browser API (UK Biobank 394,841 exomes, Karczewski et al. 2022)   https://main.genebass.org/api/...
#   FinnGen R12 public summary statistics, D3_ANAEMIA_IRONDEF (read by tabix over HTTPS, TMPRSS6 rows only)
#     https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_D3_ANAEMIA_IRONDEF.gz
#   Ensembl REST (GRCh38 gene record; Variant Effect Predictor)                  https://rest.ensembl.org/...
#
# Needs Python 3 with the standard library and tabix from htslib (on PATH, or next to BB_PYTHON).
set -euo pipefail
A=analysis/tmprss6-carriers
PY="${BB_PYTHON:-python3}"
"$PY" "$A/00_fetch_api.py"
echo "fetch_data.sh: done"
