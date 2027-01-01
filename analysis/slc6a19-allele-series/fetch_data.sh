#!/usr/bin/env bash
# Download every public input used by analysis/slc6a19-allele-series.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/slc6a19-allele-series/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public summary statistics served by public web APIs; none needs a login or a data access
# agreement. About 450 MB in total (most of it the full per-variant PheWAS records from All of Us).
#
#   bash analysis/slc6a19-allele-series/fetch_data.sh
#
# Sources (see 00_fetch_api.py for every URL):
#   All of Us "All by All" public browser API   https://allbyall.researchallofus.org/api/...
#     (public summary statistics from the All of Us Curated Data Repository version 8, February 2025 data release,
#      loaded into the browser on 13 March 2026; no All of Us Controlled Tier or individual-level data are used)
#   Genebass browser API (UK Biobank exomes)    https://main.genebass.org/api/...
#   Ensembl REST (1000 Genomes phase 3 LD)      https://rest.ensembl.org/ld/human/pairwise/...
#
# Needs Python 3 with the standard library only (BB_PYTHON, default python3).
set -euo pipefail
A=analysis/slc6a19-allele-series
PY="${BB_PYTHON:-python3}"
"$PY" "$A/00_fetch_api.py"
echo "fetch_data.sh: done"
