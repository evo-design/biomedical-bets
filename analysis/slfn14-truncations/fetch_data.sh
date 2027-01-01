#!/usr/bin/env bash
# Download every public input of analysis/slfn14-truncations (about 15 MB, plus three Pan-UK Biobank index files).
#
# Destination follows shared/paths.py: ${BB_DATA:-data}/slfn14-truncations/dl/genebass/. Run from the repository
# root. Files that already exist and are non-empty are kept, so a second run downloads nothing.
#
# Source: the Genebass public web API (https://main.genebass.org/api/...), UK Biobank 394,841 exomes
# (Karczewski et al. 2022, Cell Genomics); Ensembl REST (GRCh37 gene record; canonical transcript exons and coding
# sequence); Pan-UK Biobank summary statistics for platelet distribution width, mean platelet volume and reticulocyte percentage
# (https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/, GRCh37), read by remote tabix for the gene +- 1 Mb.
# No login or data access agreement is needed. See 00_fetch_genebass.py for every endpoint. Needs Python 3 with numpy,
# scipy and pysam (BB_PYTHON, default python3).
#
#   bash analysis/slfn14-truncations/fetch_data.sh
set -euo pipefail
A=analysis/slfn14-truncations
PY="${BB_PYTHON:-python3}"
"$PY" "$A/00_fetch_genebass.py"
echo "fetch_data.sh: done"
