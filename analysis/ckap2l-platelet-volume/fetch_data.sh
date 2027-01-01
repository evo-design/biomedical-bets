#!/usr/bin/env bash
# Download every public input of analysis/ckap2l-platelet-volume (about 10 MB).
#
# Destination follows shared/paths.py: ${BB_DATA:-data}/ckap2l-platelet-volume/dl/genebass/. Run from the repository
# root. Files that already exist and are non-empty are kept, so a second run downloads nothing.
#
# Source: the Genebass public web API (https://main.genebass.org/api/...), UK Biobank 394,841 exomes
# (Karczewski et al. 2022, Cell Genomics). No login or data access agreement is needed. See 00_fetch_genebass.py
# for every endpoint. Needs Python 3 with numpy and scipy (BB_PYTHON, default python3).
#
#   bash analysis/ckap2l-platelet-volume/fetch_data.sh
set -euo pipefail
A=analysis/ckap2l-platelet-volume
PY="${BB_PYTHON:-python3}"
"$PY" "$A/00_fetch_genebass.py"
echo "fetch_data.sh: done"
