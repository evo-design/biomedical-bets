#!/usr/bin/env bash
# Download every public input used by analysis/y-loss-normal-tissue.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/y-loss-normal-tissue/dl
# Run from the repository root. Files that already exist and are non-empty are skipped.
# All inputs are open access (CELLxGENE Census, CC BY 4.0); none needs a login or a data access agreement.
#
# The three single-cell datasets are the source h5ad files of the CELLxGENE Census long-term-support release
# 2023-12-15, named by CELLxGENE dataset ID. They hold raw UMI counts in raw/X.
#   b07fb54c  Esophagus Epithelium (Madissoon et al. 2019)                 0.74 GB
#   53d208b0  Tabula Sapiens - All Cells (Tabula Sapiens Consortium 2022)  10.0 GB
#   5ce42b38  colon epithelial                                              0.63 GB
#
# If a local mirror of these files exists, set CELLXGENE_CACHE to its directory and the script links the files
# instead of downloading them (the byte size is checked against the release either way).
#
#   bash analysis/y-loss-normal-tissue/fetch_data.sh                # download what is missing (about 11.4 GB)
#   CHECK_ONLY=1 bash analysis/y-loss-normal-tissue/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/y-loss-normal-tissue/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
CACHE="${CELLXGENE_CACHE:-}"
CENSUS=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads

get() {  # get DATASET_ID SIZE
  local id="$1" size="$2" url="$CENSUS/$1.h5ad" dest="$DL/$1.h5ad"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; return 1 ;; esac
    return 0
  fi
  mkdir -p "$DL"
  if [ ! -s "$dest" ]; then
    if [ -n "$CACHE" ] && [ -s "$CACHE/$id.h5ad" ]; then
      echo "link $CACHE/$id.h5ad -> $dest"
      ln -s "$CACHE/$id.h5ad" "$dest"
    else
      echo "get  $url -> $dest"
      curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
      mv "$dest.part" "$dest"
    fi
  else
    echo "have $dest"
  fi
  local have
  have=$(stat -L -c %s "$dest")
  if [ "$have" != "$size" ]; then
    echo "size mismatch for $dest: $have bytes, expected $size (Census 2023-12-15)" >&2
    return 1
  fi
}

get b07fb54c-d7ad-4995-8bb0-8f3d8611cabe 743822345
get 53d208b0-2cfd-4366-9866-c3c6114081bc 10023120417
get 5ce42b38-d867-487f-9b40-e8bb00b21d0b 625909378
echo "fetch_data.sh: done"
