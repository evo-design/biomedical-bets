#!/usr/bin/env bash
# Download every public input used by analysis/gdap2-retromer.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/gdap2-retromer/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing (the analysis used copies downloaded on 26 December 2026). All inputs are open access; none needs a login or
# a data access agreement. About 51 MB in all.
#
#   bash analysis/gdap2-retromer/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/gdap2-retromer/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/gdap2-retromer/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [EXPECTED_BYTES]
  local url="$1" dest="$2" bytes="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then echo "size mismatch for $url" >&2; exit 1; fi
  mv "$dest.part" "$dest"
  sleep 0.5
}

PMC=https://pmc-oa-opendata.s3.amazonaws.com

# ---------------------------------------------- Daly et al. 2023, Nat Commun: VPS35 knockout and rescue in H4 cells
# Supplementary Data 1 (raw abundances) and 2 (normalized abundances, paired log2 fold changes, the authors' statistics,
# and RNA-seq statistics) for lysosome immunoprecipitates (LysoIP, 7 paired preparations) and whole cells (3).
# sha256 of Supplementary Data 2: e0185fd1... (as used for the numbers on the page)
get "$PMC/PMC10227043.1/41467_2023_38719_MOESM3_ESM.xlsx" "$DL/daly/41467_2023_38719_MOESM3_ESM.xlsx" 24462448
get "$PMC/PMC10227043.1/41467_2023_38719_MOESM4_ESM.xlsx" "$DL/daly/41467_2023_38719_MOESM4_ESM.xlsx" 22968525

# ---------------------------------------------- Pal et al. 2023: lysosome immunoprecipitation from wild-type and
# VPS35 D620N knock-in mouse embryonic fibroblasts (PRIDE PXD042502, DIA-NN protein-group matrix)
get "https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/11/PXD042502/20220110_MEFs_VPS35_D620N_LysoIP_OUTPUT.pg_matrix.tsv" \
    "$DL/pal/20220110_MEFs_VPS35_D620N_LysoIP_OUTPUT.pg_matrix.tsv" 3822937

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
