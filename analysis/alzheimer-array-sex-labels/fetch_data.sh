#!/usr/bin/env bash
# Download the public files used by analysis/alzheimer-array-sex-labels.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/alzheimer-array-sex-labels
#   geo/GSE48350_series_matrix.txt.gz   GC-RMA expression of 253 Affymetrix HG-U133 Plus 2.0 arrays (hippocampus,
#                                       entorhinal cortex, superior frontal gyrus, postcentral gyrus) from Alzheimer's
#                                       disease and control brains, with deposited sex, age, and sample titles
#   geo/GSE48350_series.txt             the GEO series record (submission and last-update dates)
#   geo/GPL570.annot.gz                 GPL570 probe annotation (gene symbols, chromosomes)
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/alzheimer-array-sex-labels/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/alzheimer-array-sex-labels/fetch_data.sh   # only check that each URL answers
#
# The analysis used files downloaded on December 27, 2026; 01_calls.py records their SHA-256 in
# results/input_sha256.tsv and the series' last-update date in results/geo_record.tsv.
set -euo pipefail
DATA="${BB_DATA:-data}/alzheimer-array-sex-labels"
CHECK_ONLY="${CHECK_ONLY:-0}"
G=https://ftp.ncbi.nlm.nih.gov/geo

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 4 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

get "$G/series/GSE48nnn/GSE48350/matrix/GSE48350_series_matrix.txt.gz" "$DATA/geo/GSE48350_series_matrix.txt.gz"
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48350&targ=self&form=text&view=brief" "$DATA/geo/GSE48350_series.txt"
get "$G/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz" "$DATA/geo/GPL570.annot.gz"
echo "fetch_data.sh done"
