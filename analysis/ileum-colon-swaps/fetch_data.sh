#!/usr/bin/env bash
# Download the public files used by analysis/ileum-colon-swaps.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/ileum-colon-swaps
#   geo/GSE193677/   Mount Sinai Crohn's and Colitis Registry biopsy RNA-seq (Argmann et al. 2023): raw gene counts,
#                    the depositors' adjusted counts, the series matrix (sample labels), the series record in SOFT
#                    text form and the directory listings (file dates)
#   geo/GSE109142/   PROTECT treatment-naive paediatric ulcerative colitis rectal biopsies (Haberman et al. 2019):
#                    per-sample files (RAW.tar), series matrix, series record and listings
#   ref/             HGNC complete set (Ensembl gene ID to approved symbol)
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/ileum-colon-swaps/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/ileum-colon-swaps/fetch_data.sh   # only check that each URL answers
#
# The analysis used files downloaded on 25 December 2026 (UTC). GEO's directory listings then gave these dates:
# GSE193677_MSCCR_Biopsy_counts.txt.gz 2022-01-13 23:32, GSE193677_MSCCR_Biopsy_adjcounts.txt.gz 2022-01-13 23:31,
# GSE193677_series_matrix.txt.gz 2026-11-02 01:45 (GEO regenerates series matrices), GSE109142_RAW.tar 2018-11-28.
# 00_inputs.py records the SHA-256 of every file in results/input_sha256.tsv, so a later replacement shows up as a
# changed digest.
set -euo pipefail
DATA="${BB_DATA:-data}/ileum-colon-swaps"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
G1=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193677
G2=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109142
Q=https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# GSE193677 (MSCCR biopsies): raw counts (GRCh37.75 genes x 2,490 biopsies), adjusted counts, labels
get "$G1/suppl/GSE193677_MSCCR_Biopsy_counts.txt.gz"    "$DATA/geo/GSE193677/GSE193677_MSCCR_Biopsy_counts.txt.gz"
get "$G1/suppl/GSE193677_MSCCR_Biopsy_adjcounts.txt.gz" "$DATA/geo/GSE193677/GSE193677_MSCCR_Biopsy_adjcounts.txt.gz"
get "$G1/matrix/GSE193677_series_matrix.txt.gz"         "$DATA/geo/GSE193677/GSE193677_series_matrix.txt.gz"
get "$G1/suppl/"                                         "$DATA/geo/GSE193677/suppl_listing.html"
get "$G1/matrix/"                                        "$DATA/geo/GSE193677/matrix_listing.html"
get "$Q?acc=GSE193677&targ=self&form=text&view=brief"    "$DATA/geo/GSE193677/GSE193677_series.txt"

# GSE109142 (PROTECT rectal biopsies): per-sample files and labels
get "$G2/suppl/GSE109142_RAW.tar"                        "$DATA/geo/GSE109142/GSE109142_RAW.tar"
get "$G2/matrix/GSE109142_series_matrix.txt.gz"          "$DATA/geo/GSE109142/GSE109142_series_matrix.txt.gz"
get "$G2/suppl/"                                         "$DATA/geo/GSE109142/suppl_listing.html"
get "$Q?acc=GSE109142&targ=self&form=text&view=brief"    "$DATA/geo/GSE109142/GSE109142_series.txt"

# HGNC complete set (Ensembl gene ID -> approved symbol)
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" "$DATA/ref/hgnc_complete_set.txt"

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"
  [ "$FAILED" -eq 0 ]
  exit 0
fi
echo "done"
