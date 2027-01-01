#!/usr/bin/env bash
# Download the public files used by analysis/lining-score-response.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/lining-score-response
#   geo/GSE198520/  rheumatoid synovium before and 12 weeks after TNF blockade (46 patients): the submitters' deposited
#                   count matrix, the counts NCBI computed from the same reads, and the series matrix (titles, EULAR
#                   response status, drug)
#   geo/GSE21537/   synovial biopsies before infliximab with EULAR response at week 16 (series matrix, GPL7768 values)
#   geo/GSE47726/   synovial biopsies before anti-TNF treatment, responders and non-responders (series matrix, GPL8234)
#   gpl/            GPL7768 and GPL8234 family SOFT files (probe to gene symbol)
#   ref/            NCBI gene_info (Gene ID to symbol)
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/lining-score-response/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/lining-score-response/fetch_data.sh   # only check that each URL answers
#
# The analysis used files downloaded on 25 December 2026 (UTC); 01_gse198520.py records the SHA-256 of every input in
# results/input_sha256.tsv. NCBI regenerates gene_info daily; the copy used is dated 25 December 2026.
set -euo pipefail
DATA="${BB_DATA:-data}/lining-score-response"
CHECK_ONLY="${CHECK_ONLY:-0}"
S=https://ftp.ncbi.nlm.nih.gov/geo/series
P=https://ftp.ncbi.nlm.nih.gov/geo/platforms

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
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

get "$S/GSE198nnn/GSE198520/suppl/GSE198520_Raw_gene_count_matrix.txt.gz" "$DATA/geo/GSE198520/GSE198520_Raw_gene_count_matrix.txt.gz"
get "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE198520&format=file&file=GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz" \
    "$DATA/geo/GSE198520/GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz"
get "$S/GSE198nnn/GSE198520/matrix/GSE198520_series_matrix.txt.gz" "$DATA/geo/GSE198520/GSE198520_series_matrix.txt.gz"
get "$S/GSE21nnn/GSE21537/matrix/GSE21537_series_matrix.txt.gz"    "$DATA/geo/GSE21537/GSE21537_series_matrix.txt.gz"
get "$S/GSE47nnn/GSE47726/matrix/GSE47726_series_matrix.txt.gz"    "$DATA/geo/GSE47726/GSE47726_series_matrix.txt.gz"
get "$P/GPL7nnn/GPL7768/soft/GPL7768_family.soft.gz"                "$DATA/gpl/GPL7768_family.soft.gz"
get "$P/GPL8nnn/GPL8234/soft/GPL8234_family.soft.gz"                "$DATA/gpl/GPL8234_family.soft.gz"
get "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz" "$DATA/ref/Homo_sapiens.gene_info.gz"
echo "fetch_data.sh done"
