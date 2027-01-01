#!/usr/bin/env bash
# Download the public files used by analysis/pouch-ileum-copy.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/pouch-ileum-copy
#   geo/        GEO series GSE246987 supplementary files (merged counts and metadata, RAW.tar, file list) and the
#               series record in SOFT text form
#   geo/raw/    the 103 per-sample files unpacked from GSE246987_RAW.tar (RNA barcodes, features and matrices; T-cell
#               and B-cell receptor contig annotations)
#   paper/      Europe PMC record, full-text XML and supplementary bundle of the source paper (author manuscript
#               PMC11973979); its Figure 1 and Figure 3 images were used to transcribe the published cell counts and
#               Figure 3B means into published_values.tsv
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/pouch-ileum-copy/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/pouch-ileum-copy/fetch_data.sh   # only check that each URL answers
#
# The analysis used files downloaded on 25 December 2026 (UTC). GEO's directory listing then gave these
# last-modified dates: GSE246987_counts.txt.gz 2023-11-02, GSE246987_metadata.txt.gz 2023-11-03, GSE246987_RAW.tar
# and filelist.txt 2024-08-02. 00_inputs.py records the SHA-256 of every file in results/input_sha256.tsv, so a later
# replacement of any GEO file shows up as a changed digest.
set -euo pipefail
DATA="${BB_DATA:-data}/pouch-ileum-copy"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246987/suppl

get() {  # get URL DEST [CHECK_TIMEOUT_SECONDS]
  local url="$1" dest="$2" tmax="${3:-120}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time "$tmax" "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# GEO series GSE246987 (Cao et al. 2024): merged expression release, per-sample archive and file list
get "$GEO/GSE246987_counts.txt.gz"   "$DATA/geo/GSE246987_counts.txt.gz"
get "$GEO/GSE246987_metadata.txt.gz" "$DATA/geo/GSE246987_metadata.txt.gz"
get "$GEO/filelist.txt"              "$DATA/geo/filelist.txt"
get "$GEO/GSE246987_RAW.tar"         "$DATA/geo/GSE246987_RAW.tar"
get "$GEO/"                          "$DATA/geo/suppl_listing.html"
# Series and sample records (SOFT text): titles, characteristics and the series' last update date
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246987&targ=self&form=text&view=brief" "$DATA/geo/GSE246987_series.txt"
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246987&targ=gsm&form=text&view=brief" "$DATA/geo/GSE246987_samples.txt"

# Source paper, author manuscript in Europe PMC (PMID 39084267, PMC11973979)
get "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:39084267%20AND%20SRC:MED&resultType=core&format=json" "$DATA/paper/epmc_record.json"
get "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11973979/fullTextXML" "$DATA/paper/PMC11973979.xml"
# Europe PMC supplementary bundle of the author manuscript (figure images, including Figure 1 and Figure 3; about
# 11.6 MB). The endpoint assembles the zip on request and can be slow (minutes) before the first byte arrives.
get "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11973979/supplementaryFiles" "$DATA/paper/PMC11973979_supplementary.zip" 900

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"
  [ "$FAILED" -eq 0 ]
  exit 0
fi

# Unpack the per-sample archive (member names are fixed GEO file names; no paths, no ownership)
if [ ! -s "$DATA/geo/raw/.unpacked" ]; then
  mkdir -p "$DATA/geo/raw"
  tar -tf "$DATA/geo/GSE246987_RAW.tar" | sort > "$DATA/geo/raw_tar_members.txt"
  if grep -qE '(^/|\.\./|/)' "$DATA/geo/raw_tar_members.txt"; then echo "unexpected member path in RAW.tar" >&2; exit 1; fi
  tar -xf "$DATA/geo/GSE246987_RAW.tar" -C "$DATA/geo/raw" --no-same-owner --no-same-permissions
  wc -l < "$DATA/geo/raw_tar_members.txt" > "$DATA/geo/raw/.unpacked"
fi
echo "done"
