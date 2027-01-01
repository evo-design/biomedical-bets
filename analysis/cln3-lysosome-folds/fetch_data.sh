#!/usr/bin/env bash
# Download the public inputs of analysis/cln3-lysosome-folds. Run from the repository root:
#   bash analysis/cln3-lysosome-folds/fetch_data.sh
# Files that already exist and are non-empty are kept, so a second run downloads nothing.
#
# Destination (shared/paths.py): D = ${BB_DATA:-data}/cln3-lysosome-folds
#   D/src/  the article (Saarela et al. 2025, J Clin Invest 135(4):e183592, PMC11827837) from the PubMed
#           Central open-access bucket: full-text PDF, JATS XML, the Figure 6 source-data workbook (supplement s133,
#           sheet Fig6C), and the Figure 6 image (g129). Only version PMC11827837.1 exists in the bucket.
#   D/zenodo/ the quantification workbook and README of the authors' Zenodo deposit 14827155 (see the end).
#   D/meta/ records used to check for corrections: the Crossref work record of the DOI and the bucket listing of
#           every version of the PMC article.
# The analysis used the files with the SHA-256 values in 01_audit.py (workbook, PDF, XML), all pulled on
# 2026-12-25. The Crossref record and bucket listing change over time; those used here were pulled on 2026-12-25.
set -euo pipefail
DATA="${BB_DATA:-data}"
D="$DATA/cln3-lysosome-folds"
B=https://pmc-oa-opendata.s3.amazonaws.com/PMC11827837.1

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 --max-time 600 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

get "$B/jci-135-183592-s133.xlsx" "$D/src/jci-135-183592-s133.xlsx"
get "$B/PMC11827837.1.pdf"        "$D/src/PMC11827837.1.pdf"
get "$B/PMC11827837.1.xml"        "$D/src/PMC11827837.1.xml"
get "$B/jci-135-183592-g129.jpg"  "$D/src/jci-135-183592-g129.jpg"
get "https://api.crossref.org/works/10.1172/JCI183592" "$D/meta/crossref_JCI183592.json"
get "https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC11827837" "$D/meta/pmc_bucket_listing.xml"
# The authors' Zenodo deposit (record 14827155): its quantification workbook repeats the metabolite values (sheet
# Fig4C, the preprint's figure number) and is checked for participant identifiers; README lists the deposit.
Z=https://zenodo.org/api/records/14827155/files
get "$Z/Quantifications_Saarela_et_al.xlsx/content" "$D/zenodo/Quantifications_Saarela_et_al.xlsx"
get "$Z/README.txt/content"                         "$D/zenodo/README.txt"
