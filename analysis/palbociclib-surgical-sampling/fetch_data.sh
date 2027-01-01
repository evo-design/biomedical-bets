#!/usr/bin/env bash
# Download the public inputs of analysis/palbociclib-surgical-sampling. Run from the repository root:
#   bash analysis/palbociclib-surgical-sampling/fetch_data.sh
# Files that already exist and are non-empty are kept, so a second run downloads nothing.
#
# Destination (shared/paths.py): D = ${BB_DATA:-data}/palbociclib-surgical-sampling
#   D/geo/   GEO series matrices of POETIC (GSE105777, Illumina HT-12, GPL10558), the Edinburgh core-versus-excision
#            series (GSE76728, GPL10558), and NeoPalAna (GSE93204, Agilent two-color, GPL6480); the two platform
#            annotation files; and the STAR gene counts of the MCF7 samples of GSE295260 (cycling, day-21 palbociclib,
#            day-18 palbociclib plus fulvestrant, day-14 doxorubicin), listed in the series' filelist.txt.
#   D/ref/   MSigDB hallmark gene sets v2025.1 (symbols) and the HGNC complete set (Ensembl-to-symbol map for the
#            MCF7 counts).
# The analysis used the files with the SHA-256 values in 01_scores.py, pulled from GEO and MSigDB on 2026-12-25. The
# HGNC complete set is the dated monthly archive of 2026-12-04, which does not change.
set -euo pipefail
DATA="${BB_DATA:-data}"
D="$DATA/palbociclib-surgical-sampling"
GEO=https://ftp.ncbi.nlm.nih.gov/geo

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 --max-time 900 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

get "$GEO/series/GSE105nnn/GSE105777/matrix/GSE105777_series_matrix.txt.gz" "$D/geo/GSE105777_series_matrix.txt.gz"
get "$GEO/series/GSE76nnn/GSE76728/matrix/GSE76728_series_matrix.txt.gz"   "$D/geo/GSE76728_series_matrix.txt.gz"
get "$GEO/series/GSE93nnn/GSE93204/matrix/GSE93204_series_matrix.txt.gz"   "$D/geo/GSE93204_series_matrix.txt.gz"
get "$GEO/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz"            "$D/geo/GPL10558.annot.gz"
get "$GEO/platforms/GPL6nnn/GPL6480/annot/GPL6480.annot.gz"               "$D/geo/GPL6480.annot.gz"
get "$GEO/series/GSE295nnn/GSE295260/suppl/filelist.txt"                  "$D/geo/filelist.txt"
grep MCF7_HS "$D/geo/filelist.txt" | cut -f2 | sort | while read -r f; do
  gsm=${f%%_*}
  get "$GEO/samples/${gsm:0:7}nnn/$gsm/suppl/$f" "$D/geo/mcf7/$f"
done
get "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/h.all.v2025.1.Hs.symbols.gmt" \
    "$D/ref/h.all.v2025.1.Hs.symbols.gmt"
get "https://storage.googleapis.com/public-download-files/hgnc/archive/archive/monthly/tsv/hgnc_complete_set_2026-12-04.txt" \
    "$D/ref/hgnc_complete_set_2026-12-04.txt"
