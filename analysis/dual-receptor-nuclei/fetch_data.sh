#!/usr/bin/env bash
# Download every public input used by analysis/dual-receptor-nuclei.
#
# Destination: DL = ${BB_DATA:-data}/dual-receptor-nuclei/dl. Run from the repository root. Files that already exist
# and are non-empty are skipped. All inputs are open access (about 12 GB after decompression).
#
#   bash analysis/dual-receptor-nuclei/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/dual-receptor-nuclei/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/dual-receptor-nuclei/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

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
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo
# GSE225158 (Phan et al. 2024; 22 caudate and putamen samples from 12 donors): author cell-type labels, including
# D1/D2-Hybrid.
# The analysis reads the decompressed h5ad (8.8 GB).
H=GSE225158_BU_OUD_Striatum_refined_all_SeuratObj_N22.h5ad
if [ "$CHECK_ONLY" = "1" ]; then
  get "$GEO/series/GSE225nnn/GSE225158/suppl/$H.gz" "$DL/geo/$H.gz"
elif [ ! -s "$DL/geo/$H" ]; then
  get "$GEO/series/GSE225nnn/GSE225158/suppl/$H.gz" "$DL/geo/$H.gz"
  gunzip -c "$DL/geo/$H.gz" > "$DL/geo/$H.part" && mv "$DL/geo/$H.part" "$DL/geo/$H"
else
  echo "have $DL/geo/$H"
fi
# GSE293075 (Buyukkahraman et al. 2026; human caudate and putamen; author SPN annotation and doublet calls).
for k in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz metadata.tsv.gz; do
  get "$GEO/series/GSE293nnn/GSE293075/suppl/GSE293075_human_caudate_putamen_$k" "$DL/geo/GSE293075_human_caudate_putamen_$k"
done
# GSE161045 (Xu et al. 2023; putamen, 12 donors): per-sample 10x matrices, no cell-type labels.
get "$GEO/series/GSE161nnn/GSE161045/suppl/GSE161045_RAW.tar" "$DL/geo/GSE161045_RAW.tar"

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"; [ "$FAILED" = "0" ]
fi
