#!/usr/bin/env bash
# Download the public inputs of analysis/fly-atlas-age-runs (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/fly-atlas-age-runs/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. The analysis used copies of GEO series GSE218661 (Aging Fly
# Cell Atlas, Lu et al. 2023, Science) downloaded on December 25, 2026; all files are open access.
#
#   GSE218661_series_matrix.txt.gz        per-sample metadata, including the "batch: AFCA_RUN1-4" field (4 kB)
#   GSE218661_adata_head_S_v1.0.h5ad.gz   head nuclei, log-normalized expression and cell metadata (560 MB)
#   GSE218661_adata_body_S_v1.0.h5ad.gz   body nuclei, the same (425 MB)
#
#   bash analysis/fly-atlas-age-runs/fetch_data.sh               # download what is missing (about 1 GB)
#   CHECK_ONLY=1 bash analysis/fly-atlas-age-runs/fetch_data.sh  # only check that every source answers
set -euo pipefail
DATA="${BB_DATA:-data}"
DL="$DATA/fly-atlas-age-runs/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218661
mkdir -p "$DL"

get() {  # get URL DEST
  local url="$1" dest="$2" code
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; return 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 7200 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

get "$GEO/matrix/GSE218661_series_matrix.txt.gz" "$DL/GSE218661_series_matrix.txt.gz"
for p in head body; do
  get "$GEO/suppl/GSE218661_adata_${p}_S_v1.0.h5ad.gz" "$DL/GSE218661_adata_${p}_S_v1.0.h5ad.gz"
done
