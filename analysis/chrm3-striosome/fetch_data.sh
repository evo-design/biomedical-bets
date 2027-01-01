#!/usr/bin/env bash
# Download every public input used by analysis/chrm3-striosome.
#
# Destination: DL = ${BB_DATA:-data}/chrm3-striosome/dl. Run from the repository root. Files that already exist and are
# non-empty are skipped. All inputs are open access (GEO; Allen Brain Cell Atlas on AWS open data, no registration).
#
#   bash analysis/chrm3-striosome/fetch_data.sh                # download what is missing (about 26 GB)
#   CHECK_ONLY=1 bash analysis/chrm3-striosome/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/chrm3-striosome/dl"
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

GEO=https://ftp.ncbi.nlm.nih.gov/geo/series
# GSE225158 (Phan et al. 2024; caudate and putamen, 12 donors, author compartment labels). Read as the decompressed h5ad.
H=GSE225158_BU_OUD_Striatum_refined_all_SeuratObj_N22.h5ad
if [ "$CHECK_ONLY" = "1" ]; then
  get "$GEO/GSE225nnn/GSE225158/suppl/$H.gz" "$DL/geo/$H.gz"
elif [ ! -s "$DL/geo/$H" ]; then
  get "$GEO/GSE225nnn/GSE225158/suppl/$H.gz" "$DL/geo/$H.gz"
  gunzip -c "$DL/geo/$H.gz" > "$DL/geo/$H.part" && mv "$DL/geo/$H.part" "$DL/geo/$H"
else
  echo "have $DL/geo/$H"
fi
# GSE327450 (Linville et al. 2026; caudate and nucleus accumbens): the spiny-neuron Seurat object with author labels.
get "$GEO/GSE327nnn/GSE327450/suppl/GSE327450_MSN.rds" "$DL/geo/GSE327450_MSN.rds"
# GSE293075 (human caudate and putamen; no compartment labels, used with a marker rule)
for k in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz metadata.tsv.gz; do
  get "$GEO/GSE293nnn/GSE293075/suppl/GSE293075_human_caudate_putamen_$k" "$DL/geo/GSE293075_human_caudate_putamen_$k"
done

# SEA-AD caudate (Allen Brain Cell Atlas): single-nucleus RNA-seq with the taxonomy, and Xenium spatial data.
B=https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com
get "$B/expression_matrices/SEA-AD-CaH-10X/20260630/CaH-10X-raw.h5ad" "$DL/abc/SEA-AD-CaH-10X/CaH-10X-raw.h5ad"
get "$B/metadata/SEA-AD-CaH-10X/20260801/cell_metadata.csv" "$DL/abc/SEA-AD-CaH-10X/cell_metadata.csv"
get "$B/metadata/SEA-AD-CaH-taxonomy/20261201/cell_to_cluster_membership.csv" "$DL/abc/SEA-AD-CaH-taxonomy/cell_to_cluster_membership.csv"
get "$B/metadata/SEA-AD-CaH-taxonomy/20261201/cluster_to_cluster_annotation_membership.csv" "$DL/abc/SEA-AD-CaH-taxonomy/cluster_to_cluster_annotation_membership.csv"
get "$B/expression_matrices/SEA-AD-CaH-Xenium/20261201/CaH-Xenium-raw.h5ad" "$DL/abc/SEA-AD-CaH-Xenium/CaH-Xenium-raw.h5ad"
get "$B/metadata/SEA-AD-CaH-Xenium/20261201/cell_metadata.csv" "$DL/abc/SEA-AD-CaH-Xenium/cell_metadata.csv"
get "$B/metadata/SEA-AD-CaH-Xenium/20261201/mmc_results.csv" "$DL/abc/SEA-AD-CaH-Xenium/mmc_results.csv"

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"; [ "$FAILED" = "0" ]
fi
