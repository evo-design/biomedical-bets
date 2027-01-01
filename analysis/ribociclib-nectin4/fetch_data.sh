#!/usr/bin/env bash
# Download every public input used by analysis/ribociclib-nectin4.
#
# Destination follows shared/paths.py: DL = ${BB_DATA:-data}/ribociclib-nectin4/dl
# Run from the repository root. Files that already exist and are non-empty are skipped; a file downloaded here is
# checked against the SHA-256 recorded below. All inputs are open access (GEO and PubMed Central open access).
#
#   bash analysis/ribociclib-nectin4/fetch_data.sh              # download what is missing (about 0.95 GB)
#   CHECK_ONLY=1 bash analysis/ribociclib-nectin4/fetch_data.sh # only check that every URL answers
#   VERIFY=1 bash analysis/ribociclib-nectin4/fetch_data.sh     # also re-check the hashes of files already present
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/ribociclib-nectin4/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
VERIFY="${VERIFY:-0}"
FAILED=0

check_hash() {  # check_hash FILE SHA256
  local got
  got=$(sha256sum "$1" | cut -d' ' -f1)
  if [ "$got" != "$2" ]; then echo "SHA-256 mismatch for $1: $got (expected $2)" >&2; exit 1; fi
}

get() {  # get URL DEST SHA256
  local url="$1" dest="$2" sha="$3"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then
    echo "have $dest"
    if [ "$VERIFY" = "1" ]; then check_hash "$dest" "$sha"; fi
    return 0
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  check_hash "$dest.part" "$sha"
  mv "$dest.part" "$dest"
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo

# ------------------------------------------------ FELINE trial (NCT02712723), single-nucleus RNA-seq, two patient series
# Series 1: Griffiths et al. 2021, Nature Cancer (GSE158724, 10x malignant nuclei).
get "$GEO/series/GSE158nnn/GSE158724/suppl/GSE158724_10x.counts.txt.gz" "$DL/geo/GSE158724_10x.counts.txt.gz" \
    cabdf2f111c6014513b31c9d422ef0bf10fd1d9ed7eb4e64f41a6ff595aefa1f
get "$GEO/series/GSE158nnn/GSE158724/suppl/GSE158724_10x.cell_types.txt.gz" "$DL/geo/GSE158724_10x.cell_types.txt.gz" \
    8a3bb3b47ae6f45c56eb2701550ae04a1ef7b9ab0663fd37e272f10edd68f160
get "$GEO/series/GSE158nnn/GSE158724/matrix/GSE158724-GPL24676_series_matrix.txt.gz" \
    "$DL/geo/GSE158724-GPL24676_series_matrix.txt.gz" 0472775519b7739776b3dff52c0e4d468a8531f78ae8ddec02051c4a8929bba0
# Series 2: Griffiths et al. 2025, Nature Communications (GSE211434, all annotated cell types).
get "$GEO/series/GSE211nnn/GSE211434/suppl/GSE211434_counts.txt.gz" "$DL/geo/GSE211434_counts.txt.gz" \
    458cfb7bba95d766470c40fa7c70e1232d602217483ffc21930fe602e71f918a
get "$GEO/series/GSE211nnn/GSE211434/suppl/GSE211434_cell_types.txt.gz" "$DL/geo/GSE211434_cell_types.txt.gz" \
    7d1d0e05683ee9bb2bb79011a0bdbe03daecde4c0be9197fbaff74329367e51d
get "$GEO/series/GSE211nnn/GSE211434/matrix/GSE211434_series_matrix.txt.gz" "$DL/geo/GSE211434_series_matrix.txt.gz" \
    edf0b43d319fa10aa7e0f96c86e4336a7e7cd10009f71b703bfe0208649d3d6e

# ------------------------------------------------ POETIC paired biopsies, aromatase inhibitor vs no treatment (GSE105777)
get "$GEO/series/GSE105nnn/GSE105777/matrix/GSE105777_series_matrix.txt.gz" "$DL/geo/GSE105777_series_matrix.txt.gz" \
    5b8c839abe5891c323141947ae1bf3a589b99c334b0546279dc2dd391c967f39
get "$GEO/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz" "$DL/geo/GPL10558.annot.gz" \
    c914fdbe1130906ce3b9c97f5a75280591c89c617c168fb687c641f683e76b45

# ------------------------------------------------ NeoPalAna paired biopsies, palbociclib added to anastrozole (GSE93204)
get "$GEO/series/GSE93nnn/GSE93204/matrix/GSE93204_series_matrix.txt.gz" "$DL/geo/GSE93204_series_matrix.txt.gz" \
    158c07898de101c71b0b3a429721bcc81bbd9d5122d44a12aa2673972bf72aae
get "$GEO/platforms/GPL6nnn/GPL6480/annot/GPL6480.annot.gz" "$DL/geo/GPL6480.annot.gz" \
    aacec81b2d95f183f0827b43e769388a92917811b81920c13ecc8fe148c5a3ab

# ------------------------------------------------ MCF-7 xenografts treated with CDK4/6 inhibitors (Hafner et al. 2019, GSE124854)
get "$GEO/series/GSE124nnn/GSE124854/suppl/GSE124854_combined_counts.csv.gz" "$DL/geo/GSE124854_combined_counts.csv.gz" \
    a1d308bb50967e4ebe8209b33bdd02d60d9e31de79636f402333afe045d8a50c
get "$GEO/series/GSE124nnn/GSE124854/matrix/GSE124854_series_matrix.txt.gz" "$DL/geo/GSE124854_series_matrix.txt.gz" \
    5a9572874ae862e01793b42b5f19298ae3bb1b141e25930115327aa93e77b2f3

# ------------------------------------------------ 72-target ADC panel (Borremans et al. 2025, Supplementary Data 2)
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC12852894.1/41467_2025_67840_MOESM4_ESM.xlsx" \
    "$DL/borremans2025/41467_2025_67840_MOESM4_ESM.xlsx" 17a12c867dea7532354a5daf8e9ad5937e754f3876a9ed5e4f76bec64dc82bf4

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
