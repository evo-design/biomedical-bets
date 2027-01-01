#!/usr/bin/env bash
# Download every public input of the dlk1-human-beta analysis. Run from the repository root:
#   bash analysis/dlk1-human-beta/fetch_data.sh                 # download what is missing (about 7.6 GB)
#   CHECK_ONLY=1 bash analysis/dlk1-human-beta/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/dlk1-human-beta/. Existing non-empty files (or symlinks to identical copies) are
# kept, so a second run downloads nothing. All inputs are open access.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/dlk1-human-beta"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"/{baron,qiu2017,cellxgene,hpa,ctgov}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# --- Baron et al. 2016 human and mouse pancreas inDrop single-cell UMI matrices (GEO GSE84133) ---
get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE84nnn/GSE84133/suppl/GSE84133_RAW.tar" \
    "$DL/baron/GSE84133_RAW.tar"

# --- Qiu et al. 2017 FACS-sorted mouse beta and alpha cell full-length RNA-seq (GEO GSE87375) ---
get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87375/suppl/GSE87375_Single_Cell_RNA-seq_Gene_Read_Count.txt.gz" \
    "$DL/qiu2017/GSE87375_Single_Cell_RNA-seq_Gene_Read_Count.txt.gz"

# --- Tritschler et al. 2022 human pancreatic islets (CELLxGENE Census 2023-12-15 source h5ad, 26,474 cells) ---
get "https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads/3294d050-6eeb-4a00-b24c-71aacc9b777f.h5ad" \
    "$DL/cellxgene/tritschler_2022_human_islets.h5ad"

# --- Hrovatin et al. 2023 mouse pancreatic islet atlas (CELLxGENE Census 2023-12-15 source h5ad, 301,796 cells) ---
get "https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads/49e4ffcc-5444-406d-bdee-577127404ba8.h5ad" \
    "$DL/cellxgene/hrovatin_2023_mouse_islets.h5ad"

# --- Bandesh et al. 2026 T2D48 human beta-cell atlas (CELLxGENE Discover version faacd98e, 99,029 beta cells) ---
get "https://datasets.cellxgene.cziscience.com/faacd98e-af54-459d-8a7a-74427766bc81.h5ad" \
    "$DL/cellxgene/t2d48_2026_human_beta.h5ad"

# --- Human Protein Atlas release 26 single-cell RNA and normal-tissue immunohistochemistry ---
# (versioned archive site, so a later release does not replace them; MD5 checked below)
get "https://v26.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip" \
    "$DL/hpa/rna_single_cell_type.tsv.zip"
get "https://v26.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip" \
    "$DL/hpa/normal_ihc_data.tsv.zip"

# --- ClinicalTrials.gov API v2 records of the three DLK1-directed trials ---
# Records change when sponsors update them; the copies are kept after the first retrieval (December 28, 2026),
# so a re-run searches the same snapshot. Delete them to search the current records.
for nct in NCT06041516 NCT06005740 NCT06636435; do
  get "https://clinicaltrials.gov/api/v2/studies/$nct" "$DL/ctgov/$nct.json"
done

if [ "$CHECK_ONLY" != "1" ]; then
  check_md5() {  # stop if an HPA table differs from the release 26 copy used for the page
    local got
    got=$(md5sum "$1" | cut -d' ' -f1)
    if [ "$got" != "$2" ]; then echo "MD5 mismatch for $1: $got (expected $2, release 26)" >&2; exit 1; fi
  }
  check_md5 "$DL/hpa/rna_single_cell_type.tsv.zip" 8bf3093fcf9158bdc3f7a10ee7173564
  check_md5 "$DL/hpa/normal_ihc_data.tsv.zip"      8e3dbe832bbe98043f1830f95c8ab864
fi

echo "fetch done"
