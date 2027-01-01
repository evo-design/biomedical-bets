#!/usr/bin/env bash
# Download every public input used by analysis/fmo3-visceral-precursors.
#
# Destination: DL = ${BB_DATA:-data}/fmo3-visceral-precursors/dl. Run from the repository root. Files that already
# exist and are non-empty are skipped, so a second run downloads nothing. All inputs are open access (about 5 GB).
#
#   bash analysis/fmo3-visceral-precursors/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/fmo3-visceral-precursors/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/fmo3-visceral-precursors/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
UA="Mozilla/5.0 (compatible; generic-research-client/1.0)"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL -A "$UA" --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

GT=https://storage.googleapis.com/adult-gtex
# GTEx v8 gene TPM (RNA-SeQC v1.1.9) and the public sample and subject annotations (age in 10-year brackets).
get "$GT/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" "$DL/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" "$DL/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt" "$DL/gtex/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
# HGNC complete set (symbols of the marker genes; the analysis used the release of December 22, 2026).
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" "$DL/hgnc_complete_set.tsv"
# Human white adipose tissue single-cell and single-nucleus data (Emont et al. 2022), CZ CELLxGENE collection
# fe0e718d-2ee9-42cc-894b-0b490f437dfd (human dataset, 166,149 cells and nuclei).
get "https://datasets.cellxgene.cziscience.com/dba721a5-b215-450a-bda5-0ad3ff5f9665.h5ad" "$DL/cxg/emont2022_dba721a5-b215-450a-bda5-0ad3ff5f9665.h5ad"
# Visceral and subcutaneous adipose single-nucleus data (Lazarescu et al. 2025), CZ CELLxGENE collection
# ba84c7ba-8d8c-4720-a76e-3ee37dc89f0b ("all cells" datasets: 83,731 visceral and 37,879 subcutaneous nuclei).
get "https://datasets.cellxgene.cziscience.com/8fbbfb62-cc22-442c-86f6-6e0da6ce16d0.h5ad" "$DL/cxg/lazarescu_visceral_8fbbfb62-cc22-442c-86f6-6e0da6ce16d0.h5ad"
get "https://datasets.cellxgene.cziscience.com/74a0cfc9-5b5d-4fdc-81aa-eb41141a8592.h5ad" "$DL/cxg/lazarescu_subcutaneous_74a0cfc9-5b5d-4fdc-81aa-eb41141a8592.h5ad"

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"; [ "$FAILED" = "0" ]
fi
