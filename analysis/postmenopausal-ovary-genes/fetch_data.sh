#!/usr/bin/env bash
# Download the public inputs of analysis/postmenopausal-ovary-genes (run from the repository root).
#
# Destination: ${BB_DATA:-data}/postmenopausal-ovary-genes/gtex (see shared/paths.py). Files that already exist and are
# non-empty (or links to cached copies) are kept, so a second run downloads nothing. All files are open access
# (GTEx Analysis Release V8, dbGaP phs000424.v8.p2; open-access tier).
#
#   GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz   gene TPM for all 17,382 v8 samples (1.6 GB)
#   GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt         tissue, RIN, ischemic time, center, batch (11 MB)
#   GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt        donor sex, decade of age, Hardy scale (20 kB)
#
#   bash analysis/postmenopausal-ovary-genes/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/postmenopausal-ovary-genes/fetch_data.sh  # only check that every source answers
set -euo pipefail
DATA="${BB_DATA:-data}"
DL="$DATA/postmenopausal-ovary-genes/gtex"
CHECK_ONLY="${CHECK_ONLY:-0}"
GT=https://storage.googleapis.com/adult-gtex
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

get "$GT/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" \
    "$DL/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" \
    "$DL/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt" \
    "$DL/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
