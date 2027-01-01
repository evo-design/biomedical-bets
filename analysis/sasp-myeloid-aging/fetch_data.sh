#!/usr/bin/env bash
# Download every public input used by analysis/sasp-myeloid-aging.
#
# Destination follows shared/paths.py: DL = ${BB_DATA:-data}/sasp-myeloid-aging/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run only checks.
# All inputs are open access. The GTEx gene TPM file is 1.6 GB and the Tabula Sapiens file 10 GB; a local copy of
# either can be linked into place instead (the Tabula Sapiens file must be the dataset version below).
#
#   bash analysis/sasp-myeloid-aging/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/sasp-myeloid-aging/fetch_data.sh   # only check that every source answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/sasp-myeloid-aging/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
mkdir -p "$DL"/{gtex,ts}

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# GTEx v8: sample attributes, donor phenotypes (age brackets and sex), and sample-level gene TPM
get "https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" \
    "$DL/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
get "https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt" \
    "$DL/gtex/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
get "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" \
    "$DL/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"

# Tabula Sapiens, all cells (CELLxGENE Discover dataset 53d208b0-2cfd-4366-9866-c3c6114081bc, version aad23e04 of
# September 5, 2023: 483,152 cells, schema 3.1.0). Later versions of the dataset hold more cells and differ.
get "https://datasets.cellxgene.cziscience.com/aad23e04-0dfd-4826-b150-4362f3936849.h5ad" \
    "$DL/ts/tabula_sapiens_all_cells_aad23e04.h5ad"

if [ "$CHECK_ONLY" = "1" ]; then
  if [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
  echo "all sources answered"
fi
