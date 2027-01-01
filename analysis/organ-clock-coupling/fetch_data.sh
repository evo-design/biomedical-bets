#!/usr/bin/env bash
# Download every public input used by analysis/organ-clock-coupling.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/organ-clock-coupling/dl
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads
# nothing. About 1.6 GB.
#
#   bash analysis/organ-clock-coupling/fetch_data.sh
#
# Sources: GTEx Analysis V8 open-access files (GTEx Portal, Google Cloud bucket adult-gtex)
#   gene TPM matrix (RNA-SeQC v1.1.9), 17,382 samples      bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz
#   sample attributes (tissue, RIN, ischemic time, batches) annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt
#   subject phenotypes (sex, 10-year age bracket, Hardy scale) annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt
set -euo pipefail
DL="${BB_DATA:-data}/organ-clock-coupling/dl"
mkdir -p "$DL"
get() {  # url, output file name
  local url="$1" out="$DL/$2"
  if [ -s "$out" ]; then echo "have $2"; return 0; fi
  echo "downloading $2"
  curl -sS -L --fail --retry 5 --retry-delay 10 -o "$out.part" "$url"
  mv "$out.part" "$out"
}
B=https://storage.googleapis.com/adult-gtex
get "$B/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz
get "$B/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt
get "$B/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt" GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt
echo "fetch_data.sh: done"
