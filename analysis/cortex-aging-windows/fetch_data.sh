#!/usr/bin/env bash
# Inputs for analysis/cortex-aging-windows. Run from the repository root; existing files are kept.
#
#   bash analysis/cortex-aging-windows/fetch_data.sh
#
# 1. Developing human cortex single-nucleus RNA-seq (Velmeshev et al. 2023; includes the Herring et al. 2022 and
#    other cohorts), CZ CELLxGENE Discover dataset 1a38e762-2465-418f-b81c-6a4bce261c34, version
#    50671879-9cc9-4a91-944a-6dbcf1c67173 (published November 18, 2023; schema 3.1.0; 709,372 nuclei; 6.0 GB).
#    Set CXG_H5AD to a local copy of that file to link it instead of downloading.
# 2. GTEx v8 gene TPM (RNA-SeQC v1.1.9) and the public sample and subject annotations (age in 10-year brackets).
#    Taken from PUBLIC/data/dev_aging/aging_human/GTEx_v8 when present, otherwise downloaded (1.6 GB).
# 3. GENCODE v46 comprehensive gene annotation, for gene spans. Set GENCODE_V46_GTF to a local copy to link it.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
RAW="$DATA/cortex-aging-windows/raw"
mkdir -p "$RAW/gtex"
UA="Mozilla/5.0 (compatible; generic-research-client/1.0)"

get() {  # get URL DEST
  if [ -s "$2" ]; then echo "have $2"; return 0; fi
  echo "get  $1 -> $2"
  curl -fsSL -A "$UA" --retry 3 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}
link_or_get() {  # link_or_get LOCAL URL DEST
  if [ -s "$3" ]; then echo "have $3"; return 0; fi
  if [ -n "$1" ] && [ -s "$1" ]; then ln -sfn "$(readlink -f "$1")" "$3"; echo "linked $3 -> $1"; return 0; fi
  get "$2" "$3"
}

link_or_get "${CXG_H5AD:-}" "https://datasets.cellxgene.cziscience.com/50671879-9cc9-4a91-944a-6dbcf1c67173.h5ad" \
  "$RAW/cortex_development_50671879.h5ad"

GT=https://storage.googleapis.com/adult-gtex
LOC="$PUB/data/dev_aging/aging_human/GTEx_v8"
for f in bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz \
         annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt \
         annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt; do
  b=$(basename "$f")
  link_or_get "$LOC/$b" "$GT/$f" "$RAW/gtex/$b"
done

link_or_get "${GENCODE_V46_GTF:-}" \
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.annotation.gtf.gz" \
  "$RAW/gencode.v46.annotation.gtf.gz"
echo "fetch_data.sh: done"
