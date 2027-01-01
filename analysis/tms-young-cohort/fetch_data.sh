#!/usr/bin/env bash
# Download the public inputs of analysis/tms-young-cohort (run from the repository root).
#
# Destination: ${BB_DATA:-data}/tms-young-cohort/{cxg,geo,gtex,ref} (see shared/paths.py). Files that already exist and
# are non-empty (or links to cached copies) are kept, so a second run downloads nothing. All files are open access.
#
#   cxg/98e5ea9f-...h5ad   Tabula Muris Senis, all tissues, Smart-seq2 (CZ CELLxGENE source file of Census release
#                          2023-12-15; 2.6 GB; raw counts in .raw)
#   cxg/48b37086-...h5ad   Tabula Muris Senis, all tissues, 10x (same release; 3.7 GB)
#   geo/GSE132040_*        Tabula Muris Senis bulk RNA-seq of 17 organs (Schaum et al. 2020): counts and metadata
#   gtex/GTEx_*            GTEx v8 gene TPM, sample attributes, and subject phenotypes
#   ref/gencode.vM23.annotation.gtf.gz   mouse gene coordinates (the annotation behind the 10x mm10-2020-A reference)
#   ref/gencode.v44.annotation.gtf.gz    human gene coordinates
#
#   bash analysis/tms-young-cohort/fetch_data.sh               # download what is missing (about 8 GB)
#   CHECK_ONLY=1 bash analysis/tms-young-cohort/fetch_data.sh  # only check that every source answers
set -euo pipefail
DATA="${BB_DATA:-data}"
D="$DATA/tms-young-cohort"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$D"/{cxg,geo,gtex,ref}

get() {  # get URL DEST
  local url="$1" dest="$2" code
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; return 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 14400 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

CEN=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
for id in 98e5ea9f-16d6-47ec-a529-686e76515e39 48b37086-25f7-4ecd-be66-f5bb378e3aea; do
  get "$CEN/$id.h5ad" "$D/cxg/$id.h5ad"
done
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040
get "$GEO/suppl/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz" \
    "$D/geo/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz"
get "$GEO/suppl/GSE132040_MACA_Bulk_metadata.csv.gz" "$D/geo/GSE132040_MACA_Bulk_metadata.csv.gz"
GT=https://storage.googleapis.com/adult-gtex
get "$GT/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" \
    "$D/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" \
    "$D/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt" \
    "$D/gtex/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
GC=https://ftp.ebi.ac.uk/pub/databases/gencode
get "$GC/Gencode_mouse/release_M23/gencode.vM23.annotation.gtf.gz" "$D/ref/gencode.vM23.annotation.gtf.gz"
get "$GC/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" "$D/ref/gencode.v44.annotation.gtf.gz"
