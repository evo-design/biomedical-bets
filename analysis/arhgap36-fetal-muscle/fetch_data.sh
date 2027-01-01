#!/usr/bin/env bash
# Download every public input used by analysis/arhgap36-fetal-muscle.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/arhgap36-fetal-muscle/dl
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement). About 2 GB, almost all of it the GTEx v8
# gene TPM matrix.
#
#   bash analysis/arhgap36-fetal-muscle/fetch_data.sh                 # download what is missing
#   CHECK_ONLY=1 bash analysis/arhgap36-fetal-muscle/fetch_data.sh    # only check that every URL answers
#
# LOCAL_CACHE may name a colon-separated list of directories that already hold some of these files under the same
# file names; a file found there is copied instead of downloaded.
#
# Sources:
#   GTEx v8 gene TPM matrix and the public sample and subject annotations (age in 10-year bins, sex, Hardy scale)
#       https://storage.googleapis.com/adult-gtex/
#   GEO GSE167186: bulk vastus lateralis RNA-seq of young, old, and sarcopenic adults (counts, series matrices)
#   GEO GSE164471: GESTALT healthy-aging vastus lateralis RNA-seq (counts, series matrix)
#   GEO GSE132040: Tabula Muris Senis bulk RNA-seq of 17 mouse organs, 1 to 27 months (counts, metadata)
#   GEO GSE156793: human fetal cell atlas, gene table (S2) and mean expression per cell type (S6)
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/arhgap36-fetal-muscle/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
LOCAL_CACHE="${LOCAL_CACHE:-}"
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
  if [ -n "$LOCAL_CACHE" ]; then
    local d
    IFS=':' read -r -a dirs <<< "$LOCAL_CACHE"
    for d in "${dirs[@]}"; do
      if [ -s "$d/$(basename "$dest")" ]; then
        cp "$(readlink -f "$d/$(basename "$dest")")" "$dest.part"
        mv "$dest.part" "$dest"
        echo "copy $dest"
        return 0
      fi
    done
  fi
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- GTEx v8 (release of 2017-06-05, dbGaP phs000424.v8)
G=https://storage.googleapis.com/adult-gtex
get "$G/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" \
    "$DL/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"                          # 1.6 GB
get "$G/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" \
    "$DL/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
get "$G/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt" \
    "$DL/gtex/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"

# ---------------------------------------------------------------- GEO
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series
get "$GEO/GSE167nnn/GSE167186/suppl/GSE167186_counts.csv.gz"                 "$DL/gse167186/GSE167186_counts.csv.gz"
get "$GEO/GSE167nnn/GSE167186/matrix/GSE167186-GPL20301_series_matrix.txt.gz" "$DL/gse167186/GSE167186-GPL20301_series_matrix.txt.gz"
get "$GEO/GSE167nnn/GSE167186/matrix/GSE167186-GPL24676_series_matrix.txt.gz" "$DL/gse167186/GSE167186-GPL24676_series_matrix.txt.gz"

get "$GEO/GSE164nnn/GSE164471/suppl/GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz" \
    "$DL/gse164471/GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz"
get "$GEO/GSE164nnn/GSE164471/matrix/GSE164471_series_matrix.txt.gz"         "$DL/gse164471/GSE164471_series_matrix.txt.gz"

get "$GEO/GSE132nnn/GSE132040/suppl/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz" \
    "$DL/gse132040/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz"     # 40 MB
get "$GEO/GSE132nnn/GSE132040/suppl/GSE132040_MACA_Bulk_metadata.csv.gz"     "$DL/gse132040/GSE132040_MACA_Bulk_metadata.csv.gz"

get "$GEO/GSE156nnn/GSE156793/suppl/GSE156793_S2_Metadata_genes.txt.gz"      "$DL/gse156793/GSE156793_S2_Metadata_genes.txt.gz"
get "$GEO/GSE156nnn/GSE156793/suppl/GSE156793_S6_gene_expression_celltype.txt.gz" \
    "$DL/gse156793/GSE156793_S6_gene_expression_celltype.txt.gz"                                    # 35 MB

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
