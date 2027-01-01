#!/usr/bin/env bash
# Download every public input used by analysis/tead-score-stroma.
#
# Destination follows shared/paths.py: DL = ${BB_DATA:-data}/tead-score-stroma/dl
# Run from the repository root. Files that already exist and are non-empty are skipped (an existing local copy or a
# link to one is fine); a file downloaded here is checked against the checksum recorded below (SHA-256 for GEO files,
# the MD5 that GDC publishes for the PanCanAtlas files). All inputs are open access.
#
#   bash analysis/tead-score-stroma/fetch_data.sh              # download what is missing (about 4.5 GB)
#   CHECK_ONLY=1 bash analysis/tead-score-stroma/fetch_data.sh # only check that every URL answers
#   VERIFY=1 bash analysis/tead-score-stroma/fetch_data.sh     # also re-check the checksums of files already present
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/tead-score-stroma/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
VERIFY="${VERIFY:-0}"
FAILED=0

check_sum() {  # check_sum FILE ALGO SUM
  local got
  got=$("${2}sum" "$1" | cut -d' ' -f1)
  if [ "$got" != "$3" ]; then echo "$2 mismatch for $1: $got (expected $3)" >&2; exit 1; fi
}

get() {  # get URL DEST ALGO SUM
  local url="$1" dest="$2" algo="$3" sum="$4"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then
    echo "have $dest"
    if [ "$VERIFY" = "1" ]; then check_sum "$dest" "$algo" "$sum"; fi
    return 0
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  check_sum "$dest.part" "$algo" "$sum"
  mv -f "$dest.part" "$dest"
}

# ------------------------------------------------ Wu et al. 2021 breast cancer atlas (GEO GSE176078)
# Single-cell counts with the authors' cell-type labels, and bulk RNA-seq raw counts from the same tumours.
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176078/suppl
get "$GEO/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz" "$DL/geo/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz" \
    sha256 c64894a9d50ec8af645b97e3e2685bde9389da24ef0004e9f66f9114c6474f57
get "$GEO/GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt.gz" "$DL/geo/GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt.gz" \
    sha256 5138012877bd9483cf19e771773b197864be7ab2b10eeb6a3e577bc524eeadd4

# ------------------------------------------------ FELINE trial single-nucleus RNA, series 2 (GEO GSE211434)
# Griffiths et al. 2025: dense gene-by-nucleus counts and the cell table (patient, day, cell type, nCount_RNA).
GEO2=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE211nnn/GSE211434/suppl
get "$GEO2/GSE211434_counts.txt.gz" "$DL/geo/GSE211434_counts.txt.gz" \
    sha256 458cfb7bba95d766470c40fa7c70e1232d602217483ffc21930fe602e71f918a
get "$GEO2/GSE211434_cell_types.txt.gz" "$DL/geo/GSE211434_cell_types.txt.gz" \
    sha256 7d1d0e05683ee9bb2bb79011a0bdbe03daecde4c0be9197fbaff74329367e51d

# ------------------------------------------------ TCGA PanCanAtlas publication files (GDC, open access)
GDC=https://api.gdc.cancer.gov/data
get "$GDC/3586c0da-64d0-4b74-a449-5ff4d9136611" "$DL/tcga/EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv" \
    md5 02e72c33071307ff6570621480d3c90b   # batch-corrected RNA-seq (RSEM), genes x aliquots
get "$GDC/4f277128-f793-4354-a13d-30cc7fe9f6b5" "$DL/tcga/TCGA_mastercalls.abs_tables_JSedit.fixed.txt" \
    md5 8ea2ca92c8ae58350538999dfa1174da   # ABSOLUTE purity and ploidy
get "$GDC/1a7d7be8-675d-4e60-a105-19d4121bdebf" "$DL/tcga/merged_sample_quality_annotations.tsv" \
    md5 05ddd2270fb1fb24fbdc2fe9bf7384e5   # cancer type of each patient
get "$GDC/1c8cfe5f-e52d-41ba-94da-f15ea1337efc" "$DL/tcga/mc3.v0.2.8.PUBLIC.maf.gz" \
    md5 639ad8f8386e98dacc22e439188aa8fa   # MC3 somatic mutations
get "$GDC/7d64377f-2cea-4ee3-917f-8fcfbcd999e7" "$DL/tcga/all_thresholded.by_genes_whitelisted.tsv" \
    md5 6d983890c5693a556621142eead3d3bb   # GISTIC2 thresholded gene-level copy number

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
