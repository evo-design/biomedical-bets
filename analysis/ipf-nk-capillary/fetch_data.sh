#!/usr/bin/env bash
# Download the public inputs of the ipf-nk-capillary analysis. Run from the repository root:
#   bash analysis/ipf-nk-capillary/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/ipf-nk-capillary/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/ipf-nk-capillary/geo/ (GEO series matrices, supplementary files and platform
# annotations, about 150 MB) and ${BB_DATA:-data}/public/data/hgnc/ (HGNC gene symbols, shared). Existing files are
# kept, so a second run downloads nothing. All inputs are open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
GEO="$DATA/ipf-nk-capillary/geo"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$GEO" "$PUB/data/hgnc"
FTP=https://ftp.ncbi.nlm.nih.gov/geo

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}
series() {  # series <GSE> <file name in the series folder> [matrix|suppl]
  local gse="$1" stub="${1:0:${#1}-3}nnn"
  get "$FTP/series/$stub/$gse/$3/$2" "$GEO/$2"
}

# HGNC complete set: Ensembl gene ID to symbol for GSE213001 and GSE134692
get https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt \
    "$PUB/data/hgnc/hgnc_complete_set.tsv"

# Lung Tissue Research Consortium (LTRC) tissue
#   GSE47460: Lung Genomics Research Consortium arrays (Agilent GPL14550 and GPL6480 series)
series GSE47460 GSE47460-GPL14550_series_matrix.txt.gz matrix
series GSE47460 GSE47460-GPL6480_series_matrix.txt.gz matrix
#   GSE32537: IPF and NSIP from LTRC, controls from another tissue source (Affymetrix GPL6244)
series GSE32537 GSE32537_series_matrix.txt.gz matrix
#   GSE150910: RNA-seq of IPF, chronic hypersensitivity pneumonitis and control lungs from LTRC and four other sites (NJH, PT, UCSF, VU)
series GSE150910 GSE150910_series_matrix.txt.gz matrix
series GSE150910 GSE150910_gene-level_count_file.csv.gz suppl

# Cohorts outside LTRC
series GSE134692 GSE134692_design.txt.gz suppl
series GSE134692 GSE134692_gene_annotation.txt.gz suppl
series GSE134692 GSE134692_tmm_normalized_and_filtered_log2CPM.txt.gz suppl
series GSE10667 GSE10667_series_matrix.txt.gz matrix
series GSE110147 GSE110147_series_matrix.txt.gz matrix
series GSE124685 GSE124685_series_matrix.txt.gz matrix
series GSE124685 GSE124685_FPKM_Matrix_84_samples.txt.gz suppl
series GSE213001 GSE213001_series_matrix.txt.gz matrix
series GSE213001 GSE213001_Entrez-IDs-Lung-IPF-GRCh38-p12-raw_counts.csv.gz suppl
# Report-only cohorts with fewer than 10 controls
series GSE53845 GSE53845_series_matrix.txt.gz matrix
series GSE24206 GSE24206_series_matrix.txt.gz matrix

# Single-cell cell-type annotations (IPF and control lungs)
series GSE136831 GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz suppl

# Platform annotations (probe to gene symbol)
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL14550&targ=self&form=text&view=data" \
    "$GEO/GPL14550_full_table.txt"
for gpl in GPL6480 GPL6244 GPL4133 GPL570; do
  get "$FTP/platforms/${gpl:0:${#gpl}-3}nnn/$gpl/annot/$gpl.annot.gz" "$GEO/$gpl.annot.gz"
done
echo "done"
