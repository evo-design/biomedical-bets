#!/usr/bin/env bash
# Download every public input used by analysis/cd28-mouse-nk.
#
# Destination: DL = ${BB_DATA:-data}/cd28-mouse-nk. Run from the repository root.
# Existing non-empty files are kept.
#
#   bash analysis/cd28-mouse-nk/fetch_data.sh                # download missing files
#   CHECK_ONLY=1 bash analysis/cd28-mouse-nk/fetch_data.sh   # check that every URL answers
#
# Inputs:
#   hpa/         Human Protein Atlas v26 immune-cell RNA tables (HPA blood, Monaco, Schmiedel/DICE)
#   immgen/      ImmGen ULI RNA-seq raw gene count table (GEO GSE109125)
#   haemopedia/  Haemopedia human (GEO GSE115736) and mouse (GEO GSE116177) sorted immune RNA-seq
#   hao/         Hao et al. 2021 PBMC 3' CITE-seq ADT matrix and cell metadata (GEO GSE164378 / GSM5008738)
#   aida/        AIDA Phase 1 v1 human PBMC single-cell RNA-seq (CELLxGENE)
#   onek1k/      OneK1K human PBMC single-cell RNA-seq (CELLxGENE)
#   triana/      Triana et al. 2021 BD Rhapsody AbSeq healthy bone marrow and 200-antibody datasets (figshare)
#   paxdb/       PaxDb v6.1 Kim et al. 2014 human primary immune cell mass-spectrometry proteomes
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/cd28-mouse-nk"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# Human Protein Atlas v26 immune datasets (versioned archive site, so a later release does not replace them)
HPA=https://v26.proteinatlas.org/download/tsv
get "$HPA/rna_immune_cell.tsv.zip"           "$DL/hpa/rna_immune_cell.tsv.zip"
get "$HPA/rna_immune_cell_monaco.tsv.zip"    "$DL/hpa/rna_immune_cell_monaco.tsv.zip"
get "$HPA/rna_immune_cell_schmiedel.tsv.zip" "$DL/hpa/rna_immune_cell_schmiedel.tsv.zip"

# ImmGen ULI mouse immune RNA-seq (GEO GSE109125)
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109125/suppl/GSE109125_Genes_count_table.tsv.gz \
    "$DL/immgen/GSE109125_Genes_count_table.tsv.gz"

# Haemopedia human & mouse immune RNA-seq (GEO GSE115736, GSE116177)
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115736/suppl/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz \
    "$DL/haemopedia/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz"
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116177/suppl/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz \
    "$DL/haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz"

# Hao et al. 2021 PBMC 3' CITE-seq (GEO GSE164378 / GSM5008738)
HAO_S=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164378/suppl
HAO_M=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5008nnn/GSM5008738/suppl
get "$HAO_M/GSM5008738_ADT_3P-matrix.mtx.gz"     "$DL/hao/GSM5008738_ADT_3P-matrix.mtx.gz"
get "$HAO_M/GSM5008738_ADT_3P-features.tsv.gz"   "$DL/hao/GSM5008738_ADT_3P-features.tsv.gz"
get "$HAO_M/GSM5008738_ADT_3P-barcodes.tsv.gz"   "$DL/hao/GSM5008738_ADT_3P-barcodes.tsv.gz"
get "$HAO_S/GSE164378_sc.meta.data_3P.csv.gz"    "$DL/hao/GSE164378_sc.meta.data_3P.csv.gz"
get "$HAO_S/GSE164378_Antibody_HTO_info.xlsx"    "$DL/hao/GSE164378_Antibody_HTO_info.xlsx"

# AIDA Phase 1 v1 and OneK1K single-cell RNA-seq (CELLxGENE)
get https://datasets.cellxgene.cziscience.com/a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad \
    "$DL/aida/a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad"
get https://datasets.cellxgene.cziscience.com/a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad \
    "$DL/onek1k/a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad"

# Triana et al. 2021 BD Rhapsody AbSeq (figshare 13397651 & 13398065)
get https://ndownloader.figshare.com/files/41037917 "$DL/triana/Healthy.rds"
get https://ndownloader.figshare.com/files/44648569 "$DL/triana/200AB_projected.rds"

# PaxDb v6.1 Kim et al. 2014 human primary immune cell proteomes (versioned download folder)
PAX=https://pax-db.org/downloads/6.1/datasets/9606
get "$PAX/9606-Adult_CD4Tcells_Kim_2014_SEQUEST.txt" "$DL/paxdb/9606-Adult_CD4Tcells_Kim_2014_SEQUEST.txt"
get "$PAX/9606-Adult_NKcells_Kim_2014_SEQUEST.txt"   "$DL/paxdb/9606-Adult_NKcells_Kim_2014_SEQUEST.txt"
get "$PAX/9606-Adult_Bcells_Kim_2014_SEQUEST.txt"    "$DL/paxdb/9606-Adult_Bcells_Kim_2014_SEQUEST.txt"
get "$PAX/9606-Adult_Monocytes_Kim_2014_SEQUEST.txt" "$DL/paxdb/9606-Adult_Monocytes_Kim_2014_SEQUEST.txt"

# Warn (without stopping) if a small versioned table differs from the copy used for the page (MD5 of the
# v26 and 6.1 files as downloaded).
check_md5() {  # check_md5 FILE EXPECTED_MD5
  [ "$CHECK_ONLY" = "1" ] && return 0
  local got
  got=$(md5sum "$1" | cut -d' ' -f1)
  if [ "$got" != "$2" ]; then echo "WARNING: $1 has MD5 $got, expected $2 (the source may have changed)" >&2; fi
}
check_md5 "$DL/hpa/rna_immune_cell.tsv.zip"           984249c6fe25068703182d09c751f598
check_md5 "$DL/hpa/rna_immune_cell_monaco.tsv.zip"    77a5dfdbe8a3a607eba1ceb5c4d83fd1
check_md5 "$DL/hpa/rna_immune_cell_schmiedel.tsv.zip" b1180980034a15b6055b00b2031a398c
check_md5 "$DL/paxdb/9606-Adult_CD4Tcells_Kim_2014_SEQUEST.txt" 3ee5b0be8742d62179e78bbffcd39367
check_md5 "$DL/paxdb/9606-Adult_NKcells_Kim_2014_SEQUEST.txt"   cb09d4aa7799e91151a0e7083fb9c54b
check_md5 "$DL/paxdb/9606-Adult_Bcells_Kim_2014_SEQUEST.txt"    f03133f85ba664c4d5ace64791fe2fe8
check_md5 "$DL/paxdb/9606-Adult_Monocytes_Kim_2014_SEQUEST.txt" 1981bcec33745c4bd4394a47044438e5

echo "fetch_data.sh: inputs present in $DL"
