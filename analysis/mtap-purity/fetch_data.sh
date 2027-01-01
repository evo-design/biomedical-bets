#!/usr/bin/env bash
# Download every public input used by analysis/mtap-purity.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/mtap-purity/dl
# Run from the repository root. Files that already exist and are non-empty are skipped.
# All inputs are open access; none needs a portal login or a data access agreement.
#
#   bash analysis/mtap-purity/fetch_data.sh                 # download what is missing (about 1.4 GB)
#   CHECK_ONLY=1 bash analysis/mtap-purity/fetch_data.sh    # only check that every URL answers (1-byte request)
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/mtap-purity/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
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
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- TCGA PanCanAtlas (GDC publication page, open files)
# File list: https://gdc.cancer.gov/about-data/publications/pancanatlas . The GDC API sometimes times out on the larger
# files (on 24 Dec 2026 the GISTIC2 file, on 25 Dec the ABSOLUTE table, each answering on a retry); re-run the script,
# which keeps finished files.
GDC=https://api.gdc.cancer.gov/data
get "$GDC/4f277128-f793-4354-a13d-30cc7fe9f6b5" "$DL/tcga/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"   # ABSOLUTE purity/ploidy
get "$GDC/0f4f5701-7b61-41ae-bda9-2805d1ca9781" "$DL/tcga/TCGA_mastercalls.abs_segtabs.fixed.txt"         # ABSOLUTE segments (hg19)
get "$GDC/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81" "$DL/tcga/TCGA-CDR-SupplementalTableS1.xlsx"              # clinical data resource (cancer type)
get "$GDC/7d64377f-2cea-4ee3-917f-8fcfbcd999e7" "$DL/tcga/all_thresholded.by_genes_whitelisted.tsv"          # GISTIC2 thresholded gene calls
get "$GDC/6f75c9d7-5134-4ed1-b8f3-72856c98a4e8" "$DL/tcga/TCGA_all_leuk_estimate.masked.20170107.tsv"     # DNA-methylation leukocyte fraction
# UCSC Xena PanCanAtlas hub (https://pancanatlas.xenahubs.net): EB++ batch-corrected RNA-seq, log2(normalized count + 1),
# with gene symbols and 15-character sample barcodes. The hub rate-limits some clients (HTTP 429 on 24 and 25 Dec 2026,
# after it had served the file on 22 Dec); wait and re-run. The same EB++ matrix, untransformed, with full aliquot
# barcodes and "SYMBOL|Entrez" gene ids, is on the GDC PanCanAtlas page as
# EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv (https://api.gdc.cancer.gov/data/3586c0da-64d0-4b74-a449-5ff4d9136611);
# the Xena values equal log2(GDC value + 1) rounded to two decimals. The scripts read the Xena file.
get "https://pancanatlas.xenahubs.net/download/EB%2B%2BAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz" \
    "$DL/tcga/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz"

# ---------------------------------------------------------------- gene models and gene locations
# hg19 RefSeq Curated models of the 9p21 genes (the coordinate system of the ABSOLUTE segments)
get "https://api.genome.ucsc.edu/getData/track?genome=hg19;track=ncbiRefSeqCurated;chrom=chr9;start=21000000;end=23000000" \
    "$DL/ucsc/hg19_ncbiRefSeqCurated_chr9_21-23Mb.json"
# HGNC complete set: cytogenetic location of each gene symbol (to set aside chromosome 9p genes in the gene scan)
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" "$DL/hgnc/hgnc_complete_set.txt"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
