#!/usr/bin/env bash
# Download the public inputs of the pouch-sulfate-transporter analysis. Run from the repository root:
#   bash analysis/pouch-sulfate-transporter/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/pouch-sulfate-transporter/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/pouch-sulfate-transporter/ (about 2.7 GB, almost all of it the two single-cell
# archives). Existing non-empty files are kept, so a second run downloads nothing. All inputs are open access.
#
#   geo/GSE65270_series_matrix.txt.gz   paired pouch and prepouch ileum biopsies, Affymetrix HuGene 1.0 ST (GPL6244)
#   geo/GPL6244.annot.gz                GEO annotation of GPL6244 (transcript cluster to gene symbol)
#   geo/GSE81266_series_matrix.txt.gz   sample characteristics of the early-pouch RNA-seq study
#   geo/GSE81266_Pouch.combat.txt.gz    its released batch-corrected (ComBat) log-scale expression matrix
#   geo/GSE75214_series_matrix.txt.gz   control ileum and colon biopsies on the same array platform (GPL6244)
#   geo/GSE242086_series_matrix.txt.gz  single-cell pouch and prepouch ileum, 6 donors (sample characteristics)
#   geo/GSE242086_RAW.tar               its per-sample 10x count matrices
#   geo/GSE246987_series_matrix.txt.gz  single-cell pouch and prepouch ileum, 11 participants (sample characteristics)
#   geo/GSE246987_RAW.tar               its per-sample files (RNA count matrices and immune receptor tables)
#   gtex/GTEx_v8_gene_median_tpm.gct.gz GTEx v8 median TPM per tissue
#   papers/PMC5403975.xml               full text of the diverted-ileum study (Wieck et al. 2017; open access in PMC),
#                                       whose Table 3 lists the top 100 genes changed in unfed ileum
#
# GSE246987_RAW.tar (2.0 GB) is also used by the pouch-ileum-copy analysis in this repository; if that copy exists it
# is linked instead of downloaded again. Only the per-sample RNA matrices are used here, never the merged matrix
# GSE246987_counts.txt.gz, whose block labelled pouch_cdp_1 repeats participant cdp_1's ileum block.
set -euo pipefail
ROOT="${BB_DATA:-data}"
D="$ROOT/pouch-sulfate-transporter"
CHECK_ONLY="${CHECK_ONLY:-0}"
FTP=https://ftp.ncbi.nlm.nih.gov/geo
mkdir -p "$D/geo" "$D/gtex" "$D/papers"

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
series() {  # series <GSE> <file name> <matrix|suppl>
  local gse="$1" stub="${1:0:${#1}-3}nnn"
  get "$FTP/series/$stub/$gse/$3/$2" "$D/geo/$2"
}

series GSE65270 GSE65270_series_matrix.txt.gz matrix
get "$FTP/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz" "$D/geo/GPL6244.annot.gz"
series GSE81266 GSE81266_series_matrix.txt.gz matrix
series GSE81266 GSE81266_Pouch.combat.txt.gz suppl
series GSE75214 GSE75214_series_matrix.txt.gz matrix
series GSE242086 GSE242086_series_matrix.txt.gz matrix
series GSE242086 GSE242086_RAW.tar suppl
series GSE246987 GSE246987_series_matrix.txt.gz matrix
SHARED="$ROOT/pouch-ileum-copy/geo/GSE246987_RAW.tar"
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$D/geo/GSE246987_RAW.tar" ] && [ -s "$SHARED" ]; then
  ln -s "$(cd "$(dirname "$SHARED")" && pwd)/GSE246987_RAW.tar" "$D/geo/GSE246987_RAW.tar"
  echo "link $SHARED"
fi
series GSE246987 GSE246987_RAW.tar suppl
get https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz \
    "$D/gtex/GTEx_v8_gene_median_tpm.gct.gz"
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=5403975" "$D/papers/PMC5403975.xml"
echo "done"
