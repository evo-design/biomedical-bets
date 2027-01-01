#!/usr/bin/env bash
# Download the public inputs of the 22q11-blood-score analysis. Run from the repository root:
#   bash analysis/22q11-blood-score/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/22q11-blood-score/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/22q11-blood-score/geo/ (GEO series matrices, supplementary files, NCBI gene
# counts and platform tables, about 1.2 GB) and ${BB_DATA:-data}/public/data/hgnc/ (HGNC gene symbols and cytoband
# locations, shared). Existing files are kept, so a second run downloads nothing. All inputs are open access.
# The analysis used the HGNC complete set last modified 2026-12-18; a later download may differ in a few genes.
# Its sha256 was fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165 (17,077,322 bytes); compare
# with sha256sum to see whether a new download is the same release.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
GEO="$DATA/22q11-blood-score/geo"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$GEO/_gpl" "$PUB/data/hgnc"
FTP=https://ftp.ncbi.nlm.nih.gov/geo
ACC="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
DL="https://www.ncbi.nlm.nih.gov/geo/download/"

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  mkdir -p "$(dirname "$2")"
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}
stub() { local a="$1"; if [ ${#a} -gt 6 ]; then echo "${a:0:${#a}-3}nnn"; else echo "${a:0:3}nnn"; fi; }
matrix() {  # matrix <GSE> [<platform suffix, e.g. -GPL6480>]
  local gse="$1" f="$1${2:-}_series_matrix.txt.gz"
  get "$FTP/series/$(stub "$gse")/$gse/matrix/$f" "$GEO/$gse/$f"
}
suppl() {  # suppl <GSE> <file>
  get "$FTP/series/$(stub "$1")/$1/suppl/$2" "$GEO/$1/$2"
}
ncbi_counts() {  # NCBI-computed raw counts for an RNA-seq series
  get "${DL}?type=rnaseq_counts&acc=$1&format=file&file=$1_raw_counts_GRCh38.p13_NCBI.tsv.gz" \
      "$GEO/$1/$1_raw_counts_GRCh38.p13_NCBI.tsv.gz"
}

# HGNC complete set: protein-coding genes and their cytoband ("location"), e.g. 22q11.21
get https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt \
    "$PUB/data/hgnc/hgnc_complete_set.tsv"

# 1. Calibration: GSE59216 (blood of 22q11.2 deletion carriers and non-carriers; two Illumina platforms). The
#    series matrices carry the sample labels; the expression values are in two supplementary files.
matrix GSE59216 -GPL10558
matrix GSE59216 -GPL6947
suppl GSE59216 GSE59216_normalizedData_log2transformed_HT12v4_91samples.csv.gz
suppl GSE59216 GSE59216_normalizedData_log2transformed_HT12v3_21samples.csv.gz

# 2. Independent carrier cohorts: GSE184790 (peripheral blood T cells, RNA-seq FPKM) and GSE76922 (lymphoblastoid
#    cell lines, per-sample Cufflinks FPKM; genotype labels from the GEO sample records)
suppl GSE184790 GSE184790_RajeN_RNAseq_22q11.2_FPKM.xlsx
get "${ACC}?acc=GSE76922&targ=gsm&form=text&view=brief" "$GEO/GSE76922/gsm_meta.txt"
i=0
for cl in GM06990 GM10847 GM12892 GM18505 GM19238 GM19239 GM19240 GM07939 GM12878 GM17938 GM17942 ID00014 ID00015 ID00016; do
  gsm="GSM$((2040732 + i))"; i=$((i + 1))
  get "$FTP/samples/GSM2040nnn/$gsm/suppl/${gsm}_${cl}_genes.fpkm_tracking.gz" "$GEO/GSE76922/${gsm}_${cl}_genes.fpkm_tracking.gz"
done

# 3. Scan: 47 public expression matrices (41 blood or blood-cell series, 6 lung or muscle tissue series)
for gse in GSE113439 GSE117261 GSE119600 GSE128470 GSE16059 GSE17048 GSE17114 GSE17590 GSE18781 GSE19314 \
           GSE19738 GSE21521 GSE21942 GSE22098 GSE22356 GSE23848 GSE25101 GSE27383 GSE28042 GSE33463 GSE33566 \
           GSE3365 GSE37912 GSE38484 GSE38958 GSE41890 GSE42834 GSE49454 GSE65391 GSE68004 GSE73461 GSE73754 \
           GSE7753 GSE80060 GSE83456 GSE93606 GSE94648 GSE98793; do
  matrix "$gse"
done
matrix GSE34608 -GPL6480
matrix GSE8650 -GPL96
matrix GSE47460 -GPL14550
matrix GSE47460 -GPL6480
# RNA-seq series: the matrix holds the sample annotation, NCBI's gene counts hold the values
for gse in GSE112057 GSE124326 GSE143323; do
  matrix "$gse"
  ncbi_counts "$gse"
done
get "${DL}?format=file&type=rnaseq_counts&file=Human.GRCh38.p13.annot.tsv.gz" "$GEO/_gpl/Human.GRCh38.p13.annot.tsv.gz"

# Platform annotations (probe to gene symbol): GEO .annot files where they exist, otherwise the platform table
for gpl in GPL10558 GPL6947 GPL570 GPL96 GPL6244 GPL6480 GPL14550 GPL11532; do
  get "$FTP/platforms/$(stub "$gpl")/$gpl/annot/$gpl.annot.gz" "$GEO/_gpl/$gpl.annot.gz"
done
for gpl in GPL5175 GPL6106 GPL6848 GPL19109; do
  get "${ACC}?acc=$gpl&targ=self&form=text&view=data" "$GEO/_gpl/${gpl}_platform_table.txt"
done
echo "done"
