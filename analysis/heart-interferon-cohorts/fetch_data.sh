#!/usr/bin/env bash
# Download the public inputs of the heart-interferon-cohorts analysis from NCBI GEO. Run from the repository root:
#   bash analysis/heart-interferon-cohorts/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/heart-interferon-cohorts/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/heart-interferon-cohorts/geo/. Existing files are kept, so a second run downloads
# nothing. All inputs are open access (about 400 MB in total).
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/heart-interferon-cohorts/geo"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$OWN/gpl"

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

GEO=https://ftp.ncbi.nlm.nih.gov/geo/series
# GEO folder of an accession: GSE141910 -> GSE141nnn/GSE141910, GSE1145 -> GSE1nnn/GSE1145, GPL96 -> GPLnnn/GPL96
stub() { local a=$1 pre=${1:0:3} num=${1:3}; if [ ${#num} -le 3 ]; then echo "${pre}nnn/$a"; else echo "${pre}${num:0:${#num}-3}nnn/$a"; fi; }
matrix() { get "$GEO/$(stub "$1")/matrix/$2" "$OWN/$2"; }
suppl() { get "$GEO/$(stub "$1")/suppl/$2" "$OWN/$2"; }

# Series matrices (sample annotations, and processed array values for the microarray cohorts)
matrix GSE141910 GSE141910_series_matrix.txt.gz
matrix GSE57338  GSE57338_series_matrix.txt.gz
matrix GSE5406   GSE5406_series_matrix.txt.gz
matrix GSE21610  GSE21610_series_matrix.txt.gz
matrix GSE135055 GSE135055_series_matrix.txt.gz
matrix GSE79962  GSE79962_series_matrix.txt.gz
matrix GSE29819  GSE29819_series_matrix.txt.gz
matrix GSE42955  GSE42955_series_matrix.txt.gz
matrix GSE3585   GSE3585_series_matrix.txt.gz
matrix GSE1869   GSE1869_series_matrix.txt.gz
matrix GSE76701  GSE76701_series_matrix.txt.gz
matrix GSE52601  GSE52601_series_matrix.txt.gz
matrix GSE9800   GSE9800_series_matrix.txt.gz
matrix GSE328059 GSE328059_series_matrix.txt.gz
matrix GSE1145   GSE1145-GPL570_series_matrix.txt.gz

# Supplementary files with RNA-seq values (counts, normalized counts, FPKM/RPKM, rlog or VST)
suppl GSE141910 GSE141910_RAW.tar                                               # per-sample log2 CPM, 366 hearts
suppl GSE116250 GSE116250_rpkm.txt.gz                                           # also gives Ensembl -> symbol map
suppl GSE165303 GSE165303_RNA-Seq_master_table.txt.gz
suppl GSE135055 GSE135055_FPKM_Expression_Matrix.txt.gz
suppl GSE46224  GSE46224_Yang_et_al_human_heart_RNASeq.txt.gz
suppl GSE55296  GSE55296_count_data.txt.gz
suppl GSE55296  GSE55296_processed_data_readme.txt
suppl GSE48166  GSE48166_Cufflinks_FPKM.txt.gz
suppl GSE133054 GSE133054_human_heart_tissue_readCount.csv.gz
suppl GSE328059 GSE328059_Derivation_Cohort_Repository_Analysis_R-Log_Values.csv.gz
suppl GSE71613  GSE71613_counts.txt.gz

# Platform annotations (probe -> gene symbol)
for p in GPL96 GPL570 GPL6244 GPL11532; do
  get "https://ftp.ncbi.nlm.nih.gov/geo/platforms/$(stub "$p")/annot/$p.annot.gz" "$OWN/gpl/$p.annot.gz"
done
# Illumina HumanHT-12 v4 (GSE52601) and Agilent G4112A (GSE9800) have no .annot file; use the full platform table
for p in GPL10558 GPL887; do
  get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$p&targ=self&form=text&view=data" "$OWN/gpl/$p.txt"
done
echo "done"
