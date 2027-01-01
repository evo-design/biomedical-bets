#!/usr/bin/env bash
# Download every public input used by analysis/lrrn3-thymic-emigrants.
#
# Destination: DL = ${BB_DATA:-data}/lrrn3-thymic-emigrants/dl. Run from the repository root. Files that already exist
# and are non-empty are skipped. All inputs are open access (about 17 GB in total, mostly the two h5ad files).
#
#   bash analysis/lrrn3-thymic-emigrants/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/lrrn3-thymic-emigrants/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/lrrn3-thymic-emigrants/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
GEO=https://ftp.ncbi.nlm.nih.gov/geo
CXG=https://datasets.cellxgene.cziscience.com

# OneK1K (Yazar et al. 2022, Science; 10x 3', 981 donors) and AIDA (Asian Immune Diversity Atlas, Kock et al. 2025,
# Cell; 10x 5', 508 donors) as distributed by CELLxGENE Discover. Raw counts: X (OneK1K) and raw/X (AIDA).
# Hao et al. 2021 (Cell) CITE-seq PBMC, 3' arm: RNA and antibody count matrices and the cell metadata (GSE164378).
# GSE157007 (Luo et al. 2022, Nature Aging): 10x 5' PBMC of cord blood, young, old, and frail donors.
# GSE72400 (van den Broek et al. 2016, JCI): RNA-seq of sorted CD31+ and CD31- naive CD4 T cells (RPKM files).
FILES=(
  "onek1k/a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad $CXG/a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad"
  "aida/a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad $CXG/a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad"
  "hao/GSE164378_sc.meta.data_3P.csv.gz $GEO/series/GSE164nnn/GSE164378/suppl/GSE164378_sc.meta.data_3P.csv.gz"
  "hao/GSM5008737_RNA_3P-barcodes.tsv.gz $GEO/samples/GSM5008nnn/GSM5008737/suppl/GSM5008737_RNA_3P-barcodes.tsv.gz"
  "hao/GSM5008737_RNA_3P-features.tsv.gz $GEO/samples/GSM5008nnn/GSM5008737/suppl/GSM5008737_RNA_3P-features.tsv.gz"
  "hao/GSM5008737_RNA_3P-matrix.mtx.gz $GEO/samples/GSM5008nnn/GSM5008737/suppl/GSM5008737_RNA_3P-matrix.mtx.gz"
  "hao/GSM5008738_ADT_3P-barcodes.tsv.gz $GEO/samples/GSM5008nnn/GSM5008738/suppl/GSM5008738_ADT_3P-barcodes.tsv.gz"
  "hao/GSM5008738_ADT_3P-features.tsv.gz $GEO/samples/GSM5008nnn/GSM5008738/suppl/GSM5008738_ADT_3P-features.tsv.gz"
  "hao/GSM5008738_ADT_3P-matrix.mtx.gz $GEO/samples/GSM5008nnn/GSM5008738/suppl/GSM5008738_ADT_3P-matrix.mtx.gz"
)
TARS=(
  "gse157007 $GEO/series/GSE157nnn/GSE157007/suppl/GSE157007_RAW.tar 51 *_barcodes.tsv.gz *_features.tsv.gz *_matrix.*.gz"
  "gse72400 $GEO/series/GSE72nnn/GSE72400/suppl/GSE72400_RAW.tar 20 *RPKM.txt.gz"
)

if [ "$CHECK_ONLY" = "1" ]; then
  fail=0
  urls=()
  for e in "${FILES[@]}"; do urls+=("${e#* }"); done
  for e in "${TARS[@]}"; do set -- $e; urls+=("$2"); done
  for u in "${urls[@]}"; do
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$u" || true)
    case "$code" in 200|206) echo "ok   $code  $u" ;; *) echo "FAIL $code  $u" >&2; fail=1 ;; esac
  done
  exit $fail
fi

for e in "${FILES[@]}"; do
  f="$DL/${e%% *}"; u="${e#* }"
  if [ -s "$f" ]; then echo "have $f"; continue; fi
  mkdir -p "$(dirname "$f")"
  echo "get  $u"
  curl -fL --retry 3 --retry-delay 10 -o "$f.part" "$u"
  mv "$f.part" "$f"
done

for e in "${TARS[@]}"; do
  set -f; set -- $e; set +f
  d="$DL/$1"; u="$2"; want="$3"; shift 3
  n=$(ls "$d" 2>/dev/null | grep -c '\.gz$' || true)
  if [ "$n" -ge "$want" ]; then echo "have $d ($n files)"; continue; fi
  mkdir -p "$d"
  echo "get  $u"
  curl -fL --retry 3 --retry-delay 10 -o "$d/raw.tar.part" "$u"
  mv "$d/raw.tar.part" "$d/raw.tar"
  tar -xf "$d/raw.tar" -C "$d" --wildcards "$@"
  rm "$d/raw.tar"
  n=$(ls "$d" | grep -c '\.gz$')
  [ "$n" -ge "$want" ] || { echo "expected $want files in $d, found $n" >&2; exit 1; }
  echo "extracted $n files into $d"
done
