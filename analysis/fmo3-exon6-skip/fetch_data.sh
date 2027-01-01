#!/usr/bin/env bash
# Download the public inputs of the fmo3-exon6-skip analysis. Run from the repository root:
#   bash analysis/fmo3-exon6-skip/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/fmo3-exon6-skip/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/public/ (shared) and ${BB_DATA:-data}/fmo3-exon6-skip/ (this analysis). Existing
# files are kept, so a second run downloads nothing. Junction read counts come from the Snaptron web API and are fetched
# and cached by 01_fetch_junctions.py. All inputs are open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/fmo3-exon6-skip"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$PUB/raw" "$PUB/hg38" "$OWN/snaptron"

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

# GENCODE release 44 (GRCh38): exons and coding sequence of the FMO3 MANE Select transcript (ENST00000367755)
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

# UCSC hg38 genome (coding sequence for the reading-frame check)
if [ "$CHECK_ONLY" = "1" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
elif [ ! -s "$PUB/hg38/hg38.fa" ]; then
  curl -fsSL --retry 3 https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz | gunzip > "$PUB/hg38/hg38.fa.part"
  mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"
else
  echo "have $PUB/hg38/hg38.fa"
fi

# Snaptron sample tables (recount3 metadata): GTEx v8 (tissue SMTSD, donor SUBJID, sex, age bracket, analysis freeze
# SMAFRZE), TCGA (project and sample type), and all Sequence Read Archive runs of srav3h (1.1 GB; study, sample, and
# experiment text used to classify lung and liver tissue)
get https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv "$OWN/snaptron/gtexv2_samples.tsv"
get https://snaptron.cs.jhu.edu/data/tcgav2/samples.tsv "$OWN/snaptron/tcgav2_samples.tsv"
get https://snaptron.cs.jhu.edu/data/srav3h/samples.tsv "$OWN/snaptron/srav3h_samples.tsv"
echo "done"
