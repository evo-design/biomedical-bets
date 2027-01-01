#!/usr/bin/env bash
# Download the public inputs of analysis/gnas-neojunction. Run from the repository root:
#   bash analysis/gnas-neojunction/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/gnas-neojunction/fetch_data.sh  # only check that each URL answers
# Destinations follow shared/paths.py: PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public} (shared GENCODE v44 and hg38) and
# OWN = ${BB_DATA:-data}/gnas-neojunction. Existing non-empty files are kept. If another analysis in this repository has
# already downloaded the same Snaptron sample table, it is hard-linked instead of downloaded again (same file, same URL).
# Junction counts are fetched afterwards by 01_fetch_snaptron.py from the Snaptron web API
# (https://snaptron.cs.jhu.edu/; compilations tcgav2 = TCGA, gtexv2 = GTEx v8; both recount3).
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/gnas-neojunction"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
mkdir -p "$PUB/raw" "$PUB/hg38" "$OWN/snaptron/junctions" "$OWN/gencode" "$OWN/ssnip" "$OWN/uniprot" "$DATA/logs"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fL --retry 5 --retry-all-errors --retry-delay 15 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# GENCODE (GRCh38): release 33 (the release the paper used to define non-annotated junctions), release 44 (shared copy)
# and release 48; GNAS transcripts for the peptide scan and the annotation history of the shifted intron
G=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human
get $G/release_33/gencode.v33.annotation.gtf.gz "$OWN/gencode/gencode.v33.annotation.gtf.gz"
get $G/release_44/gencode.v44.annotation.gtf.gz "$PUB/raw/gencode_v44_annotation.gtf.gz"
get $G/release_48/gencode.v48.annotation.gtf.gz "$OWN/gencode/gencode.v48.annotation.gtf.gz"
# hg38 reference (UCSC); unpacked once
if [ "$CHECK_ONLY" = "1" ] || [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  if [ "$CHECK_ONLY" != "1" ]; then gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa.part" && mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"; fi
else
  echo "have $PUB/hg38/hg38.fa"
fi
# Snaptron sample metadata: TCGA (project, sample type, barcode, read length) and GTEx v8 (tissue, donor)
for comp in tcgav2 gtexv2; do
  dest="$OWN/snaptron/${comp}_samples.tsv"
  for sib in rpl22-neojunction splice-junction-gates; do
    cached="$DATA/$sib/snaptron/${comp}_samples.tsv"
    if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$dest" ] && [ -s "$cached" ]; then
      ln "$cached" "$dest" 2>/dev/null || cp "$cached" "$dest"
      echo "link $cached -> $dest"
    fi
  done
  get "https://snaptron.cs.jhu.edu/data/$comp/samples.tsv" "$dest"
done
# The paper's released analysis code (GitHub dakwok/SSNIP, pinned commit): per-sample judgement thresholds for TCGA
# (step 07) and GTEx (step 09), and the glioma tumour-purity table used for its purity >= 0.60 filter (step 01)
S="https://raw.githubusercontent.com/dakwok/SSNIP/113769802a789b14774cea057d6279d166f44510"
get "$S/1.%20Neojunction%20Calling/07_count_depth_freq_judge.R" "$OWN/ssnip/07_count_depth_freq_judge.R"
get "$S/1.%20Neojunction%20Calling/09_count_depth_freq_judge_psr_gtex.R" "$OWN/ssnip/09_count_depth_freq_judge_psr_gtex.R"
get "$S/1.%20Neojunction%20Calling/01_tumor_purity.R" "$OWN/ssnip/01_tumor_purity.R"
get "$S/0.%20Input%20Files/step01_2018_tumor_purity_input.xlsx" "$OWN/ssnip/step01_2018_tumor_purity_input.xlsx"
# UniProt A0A590UJS2 (GNAS, unreviewed): the current entry (proteome membership, Ensembl cross-reference) and fixed
# historical versions from UniSave (entry versions 1 and 9 carry sequence version 1; 10 is the first with sequence
# version 2; 34 is the version current on 25 December 2026)
get "https://rest.uniprot.org/uniprotkb/A0A590UJS2.json" "$OWN/uniprot/A0A590UJS2.json"
get "https://rest.uniprot.org/unisave/A0A590UJS2?format=json" "$OWN/uniprot/unisave.json"
for v in 1 9 10 34; do
  get "https://rest.uniprot.org/unisave/A0A590UJS2?format=fasta&versions=$v" "$OWN/uniprot/A0A590UJS2_v$v.fasta"
done
if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "done"
