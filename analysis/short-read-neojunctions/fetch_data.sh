#!/usr/bin/env bash
# Download the public inputs of analysis/short-read-neojunctions. Run from the repository root:
#   bash analysis/short-read-neojunctions/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/short-read-neojunctions/fetch_data.sh  # only check that each URL answers
# Destinations follow shared/paths.py: PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public} (shared GENCODE and hg38) and
# OWN = ${BB_DATA:-data}/short-read-neojunctions (Snaptron sample tables). Existing non-empty files are kept. If another
# analysis in this repository has already downloaded the same Snaptron sample table, it is hard-linked instead of
# downloaded again (same file, same URL).
# Junction counts are fetched afterwards by 02_fetch_snaptron.py from the Snaptron web API
# (https://snaptron.cs.jhu.edu/; compilations tcgav2 = TCGA, srav3h = SRA human; both from recount3 alignments).
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/short-read-neojunctions"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
mkdir -p "$PUB/raw" "$PUB/hg38" "$OWN/snaptron/junctions" "$DATA/logs"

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
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# GENCODE release 44 (GRCh38): MANE Select exons of RPL22 and RPL7 (junction sequences) and gene annotation of hits
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
# hg38 reference (UCSC); unpacked once
if [ "$CHECK_ONLY" = "1" ] || [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  if [ "$CHECK_ONLY" != "1" ]; then gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa.part" && mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"; fi
else
  echo "have $PUB/hg38/hg38.fa"
fi
# Snaptron sample metadata: TCGA (project, sample type, case, aliquot barcode with centre code, read length, junction
# coverage) and SRA human (study, layout, read length; about 1.1 GB)
for comp in tcgav2 srav3h; do
  dest="$OWN/snaptron/${comp}_samples.tsv"
  for cached in "$DATA/rpl22-neojunction/snaptron/${comp}_samples.tsv" "$DATA/splice-junction-gates/snaptron/${comp}_samples.tsv"; do
    if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$dest" ] && [ -s "$cached" ]; then
      ln "$cached" "$dest" 2>/dev/null || cp "$cached" "$dest"
      echo "link $cached -> $dest"
    fi
  done
  get "https://snaptron.cs.jhu.edu/data/$comp/samples.tsv" "$dest"
done
# GTEx v8 median TPM per tissue (choice of the 100 most highly expressed non-ribosomal control genes)
mkdir -p "$OWN/gtex"
GTEXF="GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
cached="$DATA/lems-antigen-window/dl/gtex/$GTEXF"
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$OWN/gtex/$GTEXF" ] && [ -s "$cached" ]; then
  ln "$cached" "$OWN/gtex/$GTEXF" 2>/dev/null || cp "$cached" "$OWN/gtex/$GTEXF"
  echo "link $cached -> $OWN/gtex/$GTEXF"
fi
get "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/$GTEXF" "$OWN/gtex/$GTEXF"
if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "done"
