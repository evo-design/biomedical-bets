#!/usr/bin/env bash
# Download the public inputs of analysis/rpl22-neojunction. Run from the repository root:
#   bash analysis/rpl22-neojunction/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/rpl22-neojunction/fetch_data.sh  # only check that each URL answers
# Destinations follow shared/paths.py: PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public} (shared GENCODE and hg38) and
# OWN = ${BB_DATA:-data}/rpl22-neojunction (Snaptron sample tables). Existing non-empty files are kept. If another
# analysis in this repository has already downloaded the same Snaptron sample table, it is hard-linked instead of
# downloaded again (same file, same URL).
# Junction counts are fetched afterwards by 01_fetch_snaptron.py from the Snaptron web API
# (https://snaptron.cs.jhu.edu/; compilations gtexv2 = GTEx v8, tcgav2 = TCGA, srav3h = SRA human; all recount3).
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/rpl22-neojunction"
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

# GENCODE release 44 (GRCh38): RPL22 MANE exons and processed-pseudogene annotation for the k-mer scan
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
# hg38 reference (UCSC); unpacked once
if [ "$CHECK_ONLY" = "1" ] || [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  if [ "$CHECK_ONLY" != "1" ]; then gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa.part" && mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"; fi
else
  echo "have $PUB/hg38/hg38.fa"
fi
# Snaptron sample metadata: GTEx v8 (tissue, centre, extraction batch), TCGA (project, sample type, case, read length,
# junction coverage), SRA human (study, titles, attributes, spot length, layout; about 1.1 GB)
for comp in gtexv2 tcgav2 srav3h; do
  dest="$OWN/snaptron/${comp}_samples.tsv"
  cached="$DATA/splice-junction-gates/snaptron/${comp}_samples.tsv"
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$dest" ] && [ -s "$cached" ]; then
    ln "$cached" "$dest" 2>/dev/null || cp "$cached" "$dest"
    echo "link $cached -> $dest"
  fi
  get "https://snaptron.cs.jhu.edu/data/$comp/samples.tsv" "$dest"
done
if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "done"
