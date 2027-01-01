#!/usr/bin/env bash
# Download the public inputs of analysis/splice-junction-gates. Run from the repository root:
#   bash analysis/splice-junction-gates/fetch_data.sh             # download what is missing
#   CHECK_ONLY=1 bash analysis/splice-junction-gates/fetch_data.sh   # only check that each URL answers
# Destinations follow shared/paths.py: PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public} (shared GENCODE and hg38) and
# OWN = ${BB_DATA:-data}/splice-junction-gates (Snaptron sample tables). Existing non-empty files are kept.
# Junction counts are fetched afterwards by 01_fetch_snaptron.py from the Snaptron web API
# (https://snaptron.cs.jhu.edu/; compilations tcgav2 = TCGA, gtexv2 = GTEx v8, srav3h = SRA human; recount3).
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/splice-junction-gates"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
mkdir -p "$PUB/raw" "$PUB/hg38" "$OWN/snaptron/junctions" "$OWN/raw" "$DATA/logs"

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

# GENCODE release 44 (GRCh38): MANE exons, RAC1 processed pseudogenes, construct coordinates
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
# hg38 reference (UCSC); unpacked once, indexed by pyfaidx on first use
if [ "$CHECK_ONLY" = "1" ] || [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  if [ "$CHECK_ONLY" != "1" ]; then gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa.part" && mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"; fi
else
  echo "have $PUB/hg38/hg38.fa"
fi
# Snaptron sample metadata: TCGA (project, sample type, patient), GTEx v8 (tissue), SRA human (study, titles,
# attributes; about 1.1 GB)
for comp in tcgav2 gtexv2 srav3h; do
  get "https://snaptron.cs.jhu.edu/data/$comp/samples.tsv" "$OWN/snaptron/${comp}_samples.tsv"
done
# TCGA PanCanAtlas ABSOLUTE purity calls (Taylor et al. 2018, Cancer Cell), GDC publication file
get https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5 \
    "$OWN/raw/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "done"
