#!/usr/bin/env bash
# Download every public input used by analysis/col9a3-retinal-detachment.
#
# Destinations follow shared/paths.py: DL = ${BB_DATA:-data}/col9a3-retinal-detachment/dl
# Run from the repository root. Files that already exist and are non-empty are kept (a symbolic link to an existing
# copy of the same public file counts). All inputs are open-access summary statistics or public web APIs.
#
#   bash analysis/col9a3-retinal-detachment/fetch_data.sh               # download what is missing (about 370 MB)
#   CHECK_ONLY=1 bash analysis/col9a3-retinal-detachment/fetch_data.sh  # only check that the sources answer
#
# Requires curl, tabix (htslib with remote-file support) and Python 3 (for the API pulls in 00_fetch_api.py).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/col9a3-retinal-detachment/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
A=analysis/col9a3-retinal-detachment
FAILED=0

check() {  # check URL: 1-byte range request
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL REGION DEST: the file's first (header) line, then a remote tabix query of a bgzipped, indexed file
  local url="$1" reg="$2" dest="$3"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  local tmp; tmp=$(mktemp -d)
  # the first 64 kB of the file hold the header line; save them before decompressing, so that closing the pipe after
  # one line cannot fail the download (the truncated gzip stream makes gzip complain, which is expected)
  curl -fsL -r 0-65535 -o "$tmp/head.gz" "$url"
  { gzip -dc < "$tmp/head.gz" 2>/dev/null || true; } | head -1 > "$dest.part"
  rm -f "$tmp/head.gz"
  # tabix caches the remote index in the working directory, so run it in a scratch directory.
  ( cd "$tmp" && tabix "$url" "$reg" ) >> "$dest.part"
  rm -rf "$tmp"
  if [ "$(wc -l < "$dest.part")" -lt 3 ]; then echo "ERROR: empty tabix result for $url $reg" >&2; exit 1; fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- FinnGen release R12 (public, GRCh38)
FG=https://storage.googleapis.com/finngen-public-data-r12
# Gene-level loss-of-function burden results (regenie burden test of stop-gained, frameshift and essential splice variants with MAF < 1%) for all
# 2,466 endpoints, and the list of variants in each gene's mask.
get "$FG/lof/data/finngen_R12_lof.txt.gz" "$DL/finngen_r12/finngen_R12_lof.txt.gz"
get "$FG/lof/data/finngen_R12_lof_variants.txt" "$DL/finngen_r12/finngen_R12_lof_variants.txt"
get "$FG/lof/finngen_R12_lof_readme" "$DL/finngen_r12/finngen_R12_lof_readme"
# Endpoint manifest (case and control counts).
get "$FG/summary_stats/finngen_R12_manifest.tsv" "$DL/finngen_r12/finngen_R12_manifest.tsv"
# Single-variant summary statistics around COL9A3 (chr20:62.30-63.30 Mb) for five eye endpoints.
REG="20:62300000-63300000"
for E in H7_RETINALBREAK H7_RETINALDETACH H7_RETINALDETACHBREAK H7_PERIPHRETINADEGEN H7_VITROTH; do
  region "$FG/summary_stats/release/finngen_R12_${E}.gz" "$REG" "$DL/finngen_r12/region_${E}.tsv"
done
# SuSiE fine-mapping (per-variant posterior inclusion probabilities). FinnGen fine-maps a 3 Mb region around the
# stop-gain (chr20:61,338,758-64,338,758), so the query spans chr20:61-65 Mb to return the whole region; 02_region.py
# checks that the region lies inside this window.
SUSIE_REG="chr20:61000000-65000000"
for E in H7_RETINALBREAK; do   # the detachment endpoint has no fine-mapped region here
  region "$FG/finemap/full/susie/finngen_R12_${E}.SUSIE.snp.bgz" "$SUSIE_REG" "$DL/finngen_r12/susie_${E}_chr20_61_65Mb.tsv"
done

# ---------------------------------------------------------------- Brock et al. 2026, PLoS Genetics, S3 Table
# Gene-level collapsing results for retinal detachment in UK Biobank genomes (European ancestry), published supplement.
get "https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=10.1371/journal.pgen.1012027.s008" \
    "$DL/brock2026/journal.pgen.1012027.s008.xlsx"

# ---------------------------------------------------------------- web APIs: Genebass (UK Biobank exomes), Ensembl REST
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://main.genebass.org/api/phenotypes"
  check "https://rest.ensembl.org/info/ping?content-type=application/json"
else
  $PY -I $A/00_fetch_api.py "$DL"
fi

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
echo "fetch_data.sh done"
