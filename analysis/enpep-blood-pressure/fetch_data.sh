#!/usr/bin/env bash
# Download every public input used by analysis/enpep-blood-pressure.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/enpep-blood-pressure/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are open-access public summary statistics; none needs a login or a data access agreement.
#
#   bash analysis/enpep-blood-pressure/fetch_data.sh               # download what is missing (a few MB)
#   CHECK_ONLY=1 bash analysis/enpep-blood-pressure/fetch_data.sh  # only check that the file URLs answer
#
# The three full summary-statistics files are bgzipped and tabix-indexed on their public servers, so only the rows
# needed are read, by remote tabix query (htslib fetches the index and the few compressed blocks that cover the
# region). To keep the whole files instead, download the listed URLs and their .tbi files.
#
# Needs curl, the tabix command (htslib; BB_TABIX to override) and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/enpep-blood-pressure/dl"
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
A=analysis/enpep-blood-pressure
FAILED=0

check() {  # check URL: ask for the first byte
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
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL DEST REGION...   remote tabix query; the file's first line (column names) goes on top
  local url="$1" dest="$2"; shift 2
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $* -> $dest"
  local tmp; tmp=$(mktemp -d)
  # Column names: GWAS-SSF files keep them as an unprefixed first line, which tabix does not return.
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode())" \
    "$tmp/head.gz" > "$dest.part"
  local ok=0
  for attempt in 1 2 3 4 5 6 7 8; do   # the EBI server sometimes refuses connections; retry with back-off
    if ( cd "$tmp" && "$TABIX" "$url" "$@" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $*" >&2; exit 1; }
  cat "$tmp/rows.tsv" >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ GWAS Catalog full summary statistics (harmonised, GRCh38)
EBI=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
# CSF SomaScan pQTL for glutamyl aminopeptidase (ENPEP), Western et al. 2024, GCST90422728 (2,721 Europeans):
# every variant in the 300-kb window chr4:110,300,000-110,600,000 around ENPEP.
W=$EBI/GCST90422001-GCST90423000/GCST90422728/harmonised
get    "$W/GCST90422728.h.tsv.gz-meta.yaml" "$DL/sumstats/GCST90422728.h.tsv.gz-meta.yaml"
region "$W/GCST90422728.h.tsv.gz" "$DL/sumstats/GCST90422728_enpep_window.tsv" 4:110300000-110600000
# Systolic blood pressure in UK Biobank, Teixeira et al. 2024, GCST90310304 (286,581 Europeans): rows at rs33966350.
S=$EBI/GCST90310001-GCST90311000/GCST90310304/harmonised
get    "$S/GCST90310304.h.tsv.gz-meta.yaml" "$DL/sumstats/GCST90310304.h.tsv.gz-meta.yaml"
region "$S/GCST90310304.h.tsv.gz" "$DL/sumstats/GCST90310304_rs33966350.tsv" 4:110510283-110510293

# ------------------------------------------------ FinnGen release R12 (public summary statistics, Google Cloud)
# Hypertension (I9_HYPTENS): rows at rs33966350 (chr4:110510288) and rs6818198 (chr4:110434637). The manifest gives
# case and control counts.
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
get    "$FG/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
region "$FG/release/finngen_R12_I9_HYPTENS.gz" "$DL/finngen/finngen_R12_I9_HYPTENS_enpep.tsv" \
       4:110510288-110510288 4:110434637-110434637

# ------------------------------------------------ public web APIs (GWAS Catalog REST v2, GTEx portal v10,
# Open Targets Platform, Ensembl REST/VEP). Each response is cached as JSON under $DL/api/.
if [ "$CHECK_ONLY" != "1" ]; then
  "$PY" "$A/00_fetch_api.py"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
