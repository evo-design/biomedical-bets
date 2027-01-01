#!/usr/bin/env bash
# Download every public input used by analysis/fgl1-preeclampsia.
#
# Destinations follow shared/paths.py: DL = ${BB_DATA:-data}/fgl1-preeclampsia/dl
# Run from the repository root. Files that already exist and are non-empty are kept. All inputs are open-access
# summary statistics or public web APIs (no login or data access agreement).
#
#   bash analysis/fgl1-preeclampsia/fetch_data.sh               # download what is missing (a few MB)
#   CHECK_ONLY=1 bash analysis/fgl1-preeclampsia/fetch_data.sh  # only check that the sources answer
#
# Requires curl, tabix (htslib with remote-file support) and Python 3 (for the API pulls in 00_fetch_api.py).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/fgl1-preeclampsia/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
A=analysis/fgl1-preeclampsia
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
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL REGION DEST: the file's first (header) line, then a remote tabix query of a bgzipped, indexed file
  local url="$1" reg="$2" dest="$3"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  # the first 64 kB go to a file first, so that head closing the pipe early can never interrupt curl
  curl -fsL -r 0-65535 -o "$dest.head" "$url"
  { gzip -dc < "$dest.head" 2>/dev/null || true; } | head -1 > "$dest.part"
  rm -f "$dest.head"
  local tmp; tmp=$(mktemp -d)
  # tabix caches the remote index in the working directory, so run it in a scratch directory.
  ( cd "$tmp" && tabix "$url" "$reg" ) >> "$dest.part"
  rm -rf "$tmp"
  if [ "$(wc -l < "$dest.part")" -lt 3 ]; then echo "ERROR: empty tabix result for $url $reg" >&2; exit 1; fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- FinnGen release R12 (public, GRCh38)
FG=https://storage.googleapis.com/finngen-public-data-r12
# Endpoint manifest (case and control counts).
get "$FG/summary_stats/finngen_R12_manifest.tsv" "$DL/finngen_r12/finngen_R12_manifest.tsv"
# Single-variant summary statistics for pre-eclampsia (O15_PREECLAMPS) within 1 Mb of the FGL1 frameshift
# (chr8:17,868,961, GRCh38).
region "$FG/summary_stats/release/finngen_R12_O15_PREECLAMPS.gz" "8:16868961-18868961" \
       "$DL/finngen_r12/region_O15_PREECLAMPS.tsv"
# The two FGL1 variants (frameshift chr8:17,868,961 and missense chr8:17,868,560) in five more pregnancy endpoints and
# two hypertension endpoints outside pregnancy (PheWeb, queried below, stores only results with P < 0.05).
for E in O15_PRE_OR_ECLAMPSIA O15_HYPTENSPREG O15_PREEC_OR_FETGRO O15_GESTAT_HYPERT O15_GESTAT_OEDEM_PREINUR \
         I9_HYPTENS I9_HYPTENSESS; do
  region "$FG/summary_stats/release/finngen_R12_${E}.gz" "8:17868500-17869000" "$DL/finngen_r12/fgl1_${E}.tsv"
done
# SuSiE fine-mapping of pre-eclampsia: credible-set summary and the variants in credible sets.
get "$FG/finemap/summary/finngen_R12_O15_PREECLAMPS.SUSIE.cred.summary.tsv" \
    "$DL/finngen_r12/finngen_R12_O15_PREECLAMPS.SUSIE.cred.summary.tsv"
get "$FG/finemap/summary/finngen_R12_O15_PREECLAMPS.SUSIE.snp.filter.tsv" \
    "$DL/finngen_r12/finngen_R12_O15_PREECLAMPS.SUSIE.snp.filter.tsv"

# ---------------------------------------------------------------- web APIs: FinnGen PheWeb R12, gnomAD v4.1,
# Ensembl REST (1000 Genomes LD), Genebass (UK Biobank exomes) and BioBank Japan PheWeb (pheweb.jp)
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://r12.finngen.fi/api/variant/8-17868961-A-AT"
  check "https://rest.ensembl.org/info/ping?content-type=application/json"
  check "https://main.genebass.org/api/phenotypes"
  check "https://pheweb.jp/api/variant/8-17726470-A-AT"
  check "https://gnomad.broadinstitute.org/"
else
  $PY -I $A/00_fetch_api.py "$DL"
fi

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
echo "fetch_data.sh done"
