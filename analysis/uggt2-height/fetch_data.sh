#!/usr/bin/env bash
# Download every public input used by analysis/uggt2-height.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/uggt2-height/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are open-access summary statistics or public web APIs; none needs a login. About 10 MB.
#
#   bash analysis/uggt2-height/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/uggt2-height/fetch_data.sh   # only check that the file URLs answer
#
# Sources
#   FinnGen R12 public data (Google Cloud bucket finngen-public-data-r12):
#     summary_stats/release/finngen_R12_HEIGHT_IRN.gz   height, inverse-normal transformed; remote tabix query of
#                                                       UGGT2 +/- about 1 Mb (GRCh38 chr13:94,800,000-97,060,000)
#     lof/data/finngen_R12_lof_variants.txt             the variants FinnGen's loss-of-function burden tests use per gene
#   GWAS Catalog harmonised summary statistics, GCST90475362 (Million Veteran Program, European ancestry, height;
#     Verma et al. 2024): remote tabix query of the same GRCh38 window
#     https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90475001-GCST90476000/GCST90475362/harmonised/
#   00_fetch_api.py (Python standard library only):
#     Genebass browser API (UK Biobank 394,841 exomes)  https://main.genebass.org/api/...
#     Ensembl REST: UGGT2 gene lookup (canonical protein length)
#     IMPC statistical-results Solr API: Uggt2 knockout body length and tibia length (with female and male P values)
#
# Needs curl, tabix (htslib; BB_TABIX to override, default: tabix next to BB_PYTHON, else PATH) and Python
# (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/uggt2-height/dl"
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
CHECK_ONLY="${CHECK_ONLY:-0}"
A=analysis/uggt2-height
FG=https://storage.googleapis.com/finngen-public-data-r12
FAILED=0

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

region() {  # region URL DEST REGION...   remote tabix query; the file's first line (column names) goes on top
  local url="$1" dest="$2"; shift 2
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $* -> $dest"
  local tmp; tmp=$(mktemp -d)
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode().rstrip('\r'))" \
    "$tmp/head.gz" > "$dest.part"
  local ok=0
  for attempt in 1 2 3 4 5 6 7 8; do   # public servers sometimes refuse connections; retry with back-off
    if ( cd "$tmp" && "$TABIX" "$url" "$@" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $*" >&2; exit 1; }
  grep -v '^#' "$tmp/rows.tsv" | tr -d '\r' >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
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

region "$FG/summary_stats/release/finngen_R12_HEIGHT_IRN.gz" "$DL/finngen/HEIGHT_IRN_UGGT2_1Mb.tsv" 13:94800000-97060000
get "$FG/lof/data/finngen_R12_lof_variants.txt" "$DL/finngen/finngen_R12_lof_variants.txt"
GC=https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90475001-GCST90476000/GCST90475362/harmonised
region "$GC/GCST90475362.h.tsv.gz" "$DL/mvp/GCST90475362_UGGT2_1Mb.tsv" 13:94800000-97060000

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
  echo "fetch_data.sh: all URLs answer"; exit 0
fi
"$PY" "$A/00_fetch_api.py"
echo "fetch_data.sh: done"
