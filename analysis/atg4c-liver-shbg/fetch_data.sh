#!/usr/bin/env bash
# Download every public input used by analysis/atg4c-liver-shbg.
#
# Destination: DL = ${BB_DATA:-data}/atg4c-liver-shbg/dl (see shared/paths.py). Run from the repository root. Files
# that already exist and are non-empty are kept, so a second run downloads nothing. All inputs are public (Genebass
# API; FinnGen release 12 public summary statistics) and need no login.
#
#   bash analysis/atg4c-liver-shbg/fetch_data.sh               # download what is missing (about 20 MB)
#   CHECK_ONLY=1 bash analysis/atg4c-liver-shbg/fetch_data.sh  # only check that the file URLs answer
#
# The FinnGen laboratory-value files are bgzipped and tabix-indexed on the public bucket, so only the rows covering the
# two ATG4C loss-of-function variants are read, by remote tabix query. Needs curl, tabix (htslib; BB_TABIX to
# override, default: tabix next to BB_PYTHON, else PATH) and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/atg4c-liver-shbg/dl"
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
A=analysis/atg4c-liver-shbg
CHECK_ONLY="${CHECK_ONLY:-0}"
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

FG=https://storage.googleapis.com/finngen-public-data-r12
# ------------------------------------------------ FinnGen R12 predicted loss-of-function variant list (per gene)
get "$FG/lof/data/finngen_R12_lof_variants.txt" "$DL/finngen/finngen_R12_lof_variants.txt"

# ------------------------------------------------ FinnGen R12 Kanta laboratory values (rank-normalized), rows in
# chr1:62,819,215-62,834,058 (GRCh38), which holds both ATG4C variants of the LoF list. OMOP ids: 3013721 AST,
# 3035995 ALP, 3026910 GGT, 3006923 ALT, 3004248 SHBG, 3017446 testosterone.
for LAB in 3013721 3035995 3026910 3006923 3004248 3017446; do
  region "$FG/lab_values/summary_stats/finngen_R12_${LAB}.gz" "$DL/finngen/lab_${LAB}_atg4c.tsv" 1:62819215-62834058
done

# ------------------------------------------------ Genebass API (UK Biobank 394,841 exomes): see 00_fetch_api.py
if [ "$CHECK_ONLY" != "1" ]; then
  "$PY" "$A/00_fetch_api.py"
fi
if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
