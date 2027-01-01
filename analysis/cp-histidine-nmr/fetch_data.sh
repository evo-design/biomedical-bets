#!/usr/bin/env bash
# Download every public input used by analysis/cp-histidine-nmr.
#
# Destination (shared/paths.py): DL = ${BB_DATA:-data}/cp-histidine-nmr/dl. Run from the repository root. Files that
# already exist and are non-empty are kept, so a second run only checks. All inputs are open access.
#
#   bash analysis/cp-histidine-nmr/fetch_data.sh               # whole files and PheWeb records (about 1.3 GB)
#   bash analysis/cp-histidine-nmr/fetch_data.sh rows          # rows at results/regions.txt (written by 01_ukb.py)
#   CHECK_ONLY=1 bash analysis/cp-histidine-nmr/fetch_data.sh  # only check that every source answers
#
# Inputs (GWAS Catalog summary statistics for plasma or serum histidine; GRCh38)
#   Whole files (md5 checked):
#     GCST90501120  UK Biobank, Nightingale NMR (Zoodsma et al. 2025), harmonised
#     GCST90449390  Estonian Biobank, Nightingale NMR (Tambets et al. 2026), as submitted (no tabix index)
#     GCST90010730  serum meta-analysis across platforms (Lotta et al. 2021), harmonised (P values only, no index)
#   Rows at the UK Biobank leads and the named variants, by remote tabix ("rows" stage):
#     GCST90301974  NMR meta-analysis of up to 33 cohorts (Karjalainen et al. 2024), harmonised
#     GCST90200377  CLSA, Metabolon mass spectrometry (Chen et al. 2023), harmonised
#   NMR meta-analysis PheWeb of UK Biobank and Estonian Biobank (Tambets et al. 2026), variant API, five variants.
# Needs curl and tabix (htslib; BB_TABIX to override); aria2c is used for whole files when installed.
set -euo pipefail

stage="${1:-files}"
DATA="${BB_DATA:-data}"
DL="$DATA/cp-histidine-nmr/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
TABIX="${BB_TABIX:-tabix}"
GWAS=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
PHEWEB=https://nmrmeta.gi.ut.ee/api/variant
REGIONS=analysis/cp-histidine-nmr/results/regions.txt
FAILED=0
mkdir -p "$DL"/{gwas,rows,pheweb}

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [MD5] (whole file)
  local url="$1" dest="$2" md5="${3:-}" got
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ ! -s "$dest" ]; then
    echo "get  $url -> $dest"
    if command -v aria2c > /dev/null; then   # two connections when aria2c is available (the server is slow per connection)
      aria2c -q -x 2 -s 2 --max-tries=20 --retry-wait=30 --allow-overwrite=true --auto-file-renaming=false \
        -d "$(dirname "$dest")" -o "$(basename "$dest").part" "$url"
    else
      curl -fsSL --retry 5 --retry-delay 30 --retry-all-errors -o "$dest.part" "$url"
    fi
    mv "$dest.part" "$dest"
  else
    echo "have $dest"
  fi
  if [ -n "$md5" ]; then
    got=$(md5sum < "$dest" | cut -d' ' -f1)
    [ "$got" = "$md5" ] || { echo "ERROR: $dest has md5 $got, expected $md5" >&2; exit 1; }
  fi
}

gwas_dir() {  # GWAS Catalog directory of an accession
  local acc="$1" n lo
  n=$((10#${acc#GCST})); lo=$(( (n - 1) / 1000 * 1000 + 1 ))
  printf '%s/GCST%08d-GCST%08d/%s' "$GWAS" "$lo" $((lo + 999)) "$acc"
}

tabix_rows() {  # tabix_rows ACC: header plus rows at REGIONS of the harmonised file, by remote tabix (one region per
  # request, each retried, because the server drops connections during long multi-region reads)
  local acc="$1" url dest tmp t c a b out
  url="$(gwas_dir "$acc")/harmonised/$acc.h.tsv.gz"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  dest="$DL/rows/$acc.tsv"
  # cached rows are kept only if they were read at the same regions
  if [ -s "$dest" ] && cmp -s "$REGIONS" "$dest.regions"; then echo "have $dest"; return 0; fi
  echo "tabix $url -> $dest"
  tmp=$(mktemp -d)
  for t in 1 2 3 4 5 6; do
    if curl -fsS --max-time 120 -r 0-262143 -o "$tmp/head.gz" "$url" && curl -fsS --max-time 300 -o "$tmp/$acc.h.tsv.gz.tbi" "$url.tbi"; then
      break
    fi
    echo "retry $t for $url (header and index)" >&2; sleep $((20 * t))
    [ "$t" = 6 ] && { echo "FAILED $url" >&2; rm -rf "$tmp"; exit 1; }
  done
  (gzip -dc "$tmp/head.gz" 2>/dev/null || true) | head -1 > "$tmp/hdr.tsv"
  [ -s "$tmp/hdr.tsv" ] || { echo "no header for $url" >&2; rm -rf "$tmp"; exit 1; }
  : > "$tmp/rows.tsv"
  while read -r c a b; do
    for t in 1 2 3 4 5 6 7 8; do
      if out=$(cd "$tmp" && "$TABIX" "$url" "$c:$a-$b" 2> "$tmp/err"); then
        [ -n "$out" ] && printf '%s\n' "$out" >> "$tmp/rows.tsv"
        break
      fi
      echo "retry $t for $c:$a ($(head -c 200 "$tmp/err"))" >&2; sleep $((10 * t))
      [ "$t" = 8 ] && { echo "FAILED $url at $c:$a" >&2; rm -rf "$tmp"; exit 1; }
    done
  done < "$REGIONS"
  [ -s "$tmp/rows.tsv" ] || { echo "no rows for $url" >&2; rm -rf "$tmp"; exit 1; }
  sort -k1,1V -k2,2n "$tmp/rows.tsv" | cat "$tmp/hdr.tsv" - > "$dest.part"; mv "$dest.part" "$dest"
  cp "$REGIONS" "$dest.regions"; rm -rf "$tmp"
}

case "$stage" in
  files)
    get "$(gwas_dir GCST90501120)/harmonised/GCST90501120.h.tsv.gz" "$DL/gwas/GCST90501120.h.tsv.gz" \
        0a3225af273b61c0013a86b393a4ac26
    get "$(gwas_dir GCST90449390)/GCST90449390.tsv.gz" "$DL/gwas/GCST90449390.tsv.gz" \
        3a5ec3c021ed8f81695efcfb7bdce043
    get "$(gwas_dir GCST90010730)/harmonised/33414548-GCST90010730-EFO_0009769.h.tsv.gz" \
        "$DL/gwas/33414548-GCST90010730-EFO_0009769.h.tsv.gz" 55861b809208e64850bed7e3ba67d4dc
    for v in 3-149183074-A-C 3-149212164-T-A 3-149198428-G-A 13-51944145-G-T 13-52694391-A-T; do
      get "$PHEWEB/$v" "$DL/pheweb/$v.json"
    done
    ;;
  rows)
    if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$REGIONS" ]; then
      echo "ERROR: $REGIONS is missing; run 01_ukb.py first" >&2; exit 1
    fi
    tabix_rows GCST90301974
    sleep 5
    tabix_rows GCST90200377
    ;;
  *) echo "usage: $0 [files|rows]" >&2; exit 2 ;;
esac

if [ "$CHECK_ONLY" = "1" ]; then
  if [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
  echo "all sources answered"
fi
