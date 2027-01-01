#!/usr/bin/env bash
# Download every public input used by analysis/vitamin-d-prescriptions.
#
# Destination: DL = ${BB_DATA:-data}/vitamin-d-prescriptions/dl. Run from the repository root. Files that already
# exist and are non-empty are skipped, so a second run downloads nothing. All inputs are open-access summary
# statistics; none needs a login.
#
#   bash analysis/vitamin-d-prescriptions/fetch_data.sh               # download what is missing (about 10 MB kept)
#   CHECK_ONLY=1 bash analysis/vitamin-d-prescriptions/fetch_data.sh  # only check that the URLs answer
#
# Sources
#   All of Us "All by All" (allbyall.researchallofus.org): genome-wide association results meta-analysed across
#     genetic ancestry groups; one JSON per variant and the phenotype table with case counts.
#   Pan-UKB (pan.ukbb.broadinstitute.org): rows at two positions of six per-phenotype flat files, read by HTTP range
#     requests guided by each file's tabix index (panukb_rows.py), and the phenotype manifest.
# The portals can be updated; the copies used for the page were downloaded on 25 December 2026 and are kept in DL.
#
# Variants: CYP2R1 rs117913124 11-14879385-G-A (GRCh38; GRCh37 11:14900931); GC rs4588 4-71752606-G-T (GRCh38;
# GRCh37 4:72618323).
#
# Needs curl and Python 3 (standard library only for the Pan-UKB reader).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA="${BB_DATA:-data}"
DL="$DATA/vitamin-d-prescriptions/dl"
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 180 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors --max-time 600 -o "$dest.part" "$url"
  [ -s "$dest.part" ] || { echo "empty download: $url" >&2; exit 1; }
  mv "$dest.part" "$dest"
  sleep 1
}

rows() {  # rows URL DEST CHROM:POS...: rows of single positions read by HTTP range requests (panukb_rows.py)
  local url="$1" dest="$2"; shift 2
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "rows $url $* -> $dest"
  "$PY" -I "$HERE/panukb_rows.py" "$url" "$dest.part" "$@"
  [ -s "$dest.part" ] || { echo "no rows written for $url" >&2; exit 1; }
  mv "$dest.part" "$dest"
}

AOU=https://allbyall.researchallofus.org/api
PAN=https://pan-ukb-us-east-1.s3.amazonaws.com

get "$AOU/analyses?ancestry_group=meta" "$DL/aou/analyses_meta.json"
for v in 11-14879385-G-A 4-71752606-G-T; do
  get "$AOU/variants/associations/phewas/$v/full?ancestry_group=meta&sequencing_type=genome" "$DL/aou/$v.json"
done

get "$PAN/sumstats_release/phenotype_manifest.tsv.bgz" "$DL/panukb/phenotype_manifest.tsv.bgz"
REG="11:14900931 4:72618323"
for f in biomarkers-30890-both_sexes-irnt icd10-E55-both_sexes prescriptions-colecalciferol-both_sexes \
         prescriptions-vitamin_D_derivative-both_sexes categorical-20003-both_sexes-1140870954 \
         categorical-6155-both_sexes-4; do
  # shellcheck disable=SC2086
  rows "$PAN/sumstats_flat_files/$f.tsv.bgz" "$DL/panukb/$f.tsv" $REG
done

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
