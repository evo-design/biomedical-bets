#!/usr/bin/env bash
# Download every public input used by analysis/catheter-arm-fatty-acids.
#
# Destination: DL = ${BB_DATA:-data}/catheter-arm-fatty-acids. Run from the repository root. Files that already exist
# and are non-empty are skipped. Both inputs are open access (no login).
#
#   bash analysis/catheter-arm-fatty-acids/fetch_data.sh                # download what is missing (about 2.5 MB)
#   CHECK_ONLY=1 bash analysis/catheter-arm-fatty-acids/fetch_data.sh   # only check that every URL answers
#
# Local copies: MW_CACHE (a directory holding ST000763.mwtab.txt) and SUPP_CACHE (a directory holding supp.xlsx and
# supp.docx) are linked instead of downloaded when they hold files of the expected size.
#
# Versions (checked 24 December 2026):
#   ST000763 (project PR000551), version 1, revision 1, released 2017-12-06, no later revision listed. The mwTab text
#     served by the REST interface on 24 December 2026 is 1,560,376 bytes (sha256 checked below).
#   Coursen et al. 2024 supplement, figshare article 25511572 version 2 (published 2024-05-10); md5 sums are the ones
#     figshare supplies for each file.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/catheter-arm-fatty-acids"
CHECK_ONLY="${CHECK_ONLY:-0}"
MW_CACHE="${MW_CACHE:-}"
SUPP_CACHE="${SUPP_CACHE:-}"

MW_URL="https://www.metabolomicsworkbench.org/rest/study/study_id/ST000763/mwtab/txt"
MW_SHA256="aae57bfbd5b18525e194b3eaa41ac2794fdc9e3359778477e7122df6efb9e1fa"
XLSX_URL="https://ndownloader.figshare.com/files/46226985"
XLSX_MD5="0cbddf6a9b5f3e2b6e122ac8e0bd6965"
DOCX_URL="https://ndownloader.figshare.com/files/46226982"
DOCX_MD5="26909136cc58f07c13f967da51793265"

check_url() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; return 1 ;; esac
}

verify() {  # verify FILE KIND(sha256|md5) SUM
  local got
  if [ "$2" = sha256 ]; then got=$(sha256sum "$1" | cut -d' ' -f1); else got=$(md5sum "$1" | cut -d' ' -f1); fi
  if [ "$got" != "$3" ]; then echo "checksum mismatch for $1 ($2 $got, expected $3)" >&2; exit 1; fi
}

get() {  # get URL DEST KIND SUM [LOCAL_COPY]
  local url="$1" dest="$2" kind="$3" sum="$4" local_copy="${5:-}"
  if [ -s "$dest" ]; then verify "$dest" "$kind" "$sum"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    verify "$local_copy" "$kind" "$sum"
    ln -s "$(readlink -f "$local_copy")" "$dest"
    return 0
  fi
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 --max-time 600 -o "$dest.part" "$url"
  verify "$dest.part" "$kind" "$sum"
  mv "$dest.part" "$dest"
}

if [ "$CHECK_ONLY" = "1" ]; then
  failed=0
  for u in "$MW_URL" "$XLSX_URL" "$DOCX_URL"; do check_url "$u" || failed=$((failed + 1)); done
  exit $failed
fi

# Metabolomics Workbench ST000763: mwTab text with sample factors and all four data blocks
get "$MW_URL" "$DL/ST000763.mwtab.txt" sha256 "$MW_SHA256" "${MW_CACHE:+$MW_CACHE/ST000763.mwtab.txt}"
# Coursen et al. 2024 (Am J Physiol Lung Cell Mol Physiol 327:L54-L64), supplementary Excel and Word files
get "$XLSX_URL" "$DL/coursen2024_supp.xlsx" md5 "$XLSX_MD5" "${SUPP_CACHE:+$SUPP_CACHE/supp.xlsx}"
get "$DOCX_URL" "$DL/coursen2024_supp.docx" md5 "$DOCX_MD5" "${SUPP_CACHE:+$SUPP_CACHE/supp.docx}"
echo "inputs ready in $DL"
