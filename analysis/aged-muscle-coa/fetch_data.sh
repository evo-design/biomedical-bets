#!/usr/bin/env bash
# Download the public input of analysis/aged-muscle-coa.
#
# Destination: DL = ${BB_DATA:-data}/aged-muscle-coa. Run from the repository root. A file that already exists and is
# non-empty is checksummed and kept. The input is open access (no login).
#
#   bash analysis/aged-muscle-coa/fetch_data.sh                # download what is missing (about 1 MB)
#   CHECK_ONLY=1 bash analysis/aged-muscle-coa/fetch_data.sh   # only check that the URL answers
#
# Local copy: MW_CACHE (a directory holding ST003188.mwtab.txt or ST003188_mwtab.txt) is copied instead of downloaded
# when its file has the expected checksum (copied, not linked: the file is small).
#
# Version (checked December 27, 2026): Metabolomics Workbench ST003188 (project PR001984, analysis AN005236),
# "A metabolic atlas of mouse aging", version 1, revision 1, submitted 2024-05-04, released 2025-11-18, license
# CC BY-NC-ND 4.0. The mwTab text served by the REST interface is 1,024,797 bytes (sha256 below).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/aged-muscle-coa"
CHECK_ONLY="${CHECK_ONLY:-0}"
MW_CACHE="${MW_CACHE:-}"

MW_URL="https://www.metabolomicsworkbench.org/rest/study/study_id/ST003188/mwtab/txt"
MW_SHA256="e59ee8cbc60e663bc54679839244fd6aad24d0f587ab1be192a71c3345c04e93"

if [ "$CHECK_ONLY" = "1" ]; then
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$MW_URL" || true)
  case "$code" in 200|206) echo "ok   $code  $MW_URL" ;; *) echo "FAIL $code  $MW_URL" >&2; exit 1 ;; esac
  exit 0
fi

verify() {  # verify FILE SHA256
  local got
  got=$(sha256sum "$1" | cut -d' ' -f1)
  if [ "$got" != "$2" ]; then echo "checksum mismatch for $1 (sha256 $got, expected $2)" >&2; exit 1; fi
}

dest="$DL/ST003188.mwtab.txt"
mkdir -p "$DL"
if [ -s "$dest" ]; then
  verify "$dest" "$MW_SHA256"
else
  local_copy=""
  for f in "${MW_CACHE:+$MW_CACHE/ST003188.mwtab.txt}" "${MW_CACHE:+$MW_CACHE/ST003188_mwtab.txt}"; do
    if [ -n "$f" ] && [ -s "$f" ]; then local_copy="$f"; break; fi
  done
  if [ -n "$local_copy" ]; then
    verify "$local_copy" "$MW_SHA256"
    cp "$local_copy" "$dest"
  else
    echo "get  $MW_URL -> $dest"
    curl -fL --retry 3 --retry-delay 10 --max-time 600 -o "$dest.part" "$MW_URL"
    verify "$dest.part" "$MW_SHA256"
    mv "$dest.part" "$dest"
  fi
fi
echo "input ready in $DL"
