#!/usr/bin/env bash
# Download the public NHANES files used by analysis/cytoplasmic-ana-globulin.
#
# Destination: DL = ${BB_DATA:-data}/cytoplasmic-ana-globulin. Run from the repository root. The files, their survey
# cycle, size and SHA-256 are listed in inputs.tsv next to this script. The .xpt files come from the CDC NHANES public
# data pages (https://wwwn.cdc.gov/nchs/nhanes/), open access, as SAS transport files:
#   https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/<cycle>/DataFiles/<file>
# and the four .dat files (cycle "linked_mortality", used only by the exploratory screen) are the NCHS public-use
# linked mortality files:
#   https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/<file>
# Files that already exist with the expected SHA-256 are skipped; a file whose hash differs stops the script, because
# CDC occasionally revises a release (the hashes are those of the copies used for the page, checked against the live
# CDC files on December 25, 2026, and for the screen's inputs on December 28, 2026).
#
#   bash analysis/cytoplasmic-ana-globulin/fetch_data.sh                # download what is missing (about 47 MB)
#   CHECK_ONLY=1 bash analysis/cytoplasmic-ana-globulin/fetch_data.sh   # only check that every URL answers
#   NHANES_CACHE=/some/dir bash ...                                     # copy files of the right hash from a local copy
set -euo pipefail

A=analysis/cytoplasmic-ana-globulin
DL="${BB_DATA:-data}/cytoplasmic-ana-globulin"
CHECK_ONLY="${CHECK_ONLY:-0}"
NHANES_CACHE="${NHANES_CACHE:-}"
BASE=https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public
MORT=https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality
mkdir -p "$DL"

tail -n +2 "$A/inputs.tsv" | while IFS=$'\t' read -r file cycle bytes sha content; do
  if [ "$cycle" = "linked_mortality" ]; then url="$MORT/$file"; else url="$BASE/$cycle/DataFiles/$file"; fi
  dest="$DL/$file"
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    continue
  fi
  if [ -s "$dest" ] && [ "$(sha256sum "$dest" | cut -d' ' -f1)" = "$sha" ]; then
    continue
  fi
  rm -f "$dest"
  if [ -n "$NHANES_CACHE" ] && [ -s "$NHANES_CACHE/$file" ] \
     && [ "$(sha256sum "$NHANES_CACHE/$file" | cut -d' ' -f1)" = "$sha" ]; then
    cp "$NHANES_CACHE/$file" "$dest"
    echo "copy $NHANES_CACHE/$file -> $dest"
    continue
  fi
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  got=$(sha256sum "$dest.part" | cut -d' ' -f1)
  if [ "$got" != "$sha" ]; then
    echo "SHA-256 mismatch for $url: expected $sha, got $got (CDC may have revised the file)" >&2
    exit 1
  fi
  mv "$dest.part" "$dest"
done
echo "inputs ready in $DL"
