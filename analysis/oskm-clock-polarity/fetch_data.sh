#!/usr/bin/env bash
# Download every public input of analysis/oskm-clock-polarity.
#
# Destination: DL = ${BB_DATA:-data}/oskm-clock-polarity. Run from the repository root. Files already present with the
# expected sha256 are kept; new downloads are checked against it. All inputs are open access (no login).
#
#   bash analysis/oskm-clock-polarity/fetch_data.sh                # download what is missing (about 3.3 GB)
#   CHECK_ONLY=1 bash analysis/oskm-clock-polarity/fetch_data.sh   # only check that every URL answers
#
# GEO_CACHE: optional colon-separated list of local folders holding copies of these files; a copy with the expected
# size and sha256 is linked instead of downloaded.
#
# Versions (sizes and last-modified dates on the GEO FTP site, checked December 27, 2026):
#   GSE165179 (Gill et al. 2022, maturation phase transient reprogramming of human dermal fibroblasts, EPIC arrays):
#     GSE165179_Matrix_processed_transient.txt.gz, 555,597,752 bytes, 2021-01-20; series matrix 7,691 bytes.
#   GSE40279 (Hannum et al. 2013, whole blood 450K, 656 people): GSE40279_average_beta.txt.gz, 1,223,258,643 bytes,
#     2012-08-21; series matrix 1,237,679,628 bytes (only its header is read).
#   GSE51954 (Vandiver et al. 2015, dermis and epidermis 450K): series matrix 310,614,949 bytes.
# GEO regenerates series matrices from time to time; if a checksum below no longer matches a fresh download, the
# script stops so that the change can be inspected.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/oskm-clock-polarity"
CHECK_ONLY="${CHECK_ONLY:-0}"
GEO_CACHE="${GEO_CACHE:-}"
F=https://ftp.ncbi.nlm.nih.gov/geo/series
FILES=(
  "GSE165179_Matrix_processed_transient.txt.gz|$F/GSE165nnn/GSE165179/suppl/GSE165179_Matrix_processed_transient.txt.gz|555597752|282986b9fcdbf6a897d6fbd32e925b438f4498e90c2e23c6619621d5a3a603e6"
  "GSE165179_series_matrix.txt.gz|$F/GSE165nnn/GSE165179/matrix/GSE165179_series_matrix.txt.gz|7691|fcb9c5e2877cff433eada697f439e5b871d441d0e24d5c87b5de53d91ad382a3"
  "GSE40279_average_beta.txt.gz|$F/GSE40nnn/GSE40279/suppl/GSE40279_average_beta.txt.gz|1223258643|d980065c653381ce29b5bfa54f462a1dd99853bb3796cccd0ec15d78043eb953"
  "GSE40279_series_matrix.txt.gz|$F/GSE40nnn/GSE40279/matrix/GSE40279_series_matrix.txt.gz|1237679628|1f6ef8b5ce08f9a5f1c09b047b36d1f3342757b6e8e19dce0398581bb76807eb"
  "GSE51954_series_matrix.txt.gz|$F/GSE51nnn/GSE51954/matrix/GSE51954_series_matrix.txt.gz|310614949|96a150de8cfdd0be69c89745c7f3413f5a44b541f2db5a828abad0ad39160b49"
)

if [ "$CHECK_ONLY" = "1" ]; then
  failed=0
  for spec in "${FILES[@]}"; do
    IFS='|' read -r f url size sha <<< "$spec"
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206|226) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; failed=$((failed + 1)) ;; esac
  done
  exit $failed
fi

size_ok() { [ -s "$1" ] && [ "$(stat -L -c %s "$1")" = "$2" ]; }
sha_of() { sha256sum "$1" | cut -d' ' -f1; }
mkdir -p "$DL"
for spec in "${FILES[@]}"; do
  IFS='|' read -r f url size sha <<< "$spec"
  dest="$DL/$f"
  if [ -e "$dest.sha256ok" ] && size_ok "$dest" "$size"; then continue; fi
  rm -f "$dest" "$dest.sha256ok"
  linked=0
  IFS=':' read -r -a caches <<< "$GEO_CACHE"
  for c in "${caches[@]}"; do
    if [ -n "$c" ] && size_ok "$c/$f" "$size" && [ "$(sha_of "$c/$f")" = "$sha" ]; then
      ln -s "$(readlink -f "$c/$f")" "$dest"; linked=1; break
    fi
  done
  if [ "$linked" = "0" ]; then
    echo "get  $url"
    curl -fL --retry 5 --retry-delay 20 -o "$dest.part" "$url"
    mv "$dest.part" "$dest"
  fi
  size_ok "$dest" "$size" || { echo "size mismatch for $dest" >&2; exit 1; }
  [ "$(sha_of "$dest")" = "$sha" ] || { echo "sha256 mismatch for $dest" >&2; exit 1; }
  touch "$dest.sha256ok"
done
echo "inputs ready in $DL"
