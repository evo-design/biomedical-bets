#!/usr/bin/env bash
# Download every public input used by analysis/thbs3-body-fat.
#
# Destination: DL = ${BB_DATA:-data}/thbs3-body-fat/dl (see shared/paths.py). Run from the repository root. Files
# that already exist and are non-empty are kept, so a second run downloads nothing. All inputs are public and need
# no login.
#
#   bash analysis/thbs3-body-fat/fetch_data.sh               # download what is missing (about 40 MB)
#   CHECK_ONLY=1 bash analysis/thbs3-body-fat/fetch_data.sh  # only check that the file URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/thbs3-body-fat/dl"
PY="${BB_PYTHON:-python3}"
A=analysis/thbs3-body-fat
CHECK_ONLY="${CHECK_ONLY:-0}"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    curl -sfL -A "Mozilla/5.0" -r 0-0 -o /dev/null -w "%{http_code}  $url\n" "$url"; return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL -A "Mozilla/5.0" --retry 10 --retry-delay 20 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ Kosmicki et al. 2026 (rare-variant genetics of height),
# medRxiv 10.64898/2026.06.22.26355163, supplementary tables (media-2.xlsx). Table S4 lists the 207 genes whose rare
# variants associate with height; Table S27 holds the PheWAS of those genes in UK Biobank (impedance rows used).
get "https://www.medrxiv.org/content/medrxiv/early/2026/06/24/2026.06.22.26355163/DC2/embed/media-2.xlsx" \
    "$DL/kosmicki/media-2.xlsx"

# ------------------------------------------------ Genebass API (UK Biobank 394,841 exomes): see 00_fetch_api.py
if [ "$CHECK_ONLY" != "1" ]; then
  "$PY" "$A/00_fetch_api.py"
fi
echo "fetch_data.sh: done"
