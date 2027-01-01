#!/usr/bin/env bash
# Download the public files used by analysis/zoo-necropsy-names.
#
# Destination follows shared/paths.py: DATA = ${BB_DATA:-data}/zoo-necropsy-names
#   compton/  the data and tree released with Compton et al. 2025 (Cancer Discovery), from the authors' GitHub
#             repository zacharycompton/cancerAcrossVertebrates at its last commit (4819e09, September 4, 2024):
#               cleanPath.species-cancer-prevalence-data.csv     public record-level necropsy file (one row per animal,
#                                                               with the zoo's own source name and the assigned species)
#               species-cancer-prevalence-data.csv               species table used in the paper's models
#               data-description-species-cancer-prevalence-data.txt  column legend
#               min20Fixed516.nwk                                the paper's phylogeny
#   gbif/     GBIF species-search answers for each zoo name, written by 02_gbif.py (not by this script)
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/zoo-necropsy-names/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/zoo-necropsy-names/fetch_data.sh   # only check that each URL answers
#
# Files were downloaded on December 27, 2026 (UTC); 01_pairs.py records their SHA-256 in results/input_sha256.tsv.
set -euo pipefail
DATA="${BB_DATA:-data}/zoo-necropsy-names"
CHECK_ONLY="${CHECK_ONLY:-0}"
GH=https://raw.githubusercontent.com/zacharycompton/cancerAcrossVertebrates/4819e0933358c5fc7eab483a0c05161ea8c074b7

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

for f in cleanPath.species-cancer-prevalence-data.csv species-cancer-prevalence-data.csv \
         data-description-species-cancer-prevalence-data.txt min20Fixed516.nwk; do
  get "$GH/$f" "$DATA/compton/$f"
done
echo "fetch_data.sh done"
