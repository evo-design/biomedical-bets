#!/usr/bin/env bash
# Download every public input used by analysis/pafah1b2-garp.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (BioGRID ORCS, DepMap)
#   DL     = ${BB_DATA:-data}/pafah1b2-garp/dl        inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again.
# All inputs are open access; none needs a portal login or a data access agreement.
#
#   bash analysis/pafah1b2-garp/fetch_data.sh               # download what is missing (about 1.6 GB)
#   CHECK_ONLY=1 bash analysis/pafah1b2-garp/fetch_data.sh  # only check that every URL answers (1-byte range request)
# A file whose sha256 differs from the one recorded below stops the script (ALLOW_HASH_MISMATCH=1 overrides).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/pafah1b2-garp/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte only
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [SHA256]
  local url="$1" dest="$2" sha="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then
    echo "have $dest"
  else
    mkdir -p "$(dirname "$dest")"
    echo "get  $url -> $dest"
    curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
    mv "$dest.part" "$dest"
  fi
  if [ -n "$sha" ]; then
    local got
    got=$(sha256sum "$dest" | cut -d' ' -f1)
    if [ "$got" != "$sha" ]; then
      echo "ERROR $dest has sha256 $got; the analysis used $sha (a revised file?)." >&2
      echo "      Restore the original file, or set ALLOW_HASH_MISMATCH=1 to continue with this copy." >&2
      [ "${ALLOW_HASH_MISMATCH:-0}" = "1" ] || exit 1
    fi
  fi
}

# ---------------------------------------------------------------- BioGRID ORCS release 2.0.19 (human screens)
# Billmann et al. 2026 (PubMed 42049019) deposited 223 HAP1 screens: 2548 is the wild-type screen and
# 2695 and 2698-2918 are the 222 query-knockout screens (qGI score and FDR). The release index lists them all.
ORCS_URL="https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"
ORCS_DIR="$PUB/data/biogrid_orcs/screens"
ORCS_FILES="BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt"
for s in 2695 $(seq 2698 2918); do
  ORCS_FILES="$ORCS_FILES BIOGRID-ORCS-SCREEN_${s}-2.0.19.screen.tab.txt"
done
if [ "$CHECK_ONLY" = "1" ]; then
  check "$ORCS_URL"
else
  missing=0
  for f in $ORCS_FILES; do [ -s "$ORCS_DIR/$f" ] || missing=1; done
  if [ "$missing" = "1" ]; then
    get "$ORCS_URL" "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"   # about 0.9 GB
    mkdir -p "$ORCS_DIR"
    # shellcheck disable=SC2086
    tar -xzf "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" -C "$ORCS_DIR" $ORCS_FILES
  else
    echo "have $ORCS_DIR (all 223 files used here)"
  fi
fi

# ---------------------------------------------------------------- Billmann et al. 2026, Cell, supplementary data
# Data S1 (query screen descriptions), S4 (all qGI scores, FDRs and log2 fold changes, including the five VPS52
# replicate screens), S5 (VPS52 replicate consensus) and S17 (suppression scores). Mirrored by the authors' lab
# (Mendeley Data bpcpfns6vb.1); the same files are in the authors' GitHub repository csbio/GIN ("Data Files").
BOONE="https://boonelab.ccbr.utoronto.ca/supplement/billmanncostanzo2026/assets/data_files"
get "$BOONE/File_S1.xlsx"  "$DL/billmann/File_S1.xlsx"  fcb2368515ac143f88efd06daf6fc3de4671c8b23c8a7b469353da14e1241442
get "$BOONE/File_S4.xlsx"  "$DL/billmann/File_S4.xlsx"  c3eefaf6e8fe248dd446d4e4ecbb4e0d94b29d347398510c9b542f8f8c48bf06  # 160 MB
get "$BOONE/File_S5.xlsx"  "$DL/billmann/File_S5.xlsx"  2d1879d4de20edfa496321920fca27f13a3b9d76dbb2cd40a1232c590c05cf25
get "$BOONE/File_S17.xlsx" "$DL/billmann/File_S17.xlsx" 56b9cfb12ee5d9674090c2ea769aec9a6d7855e5d33491ab96c087da87dc5768

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv"   # 0.43 GB, Chronos gene effect

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
