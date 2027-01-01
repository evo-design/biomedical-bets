#!/usr/bin/env bash
# Download every public input used by analysis/tmem39a-pigo.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (BioGRID ORCS, DepMap)
#   DL     = ${BB_DATA:-data}/tmem39a-pigo/dl         inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again.
# All inputs are open access; none needs a portal login or a data access agreement.
#
#   bash analysis/tmem39a-pigo/fetch_data.sh               # download what is missing (about 1.2 GB)
#   CHECK_ONLY=1 bash analysis/tmem39a-pigo/fetch_data.sh  # only check that every URL answers (1-byte range request)
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/tmem39a-pigo/dl"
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
    [ "$got" = "$sha" ] || echo "NOTE $dest has sha256 $got; the analysis used $sha (a newer copy?)" >&2
  fi
}

# ---------------------------------------------------------------- BioGRID ORCS release 2.0.19 (all human screens)
# Billmann et al. 2026 (PubMed 42049019) deposited 223 HAP1 screens: 2548 is the wild-type screen and 2695 and
# 2698-2918 are the 222 query-knockout screens (qGI score, FDR, log2 fold change). The other 2,102 human screens of
# the release are used only to count how often TMEM39A is called a hit elsewhere. The release index lists them all.
ORCS_URL="https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"
ORCS_DIR="$PUB/data/biogrid_orcs/screens"
ORCS_INDEX="$ORCS_DIR/BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$ORCS_URL"
else
  missing=0
  if [ -s "$ORCS_INDEX" ]; then
    for s in $(awk -F'\t' 'NR > 1 {print $1}' "$ORCS_INDEX"); do
      [ -s "$ORCS_DIR/BIOGRID-ORCS-SCREEN_${s}-2.0.19.screen.tab.txt" ] || { missing=1; break; }
    done
  else
    missing=1
  fi
  if [ "$missing" = "1" ]; then
    get "$ORCS_URL" "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"   # about 0.9 GB
    mkdir -p "$ORCS_DIR"
    tar -xzf "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" -C "$ORCS_DIR"
  else
    echo "have $ORCS_DIR (index and all $(awk 'END {print NR - 1}' "$ORCS_INDEX") human screens)"
  fi
fi

# ---------------------------------------------------------------- Billmann et al. 2026, Cell, supplementary data
# Data S1 (query screen descriptions: medium, clone, non-redundant set), Data S4 (qGI scores, FDRs and log2 fold
# changes of every screen, including the second PIGT screen in rich medium, which is not in BioGRID ORCS) and Data S17
# (single-mutant fitness and suppression scores). Mirrored by the authors' lab (Mendeley Data bpcpfns6vb.1); the same
# files are in the authors' GitHub repository csbio/GIN ("Data Files").
BOONE="https://boonelab.ccbr.utoronto.ca/supplement/billmanncostanzo2026/assets/data_files"
get "$BOONE/File_S1.xlsx"  "$DL/billmann/File_S1.xlsx"  fcb2368515ac143f88efd06daf6fc3de4671c8b23c8a7b469353da14e1241442
get "$BOONE/File_S4.xlsx"  "$DL/billmann/File_S4.xlsx"  c3eefaf6e8fe248dd446d4e4ecbb4e0d94b29d347398510c9b542f8f8c48bf06  # 160 MB
get "$BOONE/File_S17.xlsx" "$DL/billmann/File_S17.xlsx" 56b9cfb12ee5d9674090c2ea769aec9a6d7855e5d33491ab96c087da87dc5768

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv"   # 0.43 GB, Chronos gene effect

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
