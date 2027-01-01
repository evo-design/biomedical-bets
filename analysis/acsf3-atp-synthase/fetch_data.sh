#!/usr/bin/env bash
# Download every public input used by analysis/acsf3-atp-synthase.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}    shared public resources (BioGRID ORCS)
#   DL     = ${BB_DATA:-data}/acsf3-atp-synthase/dl   inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped.
# All inputs are open access; none needs a portal login or a data access agreement.
#
#   bash analysis/acsf3-atp-synthase/fetch_data.sh               # download what is missing (about 1 GB)
#   CHECK_ONLY=1 bash analysis/acsf3-atp-synthase/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/acsf3-atp-synthase/dl"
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

# ---------------------------------------------------------------- BioGRID ORCS release 2.0.19 (human screens)
# Screens used (IDs in the release index):
#   2548                HAP1 wild-type screen (Billmann et al. 2026): single-mutant log2 fold change, minimal and rich
#   2695, 2698-2918     the 222 HAP1 query-knockout screens of Billmann et al. 2026 (qGI, FDR, log2 fold change)
#   1364, 1367-1372     K562 mitochondrial-inhibitor screens of To et al. 2019 (z score)
#   1203                K562 galactose screen of Arroyo et al. 2016 (rank, p value, FDR)
ORCS_URL="https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"
ORCS_DIR="$PUB/data/biogrid_orcs/screens"
ORCS_FILES="BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt"
for s in 2548 2695 $(seq 2698 2918) 1364 1367 1368 1369 1370 1371 1372 1203; do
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
    echo "have $ORCS_DIR (all 232 files used here)"
  fi
fi

# ---------------------------------------------------------------- Billmann et al. 2026, supplementary data
# Data S1 (query screens: clone, medium), Data S2 (library genes: HAP1 essential call) and Data S17 (suppression
# scores), as posted on the authors' public supplement site. The same files are mirrored in the authors' GitHub
# repository csbio/GIN ("Data Files").
BSUP="https://boonelab.ccbr.utoronto.ca/supplement/billmanncostanzo2026/assets/data_files"
get "$BSUP/File_S1.xlsx"  "$DL/billmann/File_S1.xlsx"  fcb2368515ac143f88efd06daf6fc3de4671c8b23c8a7b469353da14e1241442
get "$BSUP/File_S2.xlsx"  "$DL/billmann/File_S2.xlsx"  cd8702bd7486375d2693b3dc156bb6731c441a4273f8be31b5845a9404ecf726
get "$BSUP/File_S17.xlsx" "$DL/billmann/File_S17.xlsx" 56b9cfb12ee5d9674090c2ea769aec9a6d7855e5d33491ab96c087da87dc5768

# ---------------------------------------------------------------- MitoCarta3.0 (Rath et al. 2021), human inventory
# The HTML table of the 1,136 human MitoCarta3.0 genes, with Entrez Gene IDs (Synonyms column, "gene:<id>") and
# MitoPathways annotations.
get "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/human.mitocarta3.0.html" "$DL/mitocarta/human.mitocarta3.0.html" \
    75c3dafb414c87593ccdf260dc1767df163a76cffa21c3dfd7e0416638dc1c59

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
