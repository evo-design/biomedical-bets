#!/usr/bin/env bash
# Download every public input used by analysis/orcs-oxygen-swap.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (BioGRID-ORCS bulk files)
#   DL     = ${BB_DATA:-data}/orcs-oxygen-swap/dl    inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again. All inputs are open access.
#
#   bash analysis/orcs-oxygen-swap/fetch_data.sh               # download what is missing (up to about 2 GB)
#   CHECK_ONLY=1 bash analysis/orcs-oxygen-swap/fetch_data.sh  # only check that every URL answers
#   REFRESH_LIVE=1 bash analysis/orcs-oxygen-swap/fetch_data.sh  # fetch today's live ORCS pages again
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/orcs-oxygen-swap/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ BioGRID-ORCS release 2.0.19 (latest release listed on 24 Dec 2026)
# The two Jain et al. 2020 records (screens 1145 and 1146) and the screen index, from the human bulk archive.
# If the extracted bulk files already exist under $PUB/data/biogrid_orcs/screens/, they are copied instead.
ORCS_TAR=https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz
ORCS_FILES="BIOGRID-ORCS-SCREEN_1145-2.0.19.screen.tab.txt BIOGRID-ORCS-SCREEN_1146-2.0.19.screen.tab.txt BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt"
if [ "$CHECK_ONLY" = "1" ]; then
  get "$ORCS_TAR" "$DL/orcs/archive.tar.gz"
else
  mkdir -p "$DL/orcs"
  need_tar=0
  for f in $ORCS_FILES; do
    if [ -s "$DL/orcs/$f" ]; then echo "have $DL/orcs/$f"
    elif [ -s "$PUB/data/biogrid_orcs/screens/$f" ]; then cp "$PUB/data/biogrid_orcs/screens/$f" "$DL/orcs/$f"; echo "copy $f"
    else need_tar=1; fi
  done
  if [ "$need_tar" = "1" ]; then
    get "$ORCS_TAR" "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"           # 0.93 GB
    for f in $ORCS_FILES; do
      tar -xzf "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" -C "$DL/orcs" --wildcards "*$f"
      found=$(find "$DL/orcs" -name "$f" -type f -print -quit)
      [ -n "$found" ] || { echo "missing $f in the ORCS archive" >&2; exit 1; }
      if [ "$found" != "$DL/orcs/$f" ]; then mv "$found" "$DL/orcs/$f"; fi
    done
  fi
fi
# Release archive listing (shows the latest release) and today's live screen pages (labels, hit counts, release).
if [ "${REFRESH_LIVE:-0}" = "1" ]; then rm -f "$DL/live/"*.html; fi
get "https://downloads.thebiogrid.org/BioGRID-ORCS/Release-Archive/" "$DL/live/orcs_release_archive.html"
get "https://orcs.thebiogrid.org/Screen/1145" "$DL/live/orcs_screen_1145.html"
get "https://orcs.thebiogrid.org/Screen/1146" "$DL/live/orcs_screen_1146.html"

# ------------------------------------------------ Jain et al. 2020, Cell, Table S1 (mmc1.xlsx)
# The authors' supplementary file as linked from the ORCS screen pages ("source supplementary file"); the same file is
# Cell mmc1 for doi:10.1016/j.cell.2020.03.029.
get "https://orcs.thebiogrid.org/uploads/processed/5ed1254fc9e07/1-s2.0-S0092867420303214-mmc1.xlsx" "$DL/jain2020_mmc1.xlsx"

# ------------------------------------------------ AssayBench (De Brouwer et al. 2026), Hugging Face, pinned commit
AB_REV=fa2ed4195d2eea1e5ed570d1a67c21e47650962d
get "https://huggingface.co/datasets/Genentech/assaybench/resolve/$AB_REV/biogrid/train-00000-of-00001.parquet" \
    "$DL/assaybench/biogrid_train.parquet"                                                     # 1.1 GB
get "https://huggingface.co/datasets/Genentech/assaybench/resolve/$AB_REV/README.md" "$DL/assaybench/README.md"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
