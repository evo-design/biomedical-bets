#!/usr/bin/env bash
# Download the public inputs of the ms-panel-ocb analysis. Run from the repository root:
#   bash analysis/ms-panel-ocb/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/ms-panel-ocb/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/ms-panel-ocb/raw/. Existing files are kept, so a second run downloads nothing.
# Both files are supplementary tables of an open-access article (Bader et al. 2026, Cell 189:2128-2147,
# doi:10.1016/j.cell.2026.01.017), served by the publisher. The publisher's server rejects requests without a browser
# user-agent string, so one is sent.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/ms-panel-ocb/raw"
CHECK_ONLY="${CHECK_ONLY:-0}"
UA="Mozilla/5.0"
mkdir -p "$OWN"

get() {  # get <url> <destination> <sha256>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL -A "$UA" --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; else
    echo "fetch $1"
    curl -fL -A "$UA" --retry 5 --retry-delay 10 -o "$2.part" "$1"
    mv "$2.part" "$2"
  fi
  got=$(sha256sum "$2" | cut -d' ' -f1)
  if [ "$got" != "$3" ]; then echo "WARNING: $2 has sha256 $got, not the $3 used for the page" >&2; fi
}

# Table S1: sample annotations (clinical record per sample, including OCB status and the replication-to-discovery link
# ID_MAIN_RP) and the Stellar targeted measurements of the 22-peptide panel (131 MB)
get https://ars.els-cdn.com/content/image/1-s2.0-S0092867426001042-mmc2.xlsx "$OWN/mmc2.xlsx" \
    7293e6bdb4187df817365456f3ff9e5ea8afd6f0f2d61fc0571f49fd2e71f45f
# Table S7: per-sample SHAP values of the authors' final Stellar and Astral models and their ROC AUC tables (112 MB)
get https://ars.els-cdn.com/content/image/1-s2.0-S0092867426001042-mmc8.xlsx "$OWN/mmc8.xlsx" \
    7c50f9de737f205e3390e1a0c6497efe06e0907e912f3312f67b0b04fd3f438d
echo "done"
