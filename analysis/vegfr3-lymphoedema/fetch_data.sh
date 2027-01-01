#!/usr/bin/env bash
# Download every public input of the vegfr3-lymphoedema analysis. Run from the repository root:
#   bash analysis/vegfr3-lymphoedema/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/vegfr3-lymphoedema/fetch_data.sh   # only check that the FAERS URLs answer
#
# Inputs (all public, no login or data access agreement):
#   1. FDA Adverse Event Reporting System (FAERS) quarterly ASCII extracts, 56 quarters from 2012 Q4 to 2026 Q3
#      (https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html), about 3 GB of zip files, saved to
#      ${BB_DATA:-data}/vegfr3-lymphoedema/faers_zips/. FDA replaces a quarter's file only when it reissues it.
#   2. ClinicalTrials.gov study records (API v2) for randomised trials with posted results that name a VEGFR3-active
#      drug as an intervention, plus NCT00827372, saved to .../ctgov/ by 02_fetch_ctgov.py.
#   3. Current US prescribing information from the openFDA drug label API, saved to .../labels/ by 03_fetch_labels.py.
# Files that already exist and are non-empty are kept, so a second run downloads nothing.
set -euo pipefail
DATA="${BB_DATA:-data}"
D="$DATA/vegfr3-lymphoedema"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
mkdir -p "$D/faers_zips" data/logs

QUARTERS="2012q4"
for y in $(seq 2013 2025); do for q in 1 2 3 4; do QUARTERS="$QUARTERS ${y}q$q"; done; done
QUARTERS="$QUARTERS 2026q1 2026q2 2026q3"

for q in $QUARTERS; do
  url="https://fis.fda.gov/content/Exports/faers_ascii_${q}.zip"
  dest="$D/faers_zips/faers_ascii_${q}.zip"
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    echo "$code $url"; continue
  fi
  if [ -s "$dest" ]; then continue; fi
  echo "get $url"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
done
[ "$CHECK_ONLY" = "1" ] && exit 0
n=$(ls "$D"/faers_zips/faers_ascii_*.zip | wc -l)
echo "FAERS quarterly files present: $n"
[ "$n" -eq 56 ] || { echo "expected 56 FAERS quarters" >&2; exit 1; }

"$PY" -u analysis/vegfr3-lymphoedema/02_fetch_ctgov.py
"$PY" -u analysis/vegfr3-lymphoedema/03_fetch_labels.py
