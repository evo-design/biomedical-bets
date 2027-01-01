#!/usr/bin/env bash
# Download the public inputs of analysis/counts-as-percentages. Run from the repository root:
#   bash analysis/counts-as-percentages/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/counts-as-percentages/fetch_data.sh   # only check that each URL answers
# Files that already exist and are non-empty are kept, so a second run downloads nothing.
#
# Destinations (shared/paths.py): D = ${BB_DATA:-data}/counts-as-percentages
#   D/raw_ctgov/, D/raw_ctgov_conditions/  every ClinicalTrials.gov study with posted results (API v2), written by
#       01_download_registry.py; the analysis used pages with API data timestamp 2026-12-22T10:00:05 (81,585 studies),
#       whose SHA-256 values are listed in each folder's manifest.tsv and checked before the scan.
#   D/docs/  the PRESERVE 1 record and its statistical analysis plan, the trial report and its supplement, and the
#       other trilaciclib records with posted results.
# The live registry changes; the record of NCT04607668 used here was pulled on 2026-12-24 (API data timestamp
# 2026-12-22T10:00:05).
set -euo pipefail
DATA="${BB_DATA:-data}"
D="$DATA/counts-as-percentages"
DOCS="$D/docs"
A=analysis/counts-as-percentages
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 300 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 --max-time 900 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ClinicalTrials.gov API v2: data timestamp of the current release (recorded with each pull)
get "https://clinicaltrials.gov/api/v2/version" "$DOCS/ctgov_version.json"
# PRESERVE 1 (NCT04607668), full record with results
get "https://clinicaltrials.gov/api/v2/studies/NCT04607668?format=json" "$DOCS/NCT04607668_v2.json"
# Statistical analysis plan, version 3.0, posted on the record
get "https://cdn.clinicaltrials.gov/large-docs/68/NCT04607668/SAP_001.pdf" "$DOCS/SAP_001.pdf"
# Lenz et al. 2025, JNCI Cancer Spectrum 9(1):pkae116 (PMC11708780): full text and supplementary files
get "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11708780/fullTextXML" "$DOCS/PMC11708780.xml"
get "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11708780/supplementaryFiles" "$DOCS/PMC11708780_supplementary.zip"
# Other trilaciclib trials with posted results (intervention search), for the unit of their response outcomes
get "https://clinicaltrials.gov/api/v2/studies?query.intr=trilaciclib&aggFilters=results:with&pageSize=100&format=json" \
    "$DOCS/trilaciclib_with_results.json"

if [ "$CHECK_ONLY" = "1" ]; then
  get "https://clinicaltrials.gov/api/v2/studies?aggFilters=results:with&pageSize=1&countTotal=true&format=json" /dev/null
  echo "$FAILED URL(s) failed"
  [ "$FAILED" -eq 0 ]
  exit 0
fi

# Full registry download (about 8 minutes at 1.5 s per page; skipped when the cached pages verify)
(cd "$A" && "$PY" 01_download_registry.py main && "$PY" 01_download_registry.py conditions)
