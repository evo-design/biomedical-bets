#!/usr/bin/env bash
# Download the public documents used by analysis/ompenaclid-record.
#   bash analysis/ompenaclid-record/fetch_data.sh        (run from the repository root)
# Destination: ${BB_DATA:-data}/ompenaclid-record/docs/. Files that already exist and are non-empty are kept.
#
# 1. The ClinicalTrials.gov API v2 record of NCT05983367 (results first posted 2026-02-20, last update posted
#    2026-11-24). Our copy was fetched on 25 December 2026, when the API data timestamp was 2026-12-22T10:00:05.
# 2. The protocol with its statistical sections, "Study Protocol and Statistical Analysis Plan" (Protocol
#    RGX-202-002 version 2.0, 20 November 2023), uploaded to the record on 2025-03-31.
# The live record can change. The sha256 of the copies we analysed is checked below; if the record has been updated,
# the script stops so that a re-run does not silently analyse a different version.
set -euo pipefail
DATA="${BB_DATA:-data}"
D="$DATA/ompenaclid-record/docs"
mkdir -p "$D"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -sfL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

get "https://clinicaltrials.gov/api/v2/studies/NCT05983367" "$D/NCT05983367.json"
get "https://cdn.clinicaltrials.gov/large-docs/67/NCT05983367/Prot_SAP_000.pdf" "$D/Prot_SAP_000.pdf"

cd "$D"
sha256sum -c <<'SUMS'
8a274fbf2268b04141ec9f732a4242318afa381b6870092e3f4952de2a57d078  NCT05983367.json
374da93933fb27484874f09e1693454e8f2490e948d4b3e6adf3f4ebef7f30f2  Prot_SAP_000.pdf
SUMS
