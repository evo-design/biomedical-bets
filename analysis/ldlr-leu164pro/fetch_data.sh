#!/usr/bin/env bash
# Download the public files used by analysis/ldlr-leu164pro.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/ldlr-leu164pro
#   mavedb/   three MaveDB score sets from the multiplexed LDLR study of Tabet et al. (HeLa landing-pad cells), with metadata:
#               urn:mavedb:00001269-a-1  LDL uptake
#               urn:mavedb:00001269-b-1  cell-surface abundance
#               urn:mavedb:00001269-c-1  LDL uptake in the presence of excess VLDL
#   zhou/     Supplemental tables of Zhou et al. 2026 (figshare 10.6084/m9.figshare.32002209); Table S4 holds the HCT116
#             prime-editing scores and the HepG2 base-editing scores of Ryu et al. 2024 for each LDLR substitution
#   clinvar/  ClinVar variant_summary.txt.gz (NCBI FTP; the analysis used the copy downloaded on December 22, 2026, linked
#             from ${BB_PUBLIC:-data/public}/raw/ when present) and the full ClinVar record VCV000251252 (Leu164Pro)
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/ldlr-leu164pro/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/ldlr-leu164pro/fetch_data.sh   # only check that each URL answers
#
# The MaveDB, figshare, and ClinVar record files used here were downloaded on December 26, 2026; 02_scores.py records
# the SHA-256 of every input in results/input_sha256.tsv. ClinVar is updated weekly, so a fresh download may differ.
set -euo pipefail
DATA="${BB_DATA:-data}/ldlr-leu164pro"
PUBLIC="${BB_PUBLIC:-${BB_DATA:-data}/public}"
CHECK_ONLY="${CHECK_ONLY:-0}"
MAVE=https://api.mavedb.org/api/v1/score-sets
CLINVAR=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz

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

for urn in 00001269-a-1 00001269-b-1 00001269-c-1; do
  get "$MAVE/urn:mavedb:$urn/scores" "$DATA/mavedb/$urn.csv"
  get "$MAVE/urn:mavedb:$urn" "$DATA/mavedb/$urn.meta.json"
done
get "https://ndownloader.figshare.com/files/63698760" "$DATA/zhou/LDLR_PE_SuppTable.xlsx"   # md5 e6f743c2811683bd9abbfb8ff2f2adb6
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&id=251252&rettype=vcv" "$DATA/clinvar/vcv_251252.xml"

# ClinVar summary: reuse the shared public copy when it exists, otherwise download.
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DATA/clinvar/variant_summary.txt.gz" ] && [ -s "$PUBLIC/raw/clinvar_variant_summary.txt.gz" ]; then
  mkdir -p "$DATA/clinvar"
  ln -s "$(cd "$PUBLIC/raw" && pwd)/clinvar_variant_summary.txt.gz" "$DATA/clinvar/variant_summary.txt.gz"
  echo "link $PUBLIC/raw/clinvar_variant_summary.txt.gz -> $DATA/clinvar/variant_summary.txt.gz"
fi
get "$CLINVAR" "$DATA/clinvar/variant_summary.txt.gz"

# Fail loudly if the stable inputs differ from the copies the analysis used (ClinVar changes weekly and is not checked).
if [ "$CHECK_ONLY" != "1" ]; then
  (cd "$DATA" && sha256sum -c - <<'SUMS'
63704f6f39eb2de92a3514f91ca7ac9aa15e6bbe15b8001c07aa588877ecff55  mavedb/00001269-a-1.csv
089df05e5166e6a54393850a80a1227f01d14e6a3645e337bacba9c28c499069  mavedb/00001269-b-1.csv
1706fb7a844b2f5a34dc034c1e8e1ca01d16082fd19a4047667008ff2515dd67  mavedb/00001269-c-1.csv
e80872c0d158ed1dbc51f09cba10bce8278041e4d7dd2b6470e3993408cf8578  zhou/LDLR_PE_SuppTable.xlsx
SUMS
  )
fi
