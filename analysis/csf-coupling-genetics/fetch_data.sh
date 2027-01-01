#!/usr/bin/env bash
# Download every public input used by analysis/csf-coupling-genetics.
#
# Destination: DL = ${BB_DATA:-data}/csf-coupling-genetics/dl. Run from the repository root.
# Files that already exist and are non-empty are skipped. All inputs are open access (no login, no data agreement).
#
#   bash analysis/csf-coupling-genetics/fetch_data.sh                # download what is missing (about 52 MB)
#   CHECK_ONLY=1 bash analysis/csf-coupling-genetics/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/csf-coupling-genetics/dl"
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
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

PMC=https://pmc-oa-opendata.s3.amazonaws.com

# Farinas et al. 2025, Nature Medicine (PMC12353824), Supplementary Tables: ST2 (SomaScan assay annotation, including
# the peripheral/brain source annotation) and ST3 (paired plasma-CSF Pearson r per assay in the Stanford, Knight-ADRC
# and GNPC cohorts).
get "$PMC/PMC12353824.1/41591_2025_3831_MOESM3_ESM.xlsx" "$DL/farinas2025_MOESM3.xlsx"

# Puerta et al. 2026, medRxiv (PMC12934844), supplementary workbook; sheet "Supplementary Table 29" lists every CSF
# cis-pQTL lead variant (CSF discovery) with its effect in the WashU plasma replication cohort.
get "$PMC/PMC12934844.1/media-2.xlsx" "$DL/puerta2026_media-2.xlsx"

# Zhou et al. 2026, Cell (doi:10.1016/j.cell.2026.10.039), Table S3 (mmc4): mouse plasma proteins classed as
# brain-permeable (92), barrier-retained (99) or not detected in brain ("impermeable", 670) after tagging of the
# plasma proteome.
get "https://ars.els-cdn.com/content/image/1-s2.0-S0092867426013267-mmc4.xlsx" "$DL/zhou2026_mmc4.xlsx"

# Mouse Genome Informatics mouse-human homology report (unversioned; this analysis used the file downloaded on 2026-12-26 UTC; md5 below).
get "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt" "$DL/HOM_MouseHumanSequence.rpt"

# Suhre et al. 2025, Nature Genetics (PMC12695657), Supplementary Tables (MOESM10); sheet ST9 looks up the strongest
# deCODE SomaScan cis-pQTLs in plasma mass spectrometry (Tarkin cohort).
get "$PMC/PMC12695657.1/41588_2025_2413_MOESM10_ESM.xlsx" "$DL/suhre2025_MOESM10.xlsx"

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi

# md5 checksums of the files behind the published numbers. A mismatch prints a warning (the MGI report is unversioned
# and changes over time); the numbers may then differ slightly from the page.
if [ "$CHECK_ONLY" != "1" ]; then
  while read -r sum name; do
    got=$(md5sum "$DL/$name" | cut -d' ' -f1)
    [ "$got" = "$sum" ] || echo "WARNING: md5 of $DL/$name is $got, expected $sum (file differs from the one used)" >&2
  done <<'MD5'
c8746e4dd079f7339e64afb730abbea4 farinas2025_MOESM3.xlsx
9b6a05f6476d465cae604e35ef98cfe9 HOM_MouseHumanSequence.rpt
cbcbae95d82801296956a95acf27e9ec puerta2026_media-2.xlsx
a02361af63a53fee668bb6e113e4d285 suhre2025_MOESM10.xlsx
9caf87921a34062a56da085a262f082c zhou2026_mmc4.xlsx
MD5
fi
echo "fetch_data: done"
