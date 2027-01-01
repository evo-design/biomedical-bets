#!/usr/bin/env bash
# Download every public input used by analysis/csf-aptamer-hubs.
#
# Destination (shared/paths.py): DL = ${BB_DATA:-data}/csf-aptamer-hubs/dl. Run from the repository root. Files that
# already exist and are non-empty are kept, so a second run only checks. All inputs are open access.
#
#   bash analysis/csf-aptamer-hubs/fetch_data.sh               # download what is missing (about 75 MB)
#   CHECK_ONLY=1 bash analysis/csf-aptamer-hubs/fetch_data.sh  # only check that every source answers
#
# Inputs
#   GWAS Catalog harmonised summary statistics for 31 protein measurements (listed in studies.tsv): rows at the three
#     hub variants, and for the three KRT18 files also at eight plasma KRT18 pQTL leads, read by remote tabix one file
#     at a time (the server refuses many parallel connections).
#   GWAS Catalog association table, release of 2026-12-08 (zip of 73,553,699 bytes, md5 checked below).
#   Ensembl REST pairwise linkage disequilibrium between rs4762 and rs35837081, 1000 Genomes phase 3 EUR.
# Needs curl, gzip, and tabix (htslib; BB_TABIX to override).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/csf-aptamer-hubs/dl"
A=analysis/csf-aptamer-hubs
CHECK_ONLY="${CHECK_ONLY:-0}"
TABIX="${BB_TABIX:-tabix}"
GWAS=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
FAILED=0
mkdir -p "$DL"/{rows,gwascat,ensembl_ld}

# GRCh38 positions: hub variants (rs4762, rs35837081, rs17679445) and plasma KRT18 pQTL leads (common.KRT18_CONTROLS)
HUB="1:230710231-230710231 1:230733279-230733279 17:47944699-47944699"
CONTROL="4:145893165-145893165 10:100164661-100164661 11:5663172-5663172 11:5679844-5679844 11:5693134-5693134
14:94378610-94378610 22:36149089-36149089 22:43928975-43928975"

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

gwas_url() {  # GWAS Catalog harmonised file of an accession
  local acc="$1" n lo
  n=$((10#${acc#GCST})); lo=$(( (n - 1) / 1000 * 1000 + 1 ))
  printf '%s/GCST%08d-GCST%08d/%s/harmonised/%s.h.tsv.gz' "$GWAS" "$lo" $((lo + 999)) "$acc" "$acc"
}

tabix_rows() {  # tabix_rows ACC REGIONS...: header line plus the rows at REGIONS, by remote tabix
  local acc="$1"; shift
  local url dest tmp t
  url=$(gwas_url "$acc")
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  dest="$DL/rows/$acc.tsv"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "tabix $url -> $dest"
  tmp=$(mktemp -d)
  for t in 1 2 3 4 5 6; do
    if (cd "$tmp" && rm -f hdr.tsv rows.tsv && curl -fsS --max-time 120 -r 0-262143 -o head.gz "$url" \
        && { (gzip -dc head.gz 2>/dev/null || true) | head -1 > hdr.tsv; } && [ -s hdr.tsv ] \
        && "$TABIX" "$url" "$@" > rows.tsv); then
      break
    fi
    echo "retry $t for $url" >&2; sleep $((30 * t))
    [ "$t" = 6 ] && { echo "FAILED $url" >&2; rm -rf "$tmp"; exit 1; }
  done
  [ -s "$tmp/rows.tsv" ] || { echo "no rows for $url" >&2; rm -rf "$tmp"; exit 1; }
  sort -k1,1V -k2,2n "$tmp/rows.tsv" | cat "$tmp/hdr.tsv" - > "$dest.part"; mv "$dest.part" "$dest"; rm -rf "$tmp"
  sleep 2
}

# ---------------------------------------------------------------- protein summary statistics (rows)
tail -n +2 "$A/studies.tsv" | while IFS=$'\t' read -r acc target assay fluid cohort regions; do
  # shellcheck disable=SC2086
  if [ "$regions" = "hub+control" ]; then tabix_rows "$acc" $HUB $CONTROL; else tabix_rows "$acc" $HUB; fi
done

# ---------------------------------------------------------------- GWAS Catalog association table (release 2026-12-08)
zip="$DL/gwascat/gwas-catalog-associations_ontology-annotated-full.zip"
url="http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08/gwas-catalog-associations_ontology-annotated-full.zip"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$url"
else
  if [ ! -s "$zip" ]; then
    echo "get  $url -> $zip"
    curl -fsSL --retry 5 --retry-delay 30 --retry-all-errors -o "$zip.part" "$url"; mv "$zip.part" "$zip"
  else
    echo "have $zip"
  fi
  got=$(md5sum < "$zip" | cut -d' ' -f1)
  [ "$got" = 317066459bfa72543b574cc314ec9710 ] || { echo "ERROR: $zip has md5 $got" >&2; exit 1; }
fi

# ---------------------------------------------------------------- Ensembl REST linkage disequilibrium (1000G EUR)
url="https://rest.ensembl.org/ld/human/pairwise/rs4762/rs35837081?population_name=1000GENOMES:phase_3:EUR;content-type=application/json"
dest="$DL/ensembl_ld/rs4762_rs35837081.json"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$url"
elif [ -s "$dest" ]; then
  echo "have $dest"
else
  curl -fsSL --retry 5 --retry-delay 10 --max-time 120 -o "$dest.part" "$url"; mv "$dest.part" "$dest"
fi

if [ "$CHECK_ONLY" = "1" ]; then
  if [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
  echo "all sources answered"
fi
