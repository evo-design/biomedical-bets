#!/usr/bin/env bash
# Download every public input used by analysis/il13ra2-colitis.
#
# Destination: DL = ${BB_DATA:-data}/il13ra2-colitis. Run from the repository root. Files that already exist and are
# non-empty are skipped. All inputs are open access (no login or data access agreement). About 270 MB in total.
#
#   bash analysis/il13ra2-colitis/fetch_data.sh                 # download what is missing
#   CHECK_ONLY=1 bash analysis/il13ra2-colitis/fetch_data.sh    # only check that every URL answers
#
# GEO_CACHE (optional): a directory that already holds the GEO files below under their GEO names; they are linked
# instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/il13ra2-colitis"
CHECK_ONLY="${CHECK_ONLY:-0}"
GEO_CACHE="${GEO_CACHE:-}"
FAILED=0

get() {  # get URL DEST [LOCAL_COPY]
  local url="$1" dest="$2" local_copy="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    ln -s "$(readlink -f "$local_copy")" "$dest"
    return 0
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 4 --retry-delay 10 --max-time 1800 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep 2
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo
# ---------------------------------------------------------------- GEO series matrices (processed expression + metadata)
#   GSE206285  UNIFI ustekinumab trial, baseline colon biopsies, 550 UC + 18 healthy controls (GPL13158)
#   GSE179285  inflamed and uninflamed colon biopsies, two-colour Agilent arrays (GPL6480)
#   GSE16879   Leuven infliximab cohort, biopsies before and after the first infusion (GPL570)
#   GSE23597   ACT1 infliximab trial, biopsies at weeks 0, 8 and 30 (GPL570)
#   GSE73661   vedolizumab and infliximab cohorts, biopsies before and during therapy (GPL6244)
#   GSE92415   golimumab trial, biopsies at weeks 0 and 6 (GPL13158)
for gse in GSE206285 GSE179285 GSE16879 GSE23597 GSE73661 GSE92415; do
  stub="${gse:0:$((${#gse} - 3))}nnn"
  f="${gse}_series_matrix.txt.gz"
  get "$GEO/series/$stub/$gse/matrix/$f" "$DL/geo/$f" "${GEO_CACHE:+$GEO_CACHE/$f}"
done
# ---------------------------------------------------------------- GEO platform annotations (probe -> gene symbol)
for gpl in GPL570 GPL6244 GPL6480 GPL13158; do
  n="${gpl#GPL}"
  if [ "${#n}" -le 3 ]; then stub="GPLnnn"; else stub="GPL${n:0:$((${#n} - 3))}nnn"; fi
  f="$gpl.annot.gz"
  get "$GEO/platforms/$stub/$gpl/annot/$f" "$DL/geo/$f" "${GEO_CACHE:+$GEO_CACHE/$f}"
done
# ---------------------------------------------------------------- GSE179285 sample record (read for the page; not used by code)
# The value description of the deposited ratios ("#VALUE = Normalized log2 ratio (test/reference)") is in the sample
# records, not in the series matrix; one record (full SOFT text, about 1 MB) documents it.
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5413223&targ=self&form=text&view=full" \
    "$DL/geo/GSM5413223_full.soft.txt"
# ---------------------------------------------------------------- GTEx v8 median TPM of IL13RA2 by tissue (portal API v2)
get "https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId=ENSG00000123496.7&datasetId=gtex_v8&itemsPerPage=250" \
    "$DL/gtex/IL13RA2_gtex_v8_median_tpm.json"

# ---------------------------------------------------------------- ClinicalTrials.gov record read for the page (not used by code)
# Registry records change; the page quotes the version whose last update was posted on 22 December 2026.
get "https://clinicaltrials.gov/api/v2/studies/NCT04119024" "$DL/registry/NCT04119024.json"

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: inputs in $DL"
