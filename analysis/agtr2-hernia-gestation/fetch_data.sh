#!/usr/bin/env bash
# Download every public input used by analysis/agtr2-hernia-gestation.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/agtr2-hernia-gestation/dl
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement); together they are about 55 MB, because the
# FinnGen and eQTL Catalogue files are read as small regions by tabix over the network.
#
#   bash analysis/agtr2-hernia-gestation/fetch_data.sh                 # download what is missing
#   CHECK_ONLY=1 bash analysis/agtr2-hernia-gestation/fetch_data.sh    # only check that every URL answers
#
# LOCAL_CACHE may name a colon-separated list of directories that already hold some of these files under the same
# file names; a file found there is copied instead of downloaded.
#
# Sources:
#   FinnGen R12 public summary statistics (GRCh38), region chrX:115,850,000-116,400,000, seven endpoints, and the
#     R12 manifest (case and control counts)                     https://storage.googleapis.com/finngen-public-data-r12/
#   eQTL Catalogue release of GTEx v8 full summary statistics, uterus (QTD000346) and adrenal gland (QTD000126), region
#     chrX:115,900,000-116,200,000                               ftp://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/
#   Choquet et al. 2022 (Hum Mol Genet) supplementary files, PMC9262393, from Europe PMC (sex-specific hernia results)
#   Mouse Genome Informatics gene-phenotype report and phenotype vocabulary (about 41 MB)
#                                                                https://www.informatics.jax.org/downloads/reports/
#   Open Targets Platform GraphQL API, one query (colocalizations and Zhang et al. 2017 rows)
#                                                                https://api.platform.opentargets.org/api/v4/graphql
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/agtr2-hernia-gestation/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
LOCAL_CACHE="${LOCAL_CACHE:-}"
TABIX="${TABIX:-tabix}"
FAILED=0

from_cache() {  # from_cache DEST -> 0 if copied from LOCAL_CACHE
  local dest="$1" d
  [ -n "$LOCAL_CACHE" ] || return 1
  IFS=':' read -r -a dirs <<< "$LOCAL_CACHE"
  for d in "${dirs[@]}"; do
    if [ -s "$d/$(basename "$dest")" ]; then
      cp "$(readlink -f "$d/$(basename "$dest")")" "$dest.part"
      mv "$dest.part" "$dest"
      echo "copy $dest"
      return 0
    fi
  done
  return 1
}

check_url() {  # check_url URL
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206|226|350) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check_url "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  from_cache "$dest" && return 0
  echo "get  $url -> $dest"
  curl -fL --retry 5 --retry-delay 20 --max-time 1800 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL REGION DEST [header]: tabix a region of a remote bgzipped, indexed file
  local url="$1" reg="$2" dest="$3" hdr="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check_url "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  from_cache "$dest" && return 0
  echo "tabix $url $reg -> $dest"
  # tabix downloads the index into the working directory; keep it out of the repository.
  ( cd "$(dirname "$dest")" && $TABIX $hdr "$url" "$reg" > "$(basename "$dest").part" )
  if [ ! -s "$dest.part" ]; then echo "ERROR: empty region from $url" >&2; exit 1; fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- FinnGen R12
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
get "$FG/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
for ph in K11_HERING K11_HERNIA K11_UMBHER K11_VENTHER K11_FEMHER O15_PREG_PROLONGED O15_PRETERM; do
  region "$FG/release/finngen_R12_$ph.gz" "23:115850000-116400000" "$DL/finngen/$ph.region.tsv" "-h"
done

# ---------------------------------------------------------------- eQTL Catalogue, GTEx v8 (study QTS000015)
EQ=ftp://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015
for q in QTD000346 QTD000126; do
  region "$EQ/$q/$q.all.tsv.gz" "X:115900000-116200000" "$DL/gtex/eqcat_${q}_region.tsv"
done

# ---------------------------------------------------------------- Choquet et al. 2022 supplementary files
get "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9262393/supplementaryFiles" "$DL/choquet2022/PMC9262393_supp.zip"

# ---------------------------------------------------------------- Mouse Genome Informatics reports (Agtr2, MGI:87966)
MGI=https://www.informatics.jax.org/downloads/reports
get "$MGI/MGI_GenePheno.rpt" "$DL/mgi/MGI_GenePheno.rpt"
get "$MGI/VOC_MammalianPhenotype.rpt" "$DL/mgi/VOC_MammalianPhenotype.rpt"

# ---------------------------------------------------------------- Open Targets Platform GraphQL API (one query)
# The Choquet et al. inguinal hernia credible set at the lead marker with its colocalizations, and the credible sets of
# the two Zhang et al. 2017 studies imported from the GWAS Catalog (GCST004898, GCST004899). The response records the
# platform data version; a cached response is kept.
OT_API=https://api.platform.opentargets.org/api/v4/graphql
OT_QUERY='{ meta { dataVersion { year month } } credibleSets(studyIds: [\"GCST90239723\"], variantIds: [\"X_116050678_A_G\"], page: {index: 0, size: 10}) { count rows { studyLocusId study { id traitFromSource } variant { id } colocalisation(page: {index: 0, size: 100}) { count rows { h4 colocalisationMethod otherStudyLocus { studyLocusId study { id traitFromSource } variant { id } } } } } } zhang: credibleSets(studyIds: [\"GCST004898\", \"GCST004899\"], page: {index: 0, size: 50}) { count rows { studyLocusId beta study { id traitFromSource } variant { id rsIds referenceAllele alternateAllele } } } }'
OT_DEST="$DL/opentargets/opentargets_lookup.json"
if [ "$CHECK_ONLY" = "1" ]; then
  code=$(curl -s -o /dev/null -w '%{http_code}' --max-time 120 -H 'Content-Type: application/json' \
         --data '{"query":"{ meta { dataVersion { year month } } }"}' "$OT_API" || true)
  if [ "$code" = "200" ]; then echo "ok   $code  $OT_API"; else echo "FAIL $code  $OT_API" >&2; FAILED=$((FAILED + 1)); fi
elif [ -s "$OT_DEST" ]; then
  echo "have $OT_DEST"
else
  mkdir -p "$(dirname "$OT_DEST")"
  echo "post $OT_API -> $OT_DEST"
  curl -fsS --retry 5 --retry-delay 20 --max-time 300 -H 'Content-Type: application/json' \
       --data "{\"query\": \"$OT_QUERY\"}" -o "$OT_DEST.part" "$OT_API"
  mv "$OT_DEST.part" "$OT_DEST"
fi

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
