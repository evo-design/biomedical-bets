#!/usr/bin/env bash
# Download every public input used by analysis/ras-creatine-selection.
#   bash analysis/ras-creatine-selection/fetch_data.sh      (run from the repository root; about 3.6 GB if nothing is cached)
# Destination: ${BB_DATA:-data}/ras-creatine-selection/{dl,docs}. Files that already exist and are non-empty are kept
# (our copies of the large TCGA and DepMap files are links to a local mirror of the same public files).
set -euo pipefail
DATA="${BB_DATA:-data}"
DL="$DATA/ras-creatine-selection/dl"
DOCS="$DATA/ras-creatine-selection/docs"
PY="${BB_PYTHON:-python3}"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -sfL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# TCGA PanCanAtlas open-access files (GDC publication page https://gdc.cancer.gov/about-data/publications/pancanatlas)
GDC=https://api.gdc.cancer.gov/data
get "$GDC/3586c0da-64d0-4b74-a449-5ff4d9136611" "$DL/tcga/EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv"  # EB++ RNA
get "$GDC/1c8cfe5f-e52d-41ba-94da-f15ea1337efc" "$DL/tcga/mc3.v0.2.8.PUBLIC.maf.gz"                               # MC3 public mutation calls
get "$GDC/4f277128-f793-4354-a13d-30cc7fe9f6b5" "$DL/tcga/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"           # ABSOLUTE purity
get "$GDC/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81" "$DL/tcga/TCGA-CDR-SupplementalTableS1.xlsx"                      # clinical data resource

# DepMap Public 24Q4 (figshare 27993248)
get "https://ndownloader.figshare.com/files/51065297" "$DL/depmap/Model.csv"
get "https://ndownloader.figshare.com/files/51064667" "$DL/depmap/CRISPRGeneEffect.csv"
get "https://ndownloader.figshare.com/files/51065489" "$DL/depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv"
get "https://ndownloader.figshare.com/files/51065750" "$DL/depmap/OmicsSomaticMutationsMatrixHotspot.csv"
# CCLE metabolomics (Li et al. 2019), release file of 2 May 2019
get "https://data.broadinstitute.org/ccle/CCLE_metabolomics_20190502.csv" "$DL/depmap/CCLE_metabolomics_20190502.csv"

# CPTAC colon cohort through the cBioPortal API (cached JSON; fetched 25 December 2026)
$PY analysis/ras-creatine-selection/00_fetch_cbio.py

# ClinicalTrials.gov record of the randomized ompenaclid trial (fetched 25 December 2026; last update posted 2026-11-24).
# The live record can change; the sha256 of the analysed copy is checked so that a re-run stops if it has.
get "https://clinicaltrials.gov/api/v2/studies/NCT05983367" "$DOCS/NCT05983367.json"
echo "8a274fbf2268b04141ec9f732a4242318afa381b6870092e3f4952de2a57d078  $DOCS/NCT05983367.json" | sha256sum -c
