#!/usr/bin/env bash
# Download every public input used by analysis/arm-loss-paralogs.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4, HGNC, Ensembl paralogs)
#   DL     = ${BB_DATA:-data}/arm-loss-paralogs/dl  inputs specific to this bet (DEMETER2)
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again. All inputs are open access.
#
#   bash analysis/arm-loss-paralogs/fetch_data.sh               # download what is missing (about 4.5 GB in total)
#   CHECK_ONLY=1 bash analysis/arm-loss-paralogs/fetch_data.sh  # only check that every URL answers
#
# DepMap and DEMETER2 files are fixed releases; their md5 checksums are listed in the README. HGNC and the Ensembl
# BioMart paralog table are live resources: the copies used here were retrieved on 22 December 2026 (md5 in the
# README), and a fresh download may differ slightly in gene symbols and paralog calls.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/arm-loss-paralogs/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  ${url:0:100}" ;; *) echo "FAIL $code  ${url:0:100}" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  ${url:0:100} -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare+ article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv"                              # 0.43 GB, Chronos
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv"
get "$FS/51065726" "$PUB/data/depmap_24q4/OmicsSignatures.csv"                               # ploidy, WGD, aneuploidy
get "$FS/51065489" "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv"     # 0.51 GB
get "$FS/51065765" "$PUB/data/depmap_24q4/PortalOmicsCNGeneLog2.csv"                         # 1.40 GB, log2(relative CN + 1)
get "$FS/51065732" "$PUB/data/depmap_24q4/OmicsSomaticMutations.csv"                         # 0.34 GB

# ---------------------------------------------------------------- DEMETER2 combined RNAi (McFarland et al. 2018)
# figshare article 6025238 (DEMETER2 data, v6): combined Achilles, DRIVE and Marcotte gene dependency scores.
get "$FS/13515395" "$DL/demeter2/D2_combined_gene_dep_scores.csv"                             # 0.16 GB

# ---------------------------------------------------------------- HGNC complete set (chromosome band, Entrez, gene groups)
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" \
    "$PUB/data/hgnc/hgnc_complete_set.tsv"

# ---------------------------------------------------------------- Ensembl BioMart human paralogues (hsapiens_gene_ensembl)
# Columns: gene stable ID, gene name, paralogue gene stable ID, paralogue gene name, and the two percent identities.
Q='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="0" count="" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/><Attribute name="hsapiens_paralog_ensembl_gene"/><Attribute name="hsapiens_paralog_associated_gene_name"/><Attribute name="hsapiens_paralog_perc_id"/><Attribute name="hsapiens_paralog_perc_id_r1"/></Dataset></Query>'
QE=$(python3 -c 'import sys, urllib.parse; print(urllib.parse.quote(sys.argv[1]))' "$Q")
get "https://www.ensembl.org/biomart/martservice?query=$QE" "$PUB/data/complexes/ensembl_human_paralogs.tsv"   # 0.23 GB

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
