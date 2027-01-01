#!/usr/bin/env bash
# Download every public input used by analysis/lems-antigen-window.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4)
#   DL     = ${BB_DATA:-data}/lems-antigen-window/dl  inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped. All inputs are open access.
#
#   bash analysis/lems-antigen-window/fetch_data.sh               # download what is missing (about 0.6 GB)
#   CHECK_ONLY=1 bash analysis/lems-antigen-window/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/lems-antigen-window/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"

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
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- SCLC tumours: George et al. 2015 (cBioPortal)
# RNA-seq values (FPKM) of study sclc_ucologne_2015, profile sclc_ucologne_2015_rna_seq_mrna, sample list
# sclc_ucologne_2015_all, for the genes below (NCBI Gene IDs). The cBioPortal public API was queried on 24 December
# 2026; the study files are also in the cBioPortal datahub (github.com/cBioPortal/datahub, public/sclc_ucologne_2015).
CBIO_API=https://www.cbioportal.org/api
#   CACNA1A 773, DLL3 10683, ASCL1 429, NEUROD1 4760, POU2F3 25833, INSM1 3642, CHGA 1113, NCAM1 4684, SEZ6 124925,
#   CD276 80381, TACSTD2 4070, CACNA2D1 781
GENES='[773,10683,429,4760,25833,3642,1113,4684,124925,80381,4070,781]'
CB="$DL/cbio/sclc_ucologne_2015_rna_seq_mrna.json"
if [ "$CHECK_ONLY" = "1" ]; then
  code=$(curl -s -o /dev/null -w '%{http_code}' --max-time 120 "$CBIO_API/studies/sclc_ucologne_2015" || true)
  echo "cbio $code  $CBIO_API/studies/sclc_ucologne_2015"
elif [ -s "$CB" ]; then
  echo "have $CB"
else
  mkdir -p "$(dirname "$CB")"
  echo "post $CBIO_API molecular-data/fetch -> $CB"
  curl -fsS --retry 3 --retry-delay 10 -X POST -H "Content-Type: application/json" -H "Accept: application/json" \
    "$CBIO_API/molecular-profiles/sclc_ucologne_2015_rna_seq_mrna/molecular-data/fetch?projection=SUMMARY" \
    -d "{\"sampleListId\": \"sclc_ucologne_2015_all\", \"entrezGeneIds\": $GENES}" -o "$CB.part"
  mv "$CB.part" "$CB"
fi

# ---------------------------------------------------------------- GTEx v8 median TPM per tissue (open access)
get "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz" \
    "$DL/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51065489" "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv"     # 0.51 GB, log2(TPM+1)
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv"

# ---------------------------------------------------------------- CCLE quantitative proteomics (Nusinow et al. 2020)
get "https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz" \
    "$DL/ccle_prot/protein_quant_current_normalized.csv.gz"
