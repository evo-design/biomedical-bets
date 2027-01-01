#!/usr/bin/env bash
# Download every public input used by analysis/manbal-tmtc3.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/manbal-tmtc3/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing (the analysis used copies downloaded between 22 and 27 December 2026). All inputs are open access; none
# needs a login or a data access agreement. About 560 MB in all.
#
#   bash analysis/manbal-tmtc3/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/manbal-tmtc3/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/manbal-tmtc3/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [EXPECTED_BYTES]
  local url="$1" dest="$2" bytes="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then echo "size mismatch for $url" >&2; exit 1; fi
  mv "$dest.part" "$dest"
  sleep 0.5
}

PMC=https://pmc-oa-opendata.s3.amazonaws.com

# ---------------------------------------------- Xie et al. 2026, Mol Cell Proteomics: E-cadherin pull-downs in BG1 cells
# Proteome Discoverer protein export of the 113 CDH1::HA affinity-capture runs (parental clone, TMTC2 KO, TMTC3 KO,
# TMTC2/3 KO, TMTC1-4 KO; six extraction buffers), from the authors' GitHub repository at commit 357b337.
# sha256 fc0dad2c10a427de0dbac09aa8d76ae1cb8bc68c5e8d1e268b4e0932fb8a6a75
get "https://raw.githubusercontent.com/XieShaoshuai/E-Cadherin-interactome/357b33712b1ce4dc13eace48045529d863ae7086/CDH1%20LFQ/data/CDH1_LFQ_Proteins.txt" \
    "$DL/xie/CDH1_LFQ_Proteins.txt" 17359924
# Supplementary Tables S1-S13 (PMC13123603); Table S11 is the whole-cell DIA proteome of the same clones
get "$PMC/PMC13123603.1/mmc2.xlsx" "$DL/xie/mmc2.xlsx" 13440514

# ---------------------------------------------- CCLE proteomics (Nusinow et al. 2020, Gygi lab), 375 cell lines, TMT
get "https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz" \
    "$DL/ccle/protein_quant_current_normalized.csv.gz" 30916232

# ---------------------------------------------- ProCan-DepMapSanger proteomics (Goncalves et al. 2022; figshare 19345397)
get "https://ndownloader.figshare.com/files/34411172" "$DL/procan/ProCan-DepMapSanger_protein_matrix_8498_averaged.txt" 94222540

# ---------------------------------------------- CPTAC pan-cancer data freeze v1.2 (harmonized BCM proteome, GENCODE v34)
# Public S3 copy of the freeze used by LinkedOmicsKB; ten tumor cohorts and the eight with adjacent normal tissue.
# Byte counts of the copies used here; other releases differ (the Proteomic Data Commons zip has a 106-tumor LUAD
# table of 19,415,952 bytes, against 110 tumors and 20,132,337 bytes here), so a copy of another size stops the run.
CP=https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized
declare -A CPTAC_BYTES=(
  [BRCA_Tumor]=21398351 [CCRCC_Tumor]=16629110 [COAD_Tumor]=12293004 [GBM_Tumor]=18033471 [HNSCC_Tumor]=18184418
  [LSCC_Tumor]=20631271 [LUAD_Tumor]=20132337 [OV_Tumor]=12506387 [PDAC_Tumor]=16800925 [UCEC_Tumor]=16560392
  [CCRCC_Normal]=13026061 [COAD_Normal]=12515956 [HNSCC_Normal]=10542735 [LSCC_Normal]=18920447
  [LUAD_Normal]=18491662 [OV_Normal]=3007610 [PDAC_Normal]=7177097 [UCEC_Normal]=3354332
)
cptac_get() {  # cptac_get COHORT ARM
  local f="$DL/cptac/$1/${1}_proteomics_gene_abundance_log2_reference_intensity_normalized_$2.txt"
  get "$CP/$1/$(basename "$f")" "$f" "${CPTAC_BYTES[${1}_$2]}"
  if [ "$CHECK_ONLY" != "1" ] && [ "$(stat -L -c %s "$f")" != "${CPTAC_BYTES[${1}_$2]}" ]; then
    echo "ERROR: $f is $(stat -L -c %s "$f") bytes, not the ${CPTAC_BYTES[${1}_$2]} of the copy used here" >&2; exit 1
  fi
}
for C in BRCA CCRCC COAD GBM HNSCC LSCC LUAD OV PDAC UCEC; do cptac_get "$C" Tumor; done
for C in CCRCC COAD HNSCC LSCC LUAD OV PDAC UCEC; do cptac_get "$C" Normal; done

# ---------------------------------------------- Tumor proteomes outside CPTAC (supplementary tables, PMC open access)
# Stewart et al. 2019 Nat Commun, lung squamous cell carcinoma (Moffitt), 108 tumors, TMT: sheet 'TMT Expression'
get "$PMC/PMC6687710.1/41467_2019_11452_MOESM6_ESM.xlsx" "$DL/cohorts/41467_2019_11452_MOESM6_ESM.xlsx" 12065881
# Johansson et al. 2019 Nat Commun, breast cancer (Oslo2), 45 tumors, TMT: sheet '1 Prot FDR 9995 quant'
get "$PMC/PMC6453966.1/41467_2019_9018_MOESM3_ESM.xlsx" "$DL/cohorts/41467_2019_9018_MOESM3_ESM.xlsx" 18293151
# Liu et al. 2021 Nat Commun, esophageal squamous cell carcinoma, 124 tumor and adjacent pairs: sheet 'b. 9,300 proteins'
get "$PMC/PMC8368010.1/41467_2021_25202_MOESM3_ESM.xlsx" "$DL/cohorts/41467_2021_25202_MOESM3_ESM.xlsx" 56974553

# ---------------------------------------------- Context: localization and topology of MANBAL and TMTC3
# OpenCell (Cho et al. 2022) endogenous-tag pull-downs in HEK293T cells: significant interactors of each tagged target
get "https://opencell.czbiohub.org/data/datasets/opencell-protein-interactions.csv" "$DL/context/opencell-protein-interactions.csv"
# Human Protein Atlas subcellular locations (immunofluorescence)
get "https://www.proteinatlas.org/download/tsv/subcellular_location.tsv.zip" "$DL/context/subcellular_location.tsv.zip"
# UniProt entry of MANBAL (length and membrane-spanning segment)
get "https://rest.uniprot.org/uniprotkb/Q9NQG1.json" "$DL/context/Q9NQG1.json"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
