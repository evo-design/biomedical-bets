#!/usr/bin/env bash
# Download every public input used by analysis/gpi-complex-i.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4 core files)
#   DL     = ${BB_DATA:-data}/gpi-complex-i/dl       inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again.
# All inputs are open access; none needs a portal login or a data access agreement.
#
#   bash analysis/gpi-complex-i/fetch_data.sh               # download what is missing (about 3.4 GB in total)
#   CHECK_ONLY=1 bash analysis/gpi-complex-i/fetch_data.sh  # only check that every URL answers (1-byte range request)
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/gpi-complex-i/dl"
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
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv"                              # 0.43 GB, Chronos
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv"
get "$FS/51065489" "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv"     # 0.51 GB
get "$FS/51065324" "$PUB/data/depmap_24q4/OmicsCNGene.csv"                                   # 1.39 GB, relative CN
get "$FS/51065732" "$PUB/data/depmap_24q4/OmicsSomaticMutations.csv"                         # 0.34 GB
get "$FS/51065717" "$DL/depmap_24q4/OmicsLoH.csv"                                             # 0.24 GB
get "$FS/51065027" "$DL/depmap_24q4/CRISPRInferredModelGrowthRate.csv"
get "$FS/51064916" "$DL/depmap_24q4/CRISPRInferredCommonEssentials.csv"
get "$FS/51065183" "$DL/depmap_24q4/Gene.csv"                                                 # HGNC symbols and UniProt IDs

# ---------------------------------------------------------------- CCLE proteomics (Nusinow et al. 2020, Gygi lab)
get "https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz" \
    "$DL/ccle_prot/protein_quant_current_normalized.csv.gz"

# ---------------------------------------------------------------- ProCan-DepMapSanger proteomics (Gonçalves et al. 2022)
# figshare article 19345397: averaged protein matrix, 8,498 proteins.
get "$FS/34411172" "$DL/procan/ProCan-DepMapSanger_protein_matrix_8498_averaged.txt"            # 94 MB

# ---------------------------------------------------------------- DEMETER2 combined RNAi (McFarland et al. 2018)
# figshare article 6025238 (DEMETER2 data, v6): combined Achilles, DRIVE and Marcotte gene dependency scores.
get "$FS/13515395" "$DL/demeter2/D2_combined_gene_dep_scores.csv"                               # 0.16 GB

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
