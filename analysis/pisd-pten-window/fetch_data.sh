#!/usr/bin/env bash
# Download every public input used by analysis/pisd-pten-window.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4 core files)
#   DL     = ${BB_DATA:-data}/pisd-pten-window/dl         inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files (or links to them) can be placed there first. All inputs are open access; none needs a login or a data
# access agreement.
#
#   bash analysis/pisd-pten-window/fetch_data.sh               # download what is missing (about 3.5 GB in total)
#   CHECK_ONLY=1 bash analysis/pisd-pten-window/fetch_data.sh  # only check that every URL answers (1-byte request)
#   VERIFY=1 bash analysis/pisd-pten-window/fetch_data.sh      # also re-check the checksums of files already present
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/pisd-pten-window/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
VERIFY="${VERIFY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte only
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

check_sum() {  # check_sum FILE ALGO SUM
  [ "$2" = "-" ] && return 0
  local got
  got=$("${2}sum" "$1" | cut -d' ' -f1)
  if [ "$got" != "$3" ]; then echo "$2 mismatch for $1: $got (expected $3)" >&2; exit 1; fi
}

get() {  # get URL DEST [ALGO SUM]
  local url="$1" dest="$2" algo="${3:--}" sum="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then
    echo "have $dest"
    if [ "$VERIFY" = "1" ]; then check_sum "$dest" "$algo" "$sum"; fi
    return 0
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  check_sum "$dest.part" "$algo" "$sum"
  mv -f "$dest.part" "$dest"
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv"                                  # 0.43 GB, Chronos
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv"                                             # model table
get "$FS/51065324" "$PUB/data/depmap_24q4/OmicsCNGene.csv"                                       # 1.4 GB, relative copy number
get "$FS/51065489" "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv"         # 0.51 GB, RNA (MYC)
get "$FS/51064880" "$DL/depmap_24q4/CRISPRGeneEffectUncorrected.csv" md5 e676d7be715a902f315e0f996954fa7c   # 0.42 GB
get "$FS/51065747" "$DL/depmap_24q4/OmicsSomaticMutationsMatrixDamaging.csv" md5 cb20fdbe1cf3b9b0d8ed4f53e1f399b6
get "$FS/51064994" "$DL/depmap_24q4/CRISPRInferredModelEfficacy.csv" md5 dc1764de570b7b0adac1da60954ae930
get "$FS/51065027" "$DL/depmap_24q4/CRISPRInferredModelGrowthRate.csv" md5 0a3ff506d991f3f5f9a308b18c39bf5c
get "$FS/51064916" "$DL/depmap_24q4/CRISPRInferredCommonEssentials.csv" md5 545edef0d377f252db6e5e675201bd77

# ---------------------------------------------------------------- DEMETER2 Achilles RNAi (McFarland et al. 2018)
# figshare article 6025238 (DEMETER2 data, v6). PISD is absent from the combined file, so the Achilles file is used.
get "$FS/11489669" "$DL/demeter2/D2_Achilles_gene_dep_scores.csv" md5 0a27af7890020e90809fb7b354c8cf94   # 0.14 GB

# ---------------------------------------------------------------- Project Score (Behan et al. 2019)
# Essentiality matrices from the Cell Model Passports download page; 01_corrected_logFCs.tsv is used.
get "https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip" "$DL/projectscore/essentiality_matrices.zip" \
    sha256 52bc7a58e39cbe8b973a82868057431f4b645c325d4994d20f11531a875c9d46   # 0.24 GB

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "fetch_data.sh: done"
