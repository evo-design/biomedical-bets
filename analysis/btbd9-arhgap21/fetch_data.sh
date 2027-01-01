#!/usr/bin/env bash
# Download every public input used by analysis/btbd9-arhgap21.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4)
#   DL     = ${BB_DATA:-data}/btbd9-arhgap21/dl  inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are kept, so local copies of the same
# public files can be placed there first to avoid downloading them again. All inputs are open access.
#
#   bash analysis/btbd9-arhgap21/fetch_data.sh               # download what is missing (about 1.3 GB if nothing is cached)
#   CHECK_ONLY=1 bash analysis/btbd9-arhgap21/fetch_data.sh  # only check that every URL answers (1-byte range request)
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/btbd9-arhgap21/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
UA="Mozilla/5.0 (compatible; research-data-client/1.0)"

check() {  # check URL: ask for the first byte only
  local code
  code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

note_sha() {  # note_sha DEST SHA256: warn (do not fail) if the file differs from the copy the analysis used
  local got
  got=$(sha256sum "$1" | cut -d' ' -f1)
  [ "$got" = "$2" ] || echo "NOTE $1 has sha256 $got; the analysis used $2 (a newer release?)" >&2
}

get() {  # get DEST SHA256 URL: keep an existing file, otherwise download it
  local dest="$1" sha="$2" url="$3"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then
    echo "have $dest"
  else
    mkdir -p "$(dirname "$dest")"
    echo "get  $url -> $dest"
    curl -fL -A "$UA" --retry 3 --retry-delay 10 -o "$dest.part" "$url"
    mv "$dest.part" "$dest"
  fi
  [ -z "$sha" ] || note_sha "$dest" "$sha"
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv" "" "$FS/51064667"                           # 0.43 GB, Chronos gene effects
get "$PUB/data/depmap_24q4/Model.csv" "" "$FS/51065297"                                      # lineage and patient of each model
get "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv" "" "$FS/51065489"  # 0.5 GB, log2(TPM+1)
get "$DL/depmap/CRISPRInferredModelEfficacy.csv" \
    bb036b5374b578f1cb316370be91112da9e2f24bd511756261f7e2bd92a58262 "$FS/51064994"
get "$DL/depmap/CRISPRInferredModelGrowthRate.csv" \
    e47ccea8f90be1c323c120a6ebfb4ea202beec1c413fbed4a9487b0f4003ea9c "$FS/51065027"

# ---------------------------------------------------------------- Billmann et al. 2026, Cell (doi 10.1016/j.cell.2026.03.044)
# Data S8 (HAP1 genetic-interaction matrix, corrected qGI scores of 298 query screens) is the member mmc9.zip of the
# supplementary archive that PubMed Central serves for PMC13281610 (about 0.28 GB); only mmc9.zip is kept.
S8="$DL/billmann/1-s2.0-S0092867426003454-mmc9.zip"
S8_SHA=4064b050451569000b92db944067c919d104d2ee5b2eb036197cad4ef6f29e29
S8_URL="https://pmc-oa-opendata.s3.amazonaws.com/PMC13281610.1/NIHMS2169707-supplement-Supp_Files.zip"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$S8_URL"
elif [ -s "$S8" ]; then
  echo "have $S8"; note_sha "$S8" "$S8_SHA"
else
  get "$DL/billmann/NIHMS2169707-supplement-Supp_Files.zip" \
      5284262221b3147c38d83f345b751412556429ecb3a1eacbb529e3b0bde88131 "$S8_URL"
  unzip -o -j "$DL/billmann/NIHMS2169707-supplement-Supp_Files.zip" "1-s2.0-S0092867426003454-mmc9.zip" -d "$DL/billmann"
  rm -f "$DL/billmann/NIHMS2169707-supplement-Supp_Files.zip"
  note_sha "$S8" "$S8_SHA"
fi

# ---------------------------------------------------------------- HGNC complete set (release of December 18, 2026)
# Gene symbols, previous symbols, chromosome bands, and Entrez IDs. The URL serves the current release; a newer
# release changes a few gene mappings, which the sha256 note flags.
HG="$DL/hgnc/hgnc_complete_set.txt.gz"
HG_SHA=9bfacdc88b4944c8051594cea534c0fa41970c2a52312f1f1d5b00e83fb98c65
HG_URL="https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$HG_URL"
elif [ -s "$HG" ]; then
  echo "have $HG"; note_sha "$HG" "$HG_SHA"
else
  get "$DL/hgnc/hgnc_complete_set.txt" "" "$HG_URL"
  gzip -n "$DL/hgnc/hgnc_complete_set.txt"
  note_sha "$HG" "$HG_SHA"
fi

# ---------------------------------------------------------------- DEMETER2 RNAi dependency scores (McFarland et al. 2018; figshare article 6025238, v6)
get "$DL/demeter2/D2_combined_gene_dep_scores.csv" "" "$FS/13515395"   # 0.16 GB, md5 e82566a48993753c20ea5f480f1867ec

# ---------------------------------------------------------------- Reactome pathways (release current on December 25, 2026)
get "$DL/reactome/ReactomePathways.gmt.zip" 417d34232f689fbfcd9c6f292eaf4acc6d4b3c94da1151652fbb33a4024f4c36 \
    "https://reactome.org/download/current/ReactomePathways.gmt.zip"

# ---------------------------------------------------------------- BioPlex 3.0 interaction networks (Huttlin et al. 2021)
get "$DL/bioplex/BioPlex_293T_Network_10K_Dec_2019.tsv" "" \
    "https://bioplex.hms.harvard.edu/data/BioPlex_293T_Network_10K_Dec_2019.tsv"     # md5 3e4d18a9da218583ceff95a0bd1dada3
get "$DL/bioplex/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv" "" \
    "https://bioplex.hms.harvard.edu/data/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv"  # md5 25877d33ce9c551df82c0b87c3c965ab

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
