#!/usr/bin/env bash
# Download every public input used by analysis/myh10-myh9.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4 core files, BioGRID ORCS)
#   DL     = ${BB_DATA:-data}/myh10-myh9/dl          inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again.
# All inputs are open access; none needs a portal login or a data access agreement.
#
#   bash analysis/myh10-myh9/fetch_data.sh               # download what is missing (about 6 GB in total)
#   CHECK_ONLY=1 bash analysis/myh10-myh9/fetch_data.sh  # only check that every URL answers (1-byte range request)
#
# The Cell Model Passports RNA-seq file is published only as "latest". The analysis used the copy with the md5 sum
# below (downloaded 2026-12-24); a newer copy is reported, not refused.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/myh10-myh9/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [MD5]
  local url="$1" dest="$2" md5="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then
    echo "have $dest"
  else
    mkdir -p "$(dirname "$dest")"
    echo "get  $url -> $dest"
    curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
    mv "$dest.part" "$dest"
  fi
  if [ -n "$md5" ]; then
    local got
    got=$(md5sum "$dest" | cut -d' ' -f1)
    [ "$got" = "$md5" ] || echo "NOTE $dest has md5 $got, the analysis used $md5 (a newer release?)" >&2
  fi
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv"                              # 0.43 GB, Chronos
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv"
get "$FS/51065489" "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv"     # 0.51 GB
get "$FS/51065324" "$PUB/data/depmap_24q4/OmicsCNGene.csv"                                   # 1.39 GB, relative CN
get "$FS/51065726" "$PUB/data/depmap_24q4/OmicsSignatures.csv"
get "$FS/51065027" "$DL/depmap_24q4/CRISPRInferredModelGrowthRate.csv" 0a3ff506d991f3f5f9a308b18c39bf5c
get "$FS/51065183" "$DL/depmap_24q4/Gene.csv" ec139ccb21b8ccb0714f21bdcc6f4137              # gene locations, UniProt
get "$FS/51065159" "$DL/depmap_24q4/CRISPRScreenMap.csv" dda4409d030d486e8a66915990731a62     # screen -> library
get "$FS/51063560" "$DL/depmap_24q4/AchillesCommonEssentialControls.csv" 9cc07e7ebc282984d8107341dfde8f26
get "$FS/51063566" "$DL/depmap_24q4/AchillesNonessentialControls.csv" ca6a757db1cae49b913423ce73b818cf

# ---------------------------------------------------------------- ProCan-DepMapSanger proteomics (Gonçalves et al. 2022)
# figshare article 19345397: averaged protein matrix, 8,498 proteins.
get "$FS/34411172" "$DL/procan/ProCan-DepMapSanger_protein_matrix_8498_averaged.txt"            # 94 MB

# ---------------------------------------------------------------- DEMETER2 combined RNAi (McFarland et al. 2018)
# figshare article 6025238 (DEMETER2 data, v6): combined Achilles, DRIVE and Marcotte gene dependency scores.
get "$FS/13515395" "$DL/demeter2/D2_combined_gene_dep_scores.csv" e82566a48993753c20ea5f480f1867ec   # 0.16 GB

# ---------------------------------------------------------------- Cell Model Passports organoids (Wellcome Sanger Institute)
CMP=https://cog.sanger.ac.uk/cmp/download
get "$CMP/Organoids_fitness_scores_20260723.zip" "$DL/cmp/Organoids_fitness_scores_20260723.zip" 8ab35be33a845d16eca163c61cf92583
get "$CMP/model_list_20261013.csv" "$DL/cmp/model_list_20261013.csv" 1fb091826232329b113be84bdccd065e
get "$CMP/rnaseq_latest.csv.gz" "$DL/cmp/rnaseq_latest.csv.gz" be2db3d16a3583b5be8dda3dfed3f787                  # 1.17 GB

# ---------------------------------------------------------------- BioGRID ORCS release 2.0.19 (human screens)
# Screens are selected in 03_external.py from the release index; the whole human archive is extracted.
ORCS_URL="https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"
ORCS_DIR="$PUB/data/biogrid_orcs/screens"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$ORCS_URL"
elif [ -s "$ORCS_DIR/BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt" ] && \
     [ "$(ls "$ORCS_DIR" | grep -c 'screen.tab.txt$')" -ge 2000 ]; then
  echo "have $ORCS_DIR"
else
  get "$ORCS_URL" "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"                # about 0.9 GB
  mkdir -p "$ORCS_DIR"
  tar -xzf "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" -C "$ORCS_DIR"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
