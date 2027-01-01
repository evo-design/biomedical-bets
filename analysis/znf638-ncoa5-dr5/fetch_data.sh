#!/usr/bin/env bash
# Download every public input used by analysis/znf638-ncoa5-dr5.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4 core files, BioGRID ORCS screens)
#   DL     = ${BB_DATA:-data}/znf638-ncoa5-dr5/dl         inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files (or links to them) can be placed there first. All inputs are open access; none needs a login or a data
# access agreement.
#
#   bash analysis/znf638-ncoa5-dr5/fetch_data.sh               # download what is missing (about 2.5 GB in total)
#   CHECK_ONLY=1 bash analysis/znf638-ncoa5-dr5/fetch_data.sh  # only check that every URL answers (1-byte request)
#   VERIFY=1 bash analysis/znf638-ncoa5-dr5/fetch_data.sh      # also re-check the checksums of files already present
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/znf638-ncoa5-dr5/dl"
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
get "$FS/51065489" "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv"         # 0.51 GB, RNA

# ---------------------------------------------------------------- BioGRID ORCS release 2.0.19 (human screens)
# Screens 2695 and 2698-2918: the 222 HAP1 query-knockout screens of Billmann et al. 2026 (qGI scores), plus the index.
ORCS_URL="https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"
ORCS_DIR="$PUB/data/biogrid_orcs/screens"
ORCS_FILES="BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt"
for s in 2695 $(seq 2698 2918); do
  ORCS_FILES="$ORCS_FILES BIOGRID-ORCS-SCREEN_${s}-2.0.19.screen.tab.txt"
done
if [ "$CHECK_ONLY" = "1" ]; then
  check "$ORCS_URL"
else
  missing=0
  for f in $ORCS_FILES; do [ -s "$ORCS_DIR/$f" ] || missing=1; done
  if [ "$missing" = "1" ]; then
    get "$ORCS_URL" "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"   # about 0.9 GB
    mkdir -p "$ORCS_DIR"
    # shellcheck disable=SC2086
    tar -xzf "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" -C "$ORCS_DIR" $ORCS_FILES
  else
    echo "have $ORCS_DIR (all 223 files used here)"
  fi
fi

# ---------------------------------------------------------------- Replogle et al. 2022 genome-wide Perturb-seq (K562)
# figshare article 20029387: pseudobulk expression per perturbation, z-normalised to non-targeting cells (day 8).
get "$FS/35773217" "$DL/replogle2022/K562_gwps_normalized_bulk_01.h5ad" md5 a3dfaa94ea8724217f5ecb1e14a5f0c8   # 0.37 GB

# ---------------------------------------------------------------- CCLE proteomics (Nusinow et al. 2020)
get "https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz" \
    "$DL/ccle_prot/protein_quant_current_normalized.csv.gz" md5 09482951df57c0c045fc17696b86c424   # 31 MB

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "fetch_data.sh: done"
