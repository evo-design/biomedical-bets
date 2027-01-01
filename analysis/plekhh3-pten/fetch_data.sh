#!/usr/bin/env bash
# Download every public input used by analysis/plekhh3-pten.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4 core files, BioGRID ORCS)
#   DL     = ${BB_DATA:-data}/plekhh3-pten/dl        inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again. All inputs are open access; none needs a
# portal login or a data access agreement.
#
#   bash analysis/plekhh3-pten/fetch_data.sh               # download what is missing (about 4 GB in total)
#   CHECK_ONLY=1 bash analysis/plekhh3-pten/fetch_data.sh  # only check that every URL answers (1-byte request)
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/plekhh3-pten/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte only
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
    curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
    mv "$dest.part" "$dest"
  fi
  if [ -n "$md5" ]; then
    local got
    got=$(md5sum "$dest" | cut -d' ' -f1)
    [ "$got" = "$md5" ] || echo "NOTE $dest has md5 $got; the analysis used $md5 (a newer copy?)" >&2
  fi
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
# md5 values are those published by figshare for each file.
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv" 6edf7ade09b9b34199210b559d4745d3   # 0.43 GB, Chronos
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv"
get "$FS/51065489" "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv"            # 0.51 GB
get "$FS/51065324" "$PUB/data/depmap_24q4/OmicsCNGene.csv" 4696565fa74dc805983bc278b4a41802        # 1.39 GB, relative CN
get "$FS/51065747" "$DL/depmap_24q4/OmicsSomaticMutationsMatrixDamaging.csv" cb20fdbe1cf3b9b0d8ed4f53e1f399b6
get "$FS/51065303" "$DL/depmap_24q4/OmicsAbsoluteCNGene.csv" 16afffb33230de2fd13e15e753e28a9b     # 0.24 GB, absolute CN
get "$FS/51063575" "$DL/depmap_24q4/AvanaGuideMap.csv" 380bb5e44d36e16bbc66123e3560e302             # guide coordinates

# ---------------------------------------------------------------- DepMap Public 26Q1 Chronos gene effect (figshare 31660582)
# A later release (1,208 lines, mostly the same lines), used as a re-analysis check.
get "$FS/67214582" "$DL/depmap_26q1/CRISPRGeneEffect_26Q1.csv"                                      # 0.41 GB

# ---------------------------------------------------------------- Sanger Project Score (Behan et al. 2019)
# Essentiality matrices; step 01 reads EssentialityMatrices/01_corrected_logFCs.tsv directly from the zip.
get "https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip" "$DL/projectscore/essentiality_matrices.zip"  # 0.24 GB

# ---------------------------------------------------------------- Replogle et al. 2022, K562 genome-wide Perturb-seq
# plus.figshare.com article 20029387: pseudobulk expression profile of each CRISPRi perturbation, z-normalized to
# non-targeting controls.
get "$FS/35773217" "$DL/gwps/K562_gwps_normalized_bulk_01.h5ad"                                     # 375 MB

# ---------------------------------------------------------------- BioGRID ORCS release 2.0.19 (human screens)
# The 222 HAP1 query-knockout screens of Billmann et al. 2026 (screen IDs 2695 and 2698-2918; score 1 = qGI).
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
    echo "have $ORCS_DIR (index and the 222 screens used here)"
  fi
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
