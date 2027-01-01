#!/usr/bin/env bash
# Download every public input used by analysis/erk2-mek-proxy.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4 core files)
#   DL     = ${BB_DATA:-data}/erk2-mek-proxy/dl      inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again. All inputs are open access; none needs a
# portal login or a data access agreement.
#
#   bash analysis/erk2-mek-proxy/fetch_data.sh               # download what is missing (about 1.4 GB in total)
#   CHECK_ONLY=1 bash analysis/erk2-mek-proxy/fetch_data.sh  # only check that every URL answers (1-byte request)
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/erk2-mek-proxy/dl"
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
get "$FS/51065750" "$DL/depmap_24q4/OmicsSomaticMutationsMatrixHotspot.csv"                   # 4 MB, hotspot calls
get "$FS/51065159" "$DL/depmap_24q4/CRISPRScreenMap.csv"                                      # screen -> model (library in ID)

# ---------------------------------------------------------------- GDSC release 8.5 fitted dose response (Sanger)
GD=https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5
get "$GD/GDSC2_fitted_dose_response_27Oct23.xlsx" "$DL/gdsc/GDSC2_fitted_dose_response_27Oct23.xlsx"   # 21 MB
get "$GD/GDSC1_fitted_dose_response_27Oct23.xlsx" "$DL/gdsc/GDSC1_fitted_dose_response_27Oct23.xlsx"   # 29 MB

# ---------------------------------------------------------------- DEMETER2 combined RNAi (McFarland et al. 2018)
# figshare article 6025238 (DEMETER2 data, v6): combined Achilles, DRIVE and Marcotte gene dependency scores.
get "$FS/13515395" "$DL/demeter2/D2_combined_gene_dep_scores.csv"                               # 0.16 GB

# ---------------------------------------------------------------- Sanger Project Score (Behan et al. 2019)
# Essentiality matrices; step 01 reads 01_corrected_logFCs.tsv directly from the zip.
get "https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip" "$DL/projectscore/essentiality_matrices.zip"  # 0.24 GB

# ---------------------------------------------------------------- Tahoe-100M cell lines (Cellosaurus accessions)
# The 50 cell-line contexts of the Tahoe-100M perturbation dataset as listed by the PIE release on Hugging Face.
get "https://huggingface.co/datasets/arcinstitute/PIE_tahoe100m/resolve/main/preprocessed/contexts.yaml" \
    "$DL/tahoe/contexts.yaml"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
