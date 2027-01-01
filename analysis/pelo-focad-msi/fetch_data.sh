#!/usr/bin/env bash
# Download every public input used by analysis/pelo-focad-msi.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4 core files)
#   DL     = ${BB_DATA:-data}/pelo-focad-msi/dl      inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again. All inputs are open access; none needs a
# portal login or a data access agreement.
#
#   bash analysis/pelo-focad-msi/fetch_data.sh               # download what is missing (about 3.9 GB in total)
#   CHECK_ONLY=1 bash analysis/pelo-focad-msi/fetch_data.sh  # only check that every URL answers (1-byte request)
#
# The md5 sums are those of the copies the analysis used (DepMap values match the release manifest). One Cell Model
# Passports file is published only as "latest" (WGS_purple_CNV_genes_latest); a newer copy is reported, not refused.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/pelo-focad-msi/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

get() {  # get URL DEST [MD5]
  local url="$1" dest="$2" md5="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then
    echo "have $dest"
  else
    mkdir -p "$(dirname "$dest")"
    echo "get  $url -> $dest"
    curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
    mv "$dest.part" "$dest"
  fi
  if [ -n "$md5" ] && [ "${SKIP_MD5:-0}" != "1" ]; then
    local got
    got=$(md5sum "$dest" | cut -d' ' -f1)
    [ "$got" = "$md5" ] || echo "NOTE $dest has md5 $got, the analysis used $md5 (a newer release?)" >&2
  fi
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv"                              # 0.43 GB, Chronos
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv" 675210d17675f3517b0ce39a3c274f16
get "$FS/51065489" "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv"     # 0.51 GB, log2(TPM+1)
get "$FS/51065324" "$PUB/data/depmap_24q4/OmicsCNGene.csv"                                   # 1.39 GB, relative CN
get "$FS/51065726" "$PUB/data/depmap_24q4/OmicsSignatures.csv" 14bdb13656a584dab52e2959a1e11c5a   # MSIScore
get "$FS/51065720" "$DL/depmap_24q4/OmicsMicrosatelliteRepeatsProfile.csv" ad8c498cf0979bcfdef95ff16386ed61  # 93 MB
get "$FS/51065339" "$DL/depmap_24q4/OmicsDefaultModelProfiles.csv" 4d342a03701c0a4c0742fedb56c1de40
get "$FS/51065747" "$DL/depmap_24q4/OmicsSomaticMutationsMatrixDamaging.csv" cb20fdbe1cf3b9b0d8ed4f53e1f399b6  # 0.15 GB
get "$FS/51065027" "$DL/depmap_24q4/CRISPRInferredModelGrowthRate.csv" 0a3ff506d991f3f5f9a308b18c39bf5c

# ---------------------------------------------------------------- Sanger Project Score (Behan et al. 2019)
# Essentiality matrices; step 01 reads 03_scaledBayesianFactors.tsv directly from the zip.
get "https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip" "$DL/projectscore/essentiality_matrices.zip" \
    ed53315f884503cfcc191fc20d02649b                                                          # 0.24 GB

# ---------------------------------------------------------------- Cell Model Passports (Wellcome Sanger Institute)
CMP=https://cog.sanger.ac.uk/cmp/download
get "$CMP/Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip" \
    "$DL/cmp/Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip" c210c5bd4353c24d8812291aded88816  # 0.20 GB
get "$CMP/Organoids_fitness_scores_20260723.zip" "$DL/cmp/Organoids_fitness_scores_20260723.zip" 8ab35be33a845d16eca163c61cf92583
get "$CMP/model_list_20261013.csv" "$DL/cmp/model_list_20261013.csv" 1fb091826232329b113be84bdccd065e
get "$CMP/WGS_purple_CNV_genes_latest.csv.gz" "$DL/cmp/WGS_purple_CNV_genes_latest.csv.gz" 630a9a93bfbf66f94e15d820892a0621  # 0.19 GB

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
