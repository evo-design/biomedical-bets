#!/usr/bin/env bash
# Download every public input used by analysis/dll3-opcs.
#
# Destination: DL = ${BB_DATA:-data}/dll3-opcs. Run from the repository root. Files that already exist and are non-empty
# are skipped. All inputs are open access (no login or data access agreement).
#
#   bash analysis/dll3-opcs/fetch_data.sh                   # download what is missing (about 200 GB, mostly h5ad)
#   CHECK_ONLY=1 bash analysis/dll3-opcs/fetch_data.sh      # only check that every URL answers (1-byte range request)
#
# Local copies: if CXG_SNAPSHOT points to a directory of CELLxGENE h5ads named <dataset_id>.h5ad (our copy was taken
# in August 2024), files of the expected size are linked instead of downloaded. GEO_CACHE (a directory holding the
# GEO files below under their GEO names) and OBO_CACHE (cl-basic.obo, uberon-basic.obo) work the same way.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/dll3-opcs"
A=analysis/dll3-opcs
CHECK_ONLY="${CHECK_ONLY:-0}"
CXG_SNAPSHOT="${CXG_SNAPSHOT:-}"
GEO_CACHE="${GEO_CACHE:-}"
FAILED=0

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"
      return 0
    fi
    echo "local copy $local_copy has an unexpected size; downloading instead" >&2
  fi
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- ontologies (release-pinned)
get "http://purl.obolibrary.org/obo/cl/releases/2026-11-13/cl-basic.obo" "$DL/obo/cl-basic.obo" \
    "${OBO_CACHE:+$OBO_CACHE/cl-basic.obo}"
get "http://purl.obolibrary.org/obo/uberon/releases/2026-11-05/uberon-basic.obo" "$DL/obo/uberon-basic.obo" \
    "${OBO_CACHE:+$OBO_CACHE/uberon-basic.obo}"

# ---------------------------------------------------------------- Garcia et al. 2022, GEO GSE173731 (epilepsy-surgery temporal lobe)
GEO=https://ftp.ncbi.nlm.nih.gov/geo
for f in GSE173731_brain.BBB.human.counts.rds.gz GSE173731_brain.BBB.human.meta.rds.gz; do
  get "$GEO/series/GSE173nnn/GSE173731/suppl/$f" "$DL/garcia_geo/$f" "${GEO_CACHE:+$GEO_CACHE/$f}"
done

# ---------------------------------------------------------------- Yang et al. 2022, GEO GSE163577 (12 control samples)
for f in GSM4982083_01_10_C GSM4982085_01_06_C GSM4982086_01_09_C GSM4982087_02_11_C GSM4982088_02_01_C \
         GSM4982091_03_03_C GSM4982092_03_09_C GSM4982096_04_09_C GSM4982100_O1_1OC_Ctx GSM4982101_O3_O3C_Ctx \
         GSM4982102_O3_O9C_Ctx GSM4982106_O4_O9C_Ctx; do
  gsm=${f%%_*}
  name="${f}_filtered_feature_bc_matrix.tar.gz"
  get "$GEO/samples/${gsm:0:7}nnn/$gsm/suppl/$name" "$DL/yang/$name" "${GEO_CACHE:+$GEO_CACHE/$name}"
done

# ---------------------------------------------------------------- CELLxGENE Discover h5ads (exact published versions)
# cellxgene_datasets.tsv lists the datasets (chosen by 00_scan_obs.py and 00_select_datasets.py) with the URL of the
# published version that was analysed (datasets.cellxgene.cziscience.com/<dataset_version_id>.h5ad) and its size.
while IFS=$'\t' read -r ds bytes url; do
  get "$url" "$DL/cellxgene/$ds.h5ad" "${CXG_SNAPSHOT:+$CXG_SNAPSHOT/$ds.h5ad}" "$bytes"
done < <(tail -n +2 "$A/cellxgene_datasets.tsv" | cut -f1-3)

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: inputs in $DL"
