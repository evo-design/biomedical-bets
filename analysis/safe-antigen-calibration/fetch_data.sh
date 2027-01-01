#!/usr/bin/env bash
# Download every public input used by analysis/safe-antigen-calibration.
#
# Destination: DL = ${BB_DATA:-data}/safe-antigen-calibration. Run from the repository root. Files that already exist
# and are non-empty are skipped. All inputs are open access (no login or data access agreement).
#
#   bash analysis/safe-antigen-calibration/fetch_data.sh                # download what is missing (about 520 GB)
#   CHECK_ONLY=1 bash analysis/safe-antigen-calibration/fetch_data.sh   # only check that every URL answers
#
# Local copies: if CXG_SNAPSHOT points to a directory of CELLxGENE h5ads named <dataset_id>.h5ad (our copy holds the
# Census 2023-12-15 source files), files of the expected size are linked instead of downloaded. HPA_CACHE (a directory
# holding the three Human Protein Atlas v26 zip files under their download names) and OBO_CACHE (cl-basic.obo,
# uberon-basic.obo) work the same way.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/safe-antigen-calibration"
A=analysis/safe-antigen-calibration
CHECK_ONLY="${CHECK_ONLY:-0}"
CXG_SNAPSHOT="${CXG_SNAPSHOT:-}"
HPA_CACHE="${HPA_CACHE:-}"
OBO_CACHE="${OBO_CACHE:-}"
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

# ---------------------------------------------------------------- Human Protein Atlas v26 single-cell data
HPA=https://v26.proteinatlas.org/download/tsv
get "$HPA/rna_single_cell_read_count.zip" "$DL/hpa/rna_single_cell_read_count.zip" \
    "${HPA_CACHE:+$HPA_CACHE/rna_single_cell_read_count.zip}" 3631591573
get "$HPA/rna_single_cell_cluster.tsv.zip" "$DL/hpa/rna_single_cell_cluster.tsv.zip" \
    "${HPA_CACHE:+$HPA_CACHE/rna_single_cell_cluster.tsv.zip}" 203123283
get "$HPA/rna_single_cell_datasets.tsv.zip" "$DL/hpa/rna_single_cell_datasets.tsv.zip" \
    "${HPA_CACHE:+$HPA_CACHE/rna_single_cell_datasets.tsv.zip}" 1205

# ---------------------------------------------------------------- CELLxGENE h5ads (exact file versions analysed)
# cellxgene_datasets.tsv lists the datasets (chosen by 00_provenance.py) with the URL of a public file of exactly the
# size of the copy that was analysed.
while IFS=$'\t' read -r ds bytes url; do
  get "$url" "$DL/cellxgene/$ds.h5ad" "${CXG_SNAPSHOT:+$CXG_SNAPSHOT/$ds.h5ad}" "$bytes"
done < <(tail -n +2 "$A/cellxgene_datasets.tsv" | cut -f1-3)

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: inputs in $DL"
