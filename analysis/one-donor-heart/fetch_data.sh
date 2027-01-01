#!/usr/bin/env bash
# Download every public input used by analysis/one-donor-heart.
#
# Destination: DL = ${BB_DATA:-data}/one-donor-heart. Run from the repository root. Files that already exist and are
# non-empty are skipped. All inputs are open access (no login or data access agreement).
#
#   bash analysis/one-donor-heart/fetch_data.sh                # download what is missing (about 30 GB, mostly h5ad)
#   CHECK_ONLY=1 bash analysis/one-donor-heart/fetch_data.sh   # only check that every URL answers (1-byte range request)
#
# Local copies: if CXG_SNAPSHOT points to a directory of CELLxGENE h5ads named <dataset_id>.h5ad, files whose size
# matches the CELLxGENE Census 2023-12-15 source h5ad are linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/one-donor-heart"
CHECK_ONLY="${CHECK_ONLY:-0}"
CXG_SNAPSHOT="${CXG_SNAPSHOT:-}"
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
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ current Tabula Sapiens heart (CELLxGENE Discover)
# Collection e5f58829-1a66-40b5-a624-9046778e74f5 (revised 2026-06-11), dataset "Tabula Sapiens - Heart"
# (e6a11140-2545-46bc-929e-da243eed2cae), dataset version 82197577 (current when accessed on 2026-12-24).
get "https://datasets.cellxgene.cziscience.com/82197577-7914-45c0-9fde-6597a1da920f.h5ad" \
    "$DL/cellxgene/ts_heart_82197577.h5ad" "" 1164824995

# ------------------------------------------------ CELLxGENE Census 2023-12-15 (LTS) source h5ads
# 53d208b0 Tabula Sapiens - All Cells (release 1, with the hepatocyte-like heart cells relabelled "native cell")
# d4e69e01 Cells of the adult human heart (Litvinukova et al. 2020)
# d567b692 Heart Global, single cells and nuclei (Kanemaru et al. 2023)
# 65badd7a DCM/ACM heart cell atlas (Reichart et al. 2022)
# 4ed927e9 Single-nucleus cross-tissue reference maps (Eraslan et al. 2022)
# 5500c673 Integrated adult and foetal hearts
CENSUS=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
while read -r ds bytes; do
  get "$CENSUS/$ds.h5ad" "$DL/cellxgene/$ds.h5ad" "${CXG_SNAPSHOT:+$CXG_SNAPSHOT/$ds.h5ad}" "$bytes"
done <<'EOF'
53d208b0-2cfd-4366-9866-c3c6114081bc 10023120417
d4e69e01-3ba2-4d6b-a15d-e7048f78f22e 3043369448
d567b692-c374-4628-a508-8008f6778f22 5029774231
65badd7a-9262-4fd1-9ce2-eb5dc0ca8039 7135461669
4ed927e9-c099-49af-b8ce-a2652d069333 1384188764
5500c673-1610-40a0-86d9-64d987ae50e6 434391153
EOF

# ------------------------------------------------ GTEx v8 gene median TPM
get "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz" \
    "$DL/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz" "" 6952331

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: inputs in $DL"
