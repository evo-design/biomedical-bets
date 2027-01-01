#!/usr/bin/env bash
# Download every public input of the factor-d-fibroblasts analysis. Run from the repository root:
#   bash analysis/factor-d-fibroblasts/fetch_data.sh                 # download what is missing (about 24 GB)
#   CHECK_ONLY=1 bash analysis/factor-d-fibroblasts/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/factor-d-fibroblasts/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement).
#
# Local copies: if CXG_SNAPSHOT points to a directory of CELLxGENE h5ads named <dataset_id>.h5ad, or BULK_CACHE to a
# directory laid out like ours (see the paths below), files of the expected size are linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/factor-d-fibroblasts"
CHECK_ONLY="${CHECK_ONLY:-0}"
CXG_SNAPSHOT="${CXG_SNAPSHOT:-}"
BULK_CACHE="${BULK_CACHE:-}"
mkdir -p "$DL"/{cellxgene,cm2019}

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"
      return 0
    fi
    echo "local copy $local_copy has an unexpected size; downloading instead" >&2
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# --- CELLxGENE Discover h5ads (raw counts) ---
# Census release of 2023-12-15 source h5ads (named by dataset id):
#   53d208b0  Tabula Sapiens, all cells (human, 24 organs)
#   48b37086  Tabula Muris Senis, 10x droplet, all cells (mouse)
#   98e5ea9f  Tabula Muris Senis, Smart-seq2 (FACS), all cells (mouse)
#   574e9f9e  human prostate, Joseph et al. 2021 (all human cells)
#   2a262b59  mouse prostate and urethra, Joseph et al. 2021 (all mouse cells)
#   d4e69e01  adult human heart, Litvinukova et al. 2020 (all cells and nuclei)
CXG=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
for pair in 53d208b0-2cfd-4366-9866-c3c6114081bc:10023120417 48b37086-25f7-4ecd-be66-f5bb378e3aea:3656491974 \
            98e5ea9f-16d6-47ec-a529-686e76515e39:2574335918 574e9f9e-f8b4-41ef-bf19-89a9964fd9c7:1304137438 \
            2a262b59-7936-4ecd-b656-248247a0559f:915015752 d4e69e01-3ba2-4d6b-a15d-e7048f78f22e:3043369448; do
  id=${pair%%:*}; bytes=${pair##*:}
  get "$CXG/$id.h5ad" "$DL/cellxgene/$id.h5ad" "$CXG_SNAPSHOT/$id.h5ad" "$bytes"
done
# Published dataset versions (datasets.cellxgene.cziscience.com/<dataset_version_id>.h5ad), saved under the dataset id:
#   1851b6ab  human intercostal muscle fibroblasts and Schwann cells, Kedlian et al. 2024
#   bedee313  mouse hindlimb muscle cells and nuclei, Kedlian et al. 2024
#   7b6bab5a  mouse heart, kidney, liver, and pancreas, normal and after myocardial infarction (normal arm used)
#   b2dd6bc9  mouse dermal fibroblast atlas (normal skin used)
CXV=https://datasets.cellxgene.cziscience.com
for row in 1851b6ab-2386-40a1-8c2a-b7cd895b889e:e3839dff-d480-4b2d-83c0-fc54ec40b9e3:194498797 \
           bedee313-cbf4-44a5-a0cd-2ca5bb2068dc:7085b988-463e-4183-b33d-838e1f6ad739:502838366 \
           7b6bab5a-f9c4-4a56-9ed4-3b9079b14867:3ae58a8e-a64e-44b5-94c6-af55c88e02d3:2281441207 \
           b2dd6bc9-36ed-4cd4-a2b3-51f6a2386afa:f12b05d8-b9c6-4625-800d-fa844d390c27:1165462757; do
  IFS=: read -r id ver bytes <<< "$row"
  get "$CXV/$ver.h5ad" "$DL/cellxgene/$id.h5ad" "$CXG_SNAPSHOT/$id.h5ad" "$bytes"
done

# --- Cardoso-Moreira et al. 2019 organ development series (ArrayExpress processed RPKM tables) ---
CMC="$BULK_CACHE/embryo_development/CardosoMoreira2019_EvoDevo_7species"
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6814/Human.RPKM.txt "$DL/cm2019/Human.RPKM.txt" \
    "$CMC/E-MTAB-6814_Human/Human.RPKM.txt"
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6813/Rhesus.RPKM.txt "$DL/cm2019/Rhesus.RPKM.txt" \
    "$CMC/E-MTAB-6813_Macaque/Rhesus.RPKM.txt" 57778042
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6798/Mouse.RPKM.txt "$DL/cm2019/Mouse.RPKM.txt" \
    "$CMC/E-MTAB-6798_Mouse/Mouse.RPKM.txt"
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6811/Rat.RPKM.txt "$DL/cm2019/Rat.RPKM.txt" \
    "$CMC/E-MTAB-6811_Rat/Rat.RPKM.txt" 114583508
echo "fetch done"
