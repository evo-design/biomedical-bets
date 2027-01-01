#!/usr/bin/env bash
# Download every public input of the f8-heart-endothelium analysis. Run from the repository root:
#   bash analysis/f8-heart-endothelium/fetch_data.sh                 # download what is missing (about 17 GB)
#   CHECK_ONLY=1 bash analysis/f8-heart-endothelium/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/f8-heart-endothelium/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement).
#
# Local copies: if CXG_SNAPSHOT points to a directory of CELLxGENE h5ads named <dataset_id>.h5ad, or BULK_CACHE to a
# directory laid out like ours (see the paths below), files of the expected size are linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/f8-heart-endothelium"
CHECK_ONLY="${CHECK_ONLY:-0}"
CXG_SNAPSHOT="${CXG_SNAPSHOT:-}"
BULK_CACHE="${BULK_CACHE:-}"
mkdir -p "$DL"/{cellxgene,cm2019,geo}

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
#   53d208b0  Tabula Sapiens, all cells (human)          48b37086  Tabula Muris Senis, 10x droplet, all cells (mouse)
#   8c42cfd0  human lung atlas, Travaglini et al. 2020    047d57f2  mouse lung development atlas, Zepp et al. 2021
CXG=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
for pair in 53d208b0-2cfd-4366-9866-c3c6114081bc:10023120417 48b37086-25f7-4ecd-be66-f5bb378e3aea:3656491974 \
            8c42cfd0-0b0a-46d5-910c-fc833d83c45e:588959280 047d57f2-4d14-45de-aa98-336c6f583750:744074310; do
  id=${pair%%:*}; bytes=${pair##*:}
  get "$CXG/$id.h5ad" "$DL/cellxgene/$id.h5ad" "$CXG_SNAPSHOT/$id.h5ad" "$bytes"
done
# Published dataset versions (datasets.cellxgene.cziscience.com/<dataset_version_id>.h5ad), saved under the dataset id:
#   7b6bab5a  mouse heart, kidney, liver, and pancreas after myocardial infarction (normal, that is sham-operated, arm used)
#   f854421b  human intercostal muscle endothelial cells, Kedlian et al. 2024
#   bedee313  mouse hindlimb muscle, Kedlian et al. 2024
#   cda48edf  human adipose vascular nuclei, Emont et al. 2022   e2529f66  mouse adipose vascular nuclei, Emont et al. 2022
CXV=https://datasets.cellxgene.cziscience.com
for row in 7b6bab5a-f9c4-4a56-9ed4-3b9079b14867:3ae58a8e-a64e-44b5-94c6-af55c88e02d3:2281441207 \
           f854421b-d231-4231-9b23-fc3be7fbee45:1c8b4d5e-2645-4b25-bc70-06143d9e6942:168748055 \
           bedee313-cbf4-44a5-a0cd-2ca5bb2068dc:7085b988-463e-4183-b33d-838e1f6ad739:502838366 \
           cda48edf-331d-4ada-96ea-104ccb3147dd:07eb26c9-5c25-4acc-8fd9-3f84556ac514:161209956 \
           e2529f66-d051-4670-b34a-7dca4e474f9f:e86943bb-693a-40f1-bf55-f1a51c2c6584:45485616; do
  IFS=: read -r id ver bytes <<< "$row"
  get "$CXV/$ver.h5ad" "$DL/cellxgene/$id.h5ad" "" "$bytes"
done

# --- Cleuren et al. 2019 endothelial translating ribosome affinity purification (EC-TRAP), GEO GSE138629 ---
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138629/suppl/GSE138629_GEO_TRAP_rSeq.csv.gz \
    "$DL/geo/GSE138629_GEO_TRAP_rSeq.csv.gz" "" 8384135

# --- Cardoso-Moreira et al. 2019 organ development series (ArrayExpress processed RPKM tables) ---
CMC="$BULK_CACHE/embryo_development/CardosoMoreira2019_EvoDevo_7species"
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6798/Mouse.RPKM.txt "$DL/cm2019/Mouse.RPKM.txt" \
    "$CMC/E-MTAB-6798_Mouse/Mouse.RPKM.txt" 121114240
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6811/Rat.RPKM.txt "$DL/cm2019/Rat.RPKM.txt" \
    "$CMC/E-MTAB-6811_Rat/Rat.RPKM.txt" 114583508
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6813/Rhesus.RPKM.txt "$DL/cm2019/Rhesus.RPKM.txt" \
    "$CMC/E-MTAB-6813_Macaque/Rhesus.RPKM.txt" 57778042
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6814/Human.RPKM.txt "$DL/cm2019/Human.RPKM.txt" \
    "$CMC/E-MTAB-6814_Human/Human.RPKM.txt" 143055113
echo "fetch done"
