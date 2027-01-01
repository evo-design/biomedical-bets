#!/usr/bin/env bash
# Download every public input of the ccl24-human-macrophages analysis. Run from the repository root:
#   bash analysis/ccl24-human-macrophages/fetch_data.sh                 # download what is missing (about 53 GB)
#   CHECK_ONLY=1 bash analysis/ccl24-human-macrophages/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/ccl24-human-macrophages/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement).
#
# Local copies: if CXG_SNAPSHOT points to a directory of CELLxGENE h5ads named <dataset_id>.h5ad, BULK_CACHE to a
# directory laid out like ours (see the paths below), or GEO_CACHE to a directory holding GSE136103_RAW.tar, files of the
# expected size are linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/ccl24-human-macrophages"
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

# --- CELLxGENE Discover h5ads (raw counts), Census release of 2023-12-15 source h5ads (named by dataset id) ---
#   e84f2780  human liver, all cells, Guilliams et al. 2022
#   ddb22b3d  healthy human liver, integrated, Andrews et al. 2022
#   d4e69e01  adult human heart, all cells and nuclei, Litvinukova et al. 2020
#   65badd7a  dilated, arrhythmogenic, and non-compaction cardiomyopathy and normal hearts, all nuclei, Reichart et al. 2022
#   1c739a3e  human myocardial infarction, all nuclei, Kuppe et al. 2022
#   53d208b0  Tabula Sapiens, all cells
#   9f222629  integrated human lung cell atlas, full (health and disease), Sikkema et al. 2023
#   6202a243  Tabula Muris Senis liver, droplet       4546e757  Tabula Muris Senis liver, plate
#   1fe63353  Tabula Muris Senis heart, droplet       1efd4700  Tabula Muris Senis heart, plate
CXG=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
for pair in e84f2780-51e8-4cfa-8aa0-13bbfef677c7:1022507135 ddb22b3d-a75c-4dd1-9730-dff7fc8ca530:693198262 \
            d4e69e01-3ba2-4d6b-a15d-e7048f78f22e:3043369448 65badd7a-9262-4fd1-9ce2-eb5dc0ca8039:7135461669 \
            1c739a3e-c3f5-49d5-98e0-73975e751201:1919705747 53d208b0-2cfd-4366-9866-c3c6114081bc:10023120417 \
            9f222629-9e39-47d0-b83f-e08d610c7479:21785474161 6202a243-b713-4e12-9ced-c387f8483dea:133771886 \
            4546e757-34d0-4d17-be06-538318925fcd:69487911 1fe63353-9e75-4824-aa30-ed8d84be748c:148387585 \
            1efd4700-87dd-4b45-8762-11ba3fea7a65:212535116; do
  id=${pair%%:*}; bytes=${pair##*:}
  get "$CXG/$id.h5ad" "$DL/cellxgene/$id.h5ad" "$CXG_SNAPSHOT/$id.h5ad" "$bytes"
done

# --- Ramachandran et al. 2019, GEO GSE136103: per-sample 10x count matrices (human healthy and cirrhotic liver, CD45+
#     and CD45- fractions; mouse healthy and CCl4-fibrotic liver myeloid cells) ---
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136103/suppl/GSE136103_RAW.tar "$DL/geo/GSE136103_RAW.tar" \
    "${GEO_CACHE:-}/GSE136103_RAW.tar" 436234240

# --- Cardoso-Moreira et al. 2019 organ development series (ArrayExpress processed RPKM tables) ---
CMC="$BULK_CACHE/embryo_development/CardosoMoreira2019_EvoDevo_7species"
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6814/Human.RPKM.txt "$DL/cm2019/Human.RPKM.txt" \
    "$CMC/E-MTAB-6814_Human/Human.RPKM.txt"
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6798/Mouse.RPKM.txt "$DL/cm2019/Mouse.RPKM.txt" \
    "$CMC/E-MTAB-6798_Mouse/Mouse.RPKM.txt"
echo "fetch done"
