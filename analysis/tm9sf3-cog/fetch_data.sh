#!/usr/bin/env bash
# Download every public input used by analysis/tm9sf3-cog into DL = ${BB_DATA:-data}/tm9sf3-cog/dl.
# Run from the repository root. Files that already exist and are non-empty are kept. DepMap and BioGRID ORCS files that
# are already in the shared public folder (PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}) are linked instead of being
# downloaded again. All inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/tm9sf3-cog/fetch_data.sh               # download what is missing (about 1.6 GB at most)
#   CHECK_ONLY=1 bash analysis/tm9sf3-cog/fetch_data.sh  # only check that every URL answers
# A file whose md5 differs from the copy the analysis used stops the script (set ALLOW_MD5_MISMATCH=1 to continue).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/tm9sf3-cog/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {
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
    if [ "$got" != "$md5" ]; then
      echo "ERROR $dest has md5 $got; the analysis used $md5 (a newer copy?)" >&2
      [ "${ALLOW_MD5_MISMATCH:-0}" = "1" ] || { echo "Set ALLOW_MD5_MISMATCH=1 to continue with this copy." >&2; exit 1; }
    fi
  fi
}

link_or_get() {  # link_or_get SHARED_COPY URL DEST [MD5]
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$3" ] && [ -s "$1" ]; then
    mkdir -p "$(dirname "$3")"; ln -sfn "$(realpath "$1")" "$3"
  fi
  get "$2" "$3" "${4:-}"
}

# ------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
link_or_get "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv" https://ndownloader.figshare.com/files/51064667 \
  "$DL/depmap_24q4/CRISPRGeneEffect.csv" 6edf7ade09b9b34199210b559d4745d3          # Chronos gene effect, 0.43 GB

# ------------------------------------------------------------- BioGRID ORCS release 2.0.19
# Billmann et al. 2026 (PubMed 42049019): 222 HAP1 query-knockout screens with qGI scores, screens 2695 and 2698-2918.
ORCS_URL="https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"
SCREENS="2695 $(seq 2698 2918)"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$ORCS_URL"
else
  mkdir -p "$DL/orcs"
  need=0
  for f in BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt $(for s in $SCREENS; do echo "BIOGRID-ORCS-SCREEN_${s}-2.0.19.screen.tab.txt"; done); do
    if [ ! -s "$DL/orcs/$f" ]; then
      if [ -s "$PUB/data/biogrid_orcs/screens/$f" ]; then ln -sfn "$(realpath "$PUB/data/biogrid_orcs/screens/$f")" "$DL/orcs/$f"; else need=1; fi
    fi
  done
  if [ "$need" = "1" ]; then
    get "$ORCS_URL" "$DL/orcs_archive/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"     # about 0.9 GB
    tar -xzf "$DL/orcs_archive/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" -C "$DL/orcs" \
      BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt $(for s in $SCREENS; do echo "BIOGRID-ORCS-SCREEN_${s}-2.0.19.screen.tab.txt"; done)
  else
    echo "have $DL/orcs (index and the 222 query screens)"
  fi
fi

# ------------------------------------------------------------- Sanger Project Score (Behan et al. 2019)
get https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip "$DL/sanger/essentiality_matrices.zip" \
  ed53315f884503cfcc191fc20d02649b                                                  # 0.24 GB

# ------------------------------------------------------------- protein interactions
get https://opencell.czbiohub.org/data/datasets/opencell-protein-interactions.csv \
  "$DL/opencell/opencell-protein-interactions.csv" ef93a4efa35ed49c41a79b2db617ba91
get https://bioplex.hms.harvard.edu/data/BioPlex_293T_Network_10K_Dec_2019.tsv \
  "$DL/bioplex/BioPlex_293T_Network_10K_Dec_2019.tsv" 3e4d18a9da218583ceff95a0bd1dada3
get https://bioplex.hms.harvard.edu/data/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv \
  "$DL/bioplex/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv" 25877d33ce9c551df82c0b87c3c965ab

# ------------------------------------------------------------- Replogle et al. 2022 K562 Perturb-seq (figshare 20029387)
get https://ndownloader.figshare.com/files/35773217 "$DL/replogle2022/K562_gwps_normalized_bulk_01.h5ad" \
  a3dfaa94ea8724217f5ecb1e14a5f0c8                                                  # 0.37 GB

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
