#!/usr/bin/env bash
# Download every public input used by analysis/nr2c2ap-elongator into DL = ${BB_DATA:-data}/nr2c2ap-elongator/dl.
# Run from the repository root. Files that already exist and are non-empty are kept. Files that are already in the
# shared public folder (PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}) are linked instead of being downloaded again.
# All inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/nr2c2ap-elongator/fetch_data.sh               # download what is missing (about 1.6 GB at most)
#   CHECK_ONLY=1 bash analysis/nr2c2ap-elongator/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/nr2c2ap-elongator/dl"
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
    [ "$got" = "$md5" ] || echo "NOTE $dest has md5 $got; the analysis used $md5 (a newer copy?)" >&2
  fi
}

link_or_get() {  # link_or_get SHARED_COPY URL DEST [MD5]
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$3" ] && [ -s "$1" ]; then
    mkdir -p "$(dirname "$3")"; ln -sfn "$(realpath "$1")" "$3"
  fi
  get "$2" "$3" "${4:-}"
}

# ------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
link_or_get "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv" "$FS/51064667" \
  "$DL/depmap_24q4/CRISPRGeneEffect.csv" 6edf7ade09b9b34199210b559d4745d3          # Chronos gene effect, 0.43 GB
get "$FS/51065159" "$DL/depmap_24q4/CRISPRScreenMap.csv" dda4409d030d486e8a66915990731a62   # screen -> model (library in ID)

# ------------------------------------------------------------- Sanger Project Score (Behan et al. 2019)
get https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip \
  "$DL/sanger/essentiality_matrices.zip" ed53315f884503cfcc191fc20d02649b          # 0.24 GB

# ------------------------------------------------------------- CCLE proteomics (Nusinow et al. 2020, Gygi lab)
link_or_get "$PUB/data/multiomics_shared/ccle_proteomics_nusinow2020.csv.gz" \
  https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz \
  "$DL/ccle_prot/protein_quant_current_normalized.csv.gz" 09482951df57c0c045fc17696b86c424   # 31 MB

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

# ------------------------------------------------------------- BioPlex 3.0 protein interactions (Huttlin et al. 2021)
get https://bioplex.hms.harvard.edu/data/BioPlex_293T_Network_10K_Dec_2019.tsv \
  "$DL/bioplex/BioPlex_293T_Network_10K_Dec_2019.tsv" 3e4d18a9da218583ceff95a0bd1dada3
get https://bioplex.hms.harvard.edu/data/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv \
  "$DL/bioplex/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv" 25877d33ce9c551df82c0b87c3c965ab

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
