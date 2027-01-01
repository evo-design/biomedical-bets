#!/usr/bin/env bash
# Download the public inputs of analysis/hhla2-tmigd2-coloss. Run from the repository root:
#   bash analysis/hhla2-tmigd2-coloss/fetch_data.sh
#   TOGA_MIRROR=/path/to/copy bash analysis/hhla2-tmigd2-coloss/fetch_data.sh   # link TOGA files from a local copy
# Files land under ${BB_DATA:-data}/hhla2-tmigd2-coloss/. Existing files are kept, so a second run downloads nothing.
#   toga/  TOGA gene-loss tables with the human hg38 reference (Kirilenko et al. 2023, Science): overview.table.tsv and,
#          for each of the 681 query assemblies in toga_assemblies.tsv, loss_summ_data.tsv.gz (gene-level calls), from
#          https://genome.senckenberg.de/download/TOGA/human_hg38_reference/ (about 1.1 GB)
#   ncbi/  NCBI RefSeq protein records for HHLA2 and TMIGD2 in sixteen mammals and in human, through E-utilities
#          (written by 00_ncbi.py)
# Files were downloaded on December 27, 2026.
set -euo pipefail
A=analysis/hhla2-tmigd2-coloss
D="${BB_DATA:-data}/hhla2-tmigd2-coloss"
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
TOGA_MIRROR="${TOGA_MIRROR:-}"
PY="${BB_PYTHON:-python3}"
mkdir -p "$D/toga" "$D/ncbi"

get() {  # get URL DEST
  if [ -s "$2" ]; then return 0; fi
  mkdir -p "$(dirname "$2")"
  echo "get  $1"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused -o "$2.part" "$1"
  mv "$2.part" "$2"
}

toga_get() {  # toga_get RELATIVE_PATH
  local rel="$1" dest="$D/toga/$1"
  if [ ! -s "$dest" ] && [ -n "$TOGA_MIRROR" ]; then
    for m in "$TOGA_MIRROR/$rel" "$TOGA_MIRROR/species_tables/$rel"; do
      if [ -s "$m" ]; then mkdir -p "$(dirname "$dest")"; ln -sf "$m" "$dest"; return 0; fi
    done
  fi
  get "$TOGA/$rel" "$dest"
}

toga_get overview.table.tsv
n=0
while IFS=$'\t' read -r order dir; do
  case "$order" in order|"#"*|"") continue ;; esac
  toga_get "$order/$dir/loss_summ_data.tsv.gz"
  n=$((n + 1))
done < "$A/toga_assemblies.tsv"
echo "TOGA assemblies: $n"

(cd $A && $PY 00_ncbi.py)
echo "fetch_data.sh done"
