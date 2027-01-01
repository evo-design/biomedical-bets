#!/bin/bash
#SBATCH --job-name=bb_afg3l2-species-gap_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=2:00:00
#SBATCH --output=data/logs/bb_afg3l2-species-gap_compute_%j.log
#SBATCH --requeue
# Extract the BioGRID ORCS screens used, scale every screen (01_screens.py), and run the genome check (02_locus.py).
# Run from the repository root (run_all.sh submits it). Takes about 5 minutes.
set -euo pipefail
A=analysis/afg3l2-species-gap
D="${BB_DATA:-data}/afg3l2-species-gap"
PY="${BB_PYTHON:-python3}"
mkdir -p "$D/work/orcs"
extract() {  # extract SPECIES SCREEN_ID...
  local sp="$1"; shift
  local members=("BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt")   # score types, checked by 01_screens.py
  for i in "$@"; do members+=("BIOGRID-ORCS-SCREEN_${i}-2.0.19.screen.tab.txt"); done
  mkdir -p "$D/work/orcs/$sp"
  tar -xzf "$D/orcs/BIOGRID-ORCS-ALL-$sp-2.0.19.screens.tar.gz" -C "$D/work/orcs/$sp" "${members[@]}"
}
MOUSE_IDS=$(cd $A && $PY -c "from common import MOUSE; print(' '.join(map(str, MOUSE)))")
HUMAN_IDS=$(cd $A && $PY -c "from common import HUMAN_TKO; print(' '.join(map(str, HUMAN_TKO)))")
VERO_ID=$(cd $A && $PY -c "from common import VERO; print(VERO)")
extract mus_musculus $MOUSE_IDS
extract homo_sapiens $HUMAN_IDS
extract chlorocebus_sabaeus $VERO_ID
(cd $A && $PY 01_screens.py)
(cd $A && $PY 02_locus.py)
