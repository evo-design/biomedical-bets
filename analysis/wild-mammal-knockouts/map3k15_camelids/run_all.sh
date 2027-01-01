#!/usr/bin/env bash
# Run the whole wild-mammal-knockouts/map3k15_camelids analysis from the repository root.
#   bash analysis/wild-mammal-knockouts/map3k15_camelids/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure 1
#   bash analysis/wild-mammal-knockouts/map3k15_camelids/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Every step is light (one core, under 2 GB): reading the 681 TOGA tables takes 3 to 15 minutes depending on disk
# speed, the miniprot alignments to 14 genome regions take under a minute, and the RefSeq lookup takes seconds
# (network), so nothing is sent to SLURM.
# Set BB_PYTHON to choose the interpreter (needs pandas, pyarrow, requests, and matplotlib) and MINIPROT to point at a
# miniprot 0.18 binary if it is not on PATH.
set -euo pipefail
stage="${1:-all}"
A=analysis/wild-mammal-knockouts/map3k15_camelids
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "${BB_DATA:-data}/logs" $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_toga.py > /dev/null
    $PY $A/02_miniprot.py > /dev/null
    $PY $A/03_burden.py > /dev/null
    $PY $A/03b_refseq.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
