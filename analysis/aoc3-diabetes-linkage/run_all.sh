#!/usr/bin/env bash
# Run the whole aoc3-diabetes-linkage analysis from the repository root.
#   bash analysis/aoc3-diabetes-linkage/run_all.sh all       # downloads (cached), step 1 on SLURM, step 2, numbers, figure
#   bash analysis/aoc3-diabetes-linkage/run_all.sh figures   # numbers.json and the figure from the existing results/
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
# Downloads are cached under DATA/aoc3-diabetes-linkage/dl; extracts of the large inputs go to DATA/aoc3-diabetes-linkage/tables.
set -euo pipefail
stage="${1:-all}"
A=analysis/aoc3-diabetes-linkage
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                          # public inputs (cached)
    sbatch --wait --export=ALL $A/compute.sbatch   # step 1: Open Targets extracts (about 1 minute, 26 GB)
    $PY -I $A/02_analysis.py                       # T2D at the two variants, LD, conditioning, colocalisation, AOC3 signals (seconds)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/08_numbers.py > /dev/null
$PY -I $A/09_fig1.py
