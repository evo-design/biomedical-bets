#!/usr/bin/env bash
# Run the whole the1c-slc13a3 analysis from the repository root.
#   bash analysis/the1c-slc13a3/run_all.sh all       # downloads (cached), every compute step, numbers.json, figures
#   bash analysis/the1c-slc13a3/run_all.sh figures   # numbers.json and the figures from the existing results/
# The compute steps run in one SLURM job (sbatch --wait). Snaptron responses are cached under
# $BB_DATA/the1c-slc13a3/snaptron/, so a second run makes no network calls. Set BB_PYTHON to choose the interpreter
# and BB_SBATCH_ARGS to pass extra sbatch options.
set -euo pipefail
stage="${1:-all}"
A=analysis/the1c-slc13a3
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_the1c-slc13a3_compute ${BB_SBATCH_ARGS:-} $A/run_step.sbatch \
      01_fetch_junctions.py 02_tcga_gtex.py 03_sra.py 04_protein.py 05_shah.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py
$PY $A/07_fig1.py
$PY $A/08_fig2.py
