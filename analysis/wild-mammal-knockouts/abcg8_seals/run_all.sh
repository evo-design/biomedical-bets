#!/usr/bin/env bash
# Run the whole wild-mammal-knockouts/abcg8_seals analysis from the repository root.
#   bash analysis/wild-mammal-knockouts/abcg8_seals/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure
#   bash analysis/wild-mammal-knockouts/abcg8_seals/run_all.sh figures   # numbers.json and the figure from the existing results/
# Steps 01 to 05 run in one SLURM job (about 10 minutes, 1 core, under 2 GB), submitted with sbatch --wait through
# run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3), MINIMAP2 to a minimap2 binary, and, for
# the first download only, SRA_BIN and ZSTD (see fetch_data.sh). BB_JOB_NAME sets the SLURM job name.
set -euo pipefail
stage="${1:-all}"
A=analysis/wild-mammal-knockouts/abcg8_seals
export BB_PYTHON="${BB_PYTHON:-python3}"
export MINIMAP2="${MINIMAP2:-minimap2}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name="${BB_JOB_NAME:-bb_wmk_abcg8_seals_compute}" $A/run_step.sbatch \
      01_windows.py 02_toga.py 03_refseq.py 04_liver.py 05_rawreads.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py > /dev/null
$PY $A/07_fig1.py
