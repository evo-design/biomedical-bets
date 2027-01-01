#!/usr/bin/env bash
# Run the whole vole-g6pc2-loss analysis from the repository root.
#   bash analysis/vole-g6pc2-loss/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure 1
#   bash analysis/vole-g6pc2-loss/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Steps 01 to 03 run in one SLURM job (about 15 minutes on 8 cores, under 30 GB), submitted with sbatch --wait
# through run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3) and MINIPROT to a miniprot binary.
set -euo pipefail
stage="${1:-all}"
A=analysis/vole-g6pc2-loss
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/run_step.sbatch 01_toga.py 02_miniprot.py 03_burden.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
