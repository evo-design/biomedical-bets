#!/usr/bin/env bash
# Run the whole wild-mammal-knockouts/angptl3_rousettes analysis from the repository root.
#   bash analysis/wild-mammal-knockouts/angptl3_rousettes/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure 1
#   bash analysis/wild-mammal-knockouts/angptl3_rousettes/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# The compute steps (01 to 04, with miniprot and BLASTP) run in one SLURM job (about 15 minutes, 8 CPUs, 40 GB),
# submitted with sbatch --wait through 03_compute.sbatch. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/wild-mammal-knockouts/angptl3_rousettes
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/03_compute.sbatch > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
