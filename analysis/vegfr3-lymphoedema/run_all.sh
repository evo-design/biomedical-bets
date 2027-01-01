#!/usr/bin/env bash
# Run the whole vegfr3-lymphoedema analysis from the repository root.
#   bash analysis/vegfr3-lymphoedema/run_all.sh all       # downloads (cached), FAERS build and analysis (SLURM), trial
#                                                          # pool, label check, numbers.json, figure
#   bash analysis/vegfr3-lymphoedema/run_all.sh figures   # numbers.json and the figure from the existing results/
# The FAERS steps run as one SLURM job (sbatch --wait). Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/vegfr3-lymphoedema
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/04_compute.sbatch
    $PY -I $A/05_ctgov.py
    $PY -I $A/06_labels.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/07_numbers.py
$PY -I $A/08_fig1.py
