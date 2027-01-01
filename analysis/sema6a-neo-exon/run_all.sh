#!/usr/bin/env bash
# Run the sema6a-neo-exon analysis from the repository root.
#   bash analysis/sema6a-neo-exon/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/sema6a-neo-exon/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 02 to 04 run in one SLURM job with sbatch --wait (about 3 CPU-minutes; step 04 reads the 1.1 GB SRA sample
# table, about 2 GB of memory). BB_LOCAL=1 runs them in this shell instead. Set BB_PYTHON to choose the interpreter
# (default python3; needs numpy, pandas, scipy, statsmodels, pyfaidx and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/sema6a-neo-exon
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_fetch_snaptron.py)          # Snaptron web API (cached)
    STEPS="02_structure.py 03_tcga_gtex.py 04_sra.py"
    if [ "${BB_LOCAL:-0}" = 1 ]; then
      bash $A/step.sbatch $STEPS
    else
      sbatch --wait -J bb_sema6a-neo-exon_steps $A/step.sbatch $STEPS > /dev/null
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null)
(cd $A && $PY 06_fig1.py)
(cd $A && $PY 07_fig2.py)
