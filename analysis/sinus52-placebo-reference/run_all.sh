#!/usr/bin/env bash
# Run the whole sinus52-placebo-reference analysis from the repository root.
#   bash analysis/sinus52-placebo-reference/run_all.sh all       # downloads (cached), compute steps, numbers, figures
#   bash analysis/sinus52-placebo-reference/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps (01 to 05) run as one SLURM job (run_step.sbatch; about 5 minutes on one core, under 2 GB). It is
# submitted with plain sbatch and this script polls squeue until it finishes. Set LOCAL=1 to run the steps here instead.
# BB_PYTHON chooses the Python interpreter (default python3; needs numpy, pandas, scipy, openpyxl, matplotlib) and
# BB_RSCRIPT the Rscript (default Rscript; needs the Bioconductor package limma). BB_SBATCH_ARGS passes sbatch options.
set -euo pipefail
stage="${1:-all}"
A=analysis/sinus52-placebo-reference
export BB_PYTHON="${BB_PYTHON:-python3}"
export BB_RSCRIPT="${BB_RSCRIPT:-Rscript}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    command -v "$BB_RSCRIPT" > /dev/null || { echo "Rscript not found: set BB_RSCRIPT to an Rscript with limma" >&2; exit 1; }
    bash $A/fetch_data.sh
    if [ "${LOCAL:-0}" = "1" ]; then
      bash $A/run_step.sbatch
    else
      jid=$(sbatch --parsable --export=ALL ${BB_SBATCH_ARGS:-} $A/run_step.sbatch)
      echo "compute job $jid submitted"
      while squeue -h -j "$jid" 2> /dev/null | grep -q .; do sleep 20; done
      state=$(sacct -n -X -j "$jid" -o State | head -1 | tr -d ' ')
      [ "$state" = "COMPLETED" ] || { echo "compute job $jid ended in state $state" >&2; exit 1; }
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py
$PY $A/07_fig1.py
$PY $A/08_fig2.py
