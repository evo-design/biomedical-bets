#!/usr/bin/env bash
# Run the whole ebf3-upstream-donor analysis from the repository root.
#   bash analysis/ebf3-upstream-donor/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1-2
#   bash analysis/ebf3-upstream-donor/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 03 (donor usage; streams the 1.1 GB SRA sample table) and 06 (SpliceAI and Pangolin) run in one SLURM job
# submitted with sbatch --wait (about 5 minutes once the model environment exists; building it adds about 5 minutes).
# Steps 04 and 05 are light and run directly. BB_PYTHON chooses the interpreter (default python3; needs numpy, scipy,
# and matplotlib); SPLICE_PYTHON is the Python 3.9-3.11 used once to build the model environment (06_splice_models.sh).
set -euo pipefail
stage="${1:-all}"
A=analysis/ebf3-upstream-donor
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL --job-name=bb_ebf3-upstream-donor_compute $A/run_step.sbatch \
      03_usage.py 06_splice_models.sh > /dev/null
    $PY $A/04_population.py
    $PY $A/05_structure.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/07_numbers.py > /dev/null
$PY $A/08_fig1.py
$PY $A/09_fig2.py
