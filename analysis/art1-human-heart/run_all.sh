#!/usr/bin/env bash
# Run the whole art1-human-heart analysis from the repository root.
#   bash analysis/art1-human-heart/run_all.sh all       # downloads (cached), compute steps, numbers.json, figures 1 and 2
#   bash analysis/art1-human-heart/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 to 07 run in one SLURM job (about 10 minutes from cached inputs, 12 GB), submitted with sbatch --wait
# through run_step.sbatch. Step 01 streams the Bgee tables on its first run and reuses its cache afterward.
# Set BB_PYTHON to choose the interpreter (default python3); step 07 needs blastn on PATH or next to the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/art1-human-heart
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh > /dev/null
    sbatch --wait --job-name="${SBATCH_JOB_NAME:-bb_art1-human-heart_compute}" $A/run_step.sbatch \
      01_fetch_bgee.py 02_cm2019.py 03_gtex.py 04_failing_hearts.py 05_proteomics.py 06_bgee.py 07_sequence_checks.py \
      > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/08_numbers.py > /dev/null
$PY $A/09_fig1.py
$PY $A/10_fig2.py
