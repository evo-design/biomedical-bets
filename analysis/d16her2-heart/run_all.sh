#!/usr/bin/env bash
# Run the whole d16her2-heart analysis from the repository root.
#   bash analysis/d16her2-heart/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/d16her2-heart/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 03 to 09 run in one SLURM job, submitted with sbatch --wait through run_step.sbatch. Set BB_PYTHON to choose the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/d16her2-heart
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
steps() {  # steps <job suffix> <sbatch options> -- <script>...: run the scripts in order in one SLURM job and wait
  local name="$1"; shift
  local opts=()
  while [ "$1" != "--" ]; do opts+=("$1"); shift; done
  shift
  sbatch --wait --job-name="bb_d16her2-heart_${name}" "${opts[@]}" $A/run_step.sbatch "$@" > /dev/null
}
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_fetch_junctions.py          # Snaptron web API (cached)
    $PY $A/02_fetch_xena.py               # UCSC Xena web API (cached)
    # one SLURM job for the compute steps (memory set by 05_gtex_portal.py; about 10 minutes in all)
    steps compute --mem=32G -- 03_shares.py 04_abundance.py 05_gtex_portal.py 06_baserate.py 07_controls.py \
      08_composition.py 09_uniqueness.py
    $PY $A/10_peptides.py                 # GPMDB look-ups (cached)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/11_numbers.py
$PY $A/12_fig1.py
$PY $A/13_fig2.py
