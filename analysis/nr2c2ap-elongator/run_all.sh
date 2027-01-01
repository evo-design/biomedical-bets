#!/usr/bin/env bash
# Run the whole nr2c2ap-elongator analysis from the repository root.
#   bash analysis/nr2c2ap-elongator/run_all.sh all       # downloads (cached), step 01 through SLURM, numbers.json, figure
#   bash analysis/nr2c2ap-elongator/run_all.sh figures   # numbers.json and figure from the existing results/
# Step 01 is submitted with sbatch and the script polls the queue until the job ends. Without SLURM (or with
# BB_LOCAL=1), step 01 runs directly: (cd analysis/nr2c2ap-elongator && python3 01_compute.py)
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/nr2c2ap-elongator
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    if [ "${BB_LOCAL:-0}" = "1" ] || ! command -v sbatch >/dev/null 2>&1; then
      (cd $A && $PY 01_compute.py)
    else
      rm -f $A/results/numbers_01.json
      jid=$(sbatch --parsable --export=ALL $A/01_compute.sbatch)
      echo "submitted step 01 as job $jid"
      while [ -n "$(squeue -h -j "$jid" 2>/dev/null)" ]; do sleep 20; done
      [ -s $A/results/numbers_01.json ] || { echo "step 01 (job $jid) did not finish; see data/logs/" >&2; exit 1; }
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/02_numbers.py
$PY $A/03_fig1.py
