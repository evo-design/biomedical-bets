#!/usr/bin/env bash
# Run the whole ddx24-6q-dosage analysis from the repository root.
#   bash analysis/ddx24-6q-dosage/run_all.sh all       # downloads (cached), compute steps on SLURM, numbers.json, figures
#   bash analysis/ddx24-6q-dosage/run_all.sh figures   # numbers.json and the figures from the existing results/
# BB_PYTHON chooses the interpreter (default python3; needs pandas, pyarrow, numpy, scipy, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/ddx24-6q-dosage
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh                                   # public inputs (cached)
    mkdir -p data/logs
    # steps 01-03 on SLURM (run_step.sbatch, about 25 minutes, 2 CPUs, 24 GB); wait for the job and check its exit state
    jid=$(BB_PYTHON="$PY" sbatch --parsable --export=ALL $A/run_step.sbatch)
    echo "submitted $jid"
    while :; do   # poll the accounting state; a blank answer (accounting lag or a transient error) means wait
      state=$(sacct -n -X -j "$jid" -o State 2>/dev/null | head -1 | tr -d ' ' || true)
      case "$state" in
        COMPLETED) break ;;
        ""|PENDING|RUNNING|REQUEUED|CONFIGURING|COMPLETING|RESIZING|SUSPENDED|PREEMPTED) sleep 30 ;;
        *) echo "compute job $jid ended in state $state" >&2; exit 1 ;;
      esac
    done
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/06_numbers.py
$PY -I $A/07_fig1.py
$PY -I $A/08_fig2.py
