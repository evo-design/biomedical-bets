#!/usr/bin/env bash
# Run the whole naprt-imidazoleacetate analysis from the repository root.
#   bash analysis/naprt-imidazoleacetate/run_all.sh all       # downloads (cached), steps 01-02, numbers.json, figures
#   bash analysis/naprt-imidazoleacetate/run_all.sh figures   # numbers.json and figures from the existing results/
# Step 01 is light (one core, under 2 GB, about two minutes) and runs in place. Step 02 reads about 4.4 GB of Open
# Targets parquet and is sent to SLURM (02_ot.sbatch); the script submits it and polls until the job has left the
# queue. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/naprt-imidazoleacetate
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_locus.py
    rm -f $A/results/numbers_ot.json
    jid=$(sbatch --parsable --export=ALL $A/02_ot.sbatch)
    echo "submitted $jid"
    while [ -n "$(squeue -h -j "$jid" 2>/dev/null || true)" ]; do sleep 30; done
    [ -s $A/results/numbers_ot.json ] || { echo "step 02 (job $jid) did not finish; see data/logs/" >&2; exit 1; }
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py
$PY $A/04_fig1.py
$PY $A/05_fig2.py
