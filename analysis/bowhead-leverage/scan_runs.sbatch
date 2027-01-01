#!/bin/bash
# Every scan run of the analysis in one job (submit from the repository root; run_all.sh does this):
#   sbatch --wait analysis/bowhead-leverage/scan_runs.sbatch
# Runs, each over all 30 alignment chunks: base (with the 200 permulated trait vectors), leave out the bowhead, the
# right whale, the bowhead and human together, each other long-lived species (LR >= 0.25), and two tree variants
# (full proxy branch for the bowhead-right whale pair; equal branch lengths). About 15 CPU-hours in total.
#SBATCH --job-name=bb_bowhead-leverage_scans
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=64
#SBATCH --mem=200G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
# relative BB_DATA and BB_PUBLIC are taken from the submission directory (the repository root)
case "${BB_DATA:-data}" in /*) export BB_DATA ;; *) export BB_DATA="$SLURM_SUBMIT_DIR/${BB_DATA:-data}" ;; esac
case "${BB_PUBLIC:-}" in ""|/*) ;; *) export BB_PUBLIC="$SLURM_SUBMIT_DIR/$BB_PUBLIC" ;; esac
mkdir -p "$BB_DATA/bowhead-leverage/work"
A=analysis/bowhead-leverage
PY="${BB_PYTHON:-python3}"
cd $A
others=$($PY -c "
import pandas as pd
t = pd.read_csv('results/scan_traits.tsv', sep='\t')
print(' '.join(t[(t.LR >= 0.25) & (t.species != 'Balaena_mysticetus')].species))")
{
  echo "base none base --perm"
  echo "nobow Balaena_mysticetus base"
  echo "noEgl Eubalaena_glacialis base"
  echo "nobow_nohuman Balaena_mysticetus,Homo_sapiens base"
  echo "proxyfull none proxyfull"
  echo "equal none equal"
  for s in $others; do echo "no_$s $s base"; done
} > "$BB_DATA/bowhead-leverage/work/scan_runs.txt"
# runs in parallel, 8 processes each; 02_scan.py skips runs that are finished or claimed by another copy of this job
P=$(( ${SLURM_CPUS_PER_TASK:-8} / 8 )); [ "$P" -ge 1 ] || P=1
xargs -P "$P" -L 1 bash -c "$PY"' 02_scan.py $0 $1 $2 8 $3 > /dev/null' < "$BB_DATA/bowhead-leverage/work/scan_runs.txt"
n=$(wc -l < "$BB_DATA/bowhead-leverage/work/scan_runs.txt")
m=$(ls results/runs/ 2>/dev/null | grep -c _summary.tsv || true)
echo "run summaries written: $m of $n (03_runs_table.py checks that all are present)"
