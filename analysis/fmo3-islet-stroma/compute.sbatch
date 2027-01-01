#!/bin/bash
#SBATCH --job-name=bb_fmo3-islet-stroma_compute
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/fmo3-islet-stroma/compute.sbatch
# The three CELLxGENE extractions and the smaller datasets run side by side, then the statistics.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/fmo3-islet-stroma
PY="${BB_PYTHON:-python3}"
pids=()
for w in islet48 hpap tms; do
  $PY $A/01_extract_cxg.py $w > data/logs/bb_fmo3-islet-stroma_extract_${w}_${SLURM_JOB_ID}.log 2>&1 &
  pids+=($!)
done
$PY $A/02_islet_sets.py > data/logs/bb_fmo3-islet-stroma_sets_${SLURM_JOB_ID}.log 2>&1 &
pids+=($!)
$PY $A/03_cptac.py > data/logs/bb_fmo3-islet-stroma_cptac_${SLURM_JOB_ID}.log 2>&1 &
pids+=($!)
for p in "${pids[@]}"; do
  wait "$p"   # set -e stops the job if any step failed
done
$PY $A/04_stats.py
echo "compute done"
