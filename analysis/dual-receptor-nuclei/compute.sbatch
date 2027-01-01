#!/bin/bash
#SBATCH --job-name=bb_dual-receptor-nuclei_compute
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/dual-receptor-nuclei/compute.sbatch
# The three extractions run side by side, then the gate analysis.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/dual-receptor-nuclei
PY="${BB_PYTHON:-python3}"
pids=()
for w in GSE225158 GSE293075 GSE161045; do
  $PY $A/01_extract.py $w > data/logs/bb_dual-receptor-nuclei_extract_${w}_${SLURM_JOB_ID}.log 2>&1 &
  pids+=($!)
done
for p in "${pids[@]}"; do
  wait "$p"   # set -e stops the job if any extraction failed
done
$PY $A/02_gate.py
echo "compute done"
