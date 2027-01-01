#!/bin/bash
#SBATCH --job-name=bb_fmo3-visceral-precursors_compute
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/fmo3-visceral-precursors/compute.sbatch
# The three single-nucleus extractions and the GTEx depot models run side by side, then the within-donor statistics.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/fmo3-visceral-precursors
PY="${BB_PYTHON:-python3}"
L=data/logs/bb_fmo3-visceral-precursors
pids=()
for n in emont laz_visceral laz_subcutaneous; do
  $PY $A/01_extract.py $n > ${L}_extract_${n}_${SLURM_JOB_ID}.log 2>&1 &
  pids+=($!)
done
$PY $A/03_gtex_depot.py > ${L}_gtex_${SLURM_JOB_ID}.log 2>&1 &
pids+=($!)
for p in "${pids[@]}"; do wait $p; done
$PY $A/02_stats.py > ${L}_stats_${SLURM_JOB_ID}.log 2>&1
echo "compute done"
