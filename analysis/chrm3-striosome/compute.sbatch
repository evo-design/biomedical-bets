#!/bin/bash
#SBATCH --job-name=bb_chrm3-striosome_compute
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/chrm3-striosome/compute.sbatch
# The five extractions run side by side (peak memory about 30 GB), then the cohort and Xenium analyses.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/chrm3-striosome
PY="${BB_PYTHON:-python3}"
RS="${BB_RSCRIPT:-Rscript}"
DATA_DIR=$($PY -c "import sys; sys.path.insert(0, 'shared'); from paths import DATA; print(DATA)")
pids=()
for w in GSE225158 GSE293075 SEAAD10X XENIUM; do
  $PY $A/01_extract.py $w > data/logs/bb_chrm3-striosome_extract_${w}_${SLURM_JOB_ID}.log 2>&1 &
  pids+=($!)
done
$RS $A/01b_gse327450.R "$DATA_DIR" > data/logs/bb_chrm3-striosome_extract_GSE327450_${SLURM_JOB_ID}.log 2>&1 &
pids+=($!)
for p in "${pids[@]}"; do
  wait "$p"   # set -e stops the job if any extraction failed
done
$PY $A/02_cohorts.py
$PY $A/03_xenium.py
echo "compute done"
