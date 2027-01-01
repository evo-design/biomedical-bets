#!/bin/bash
#SBATCH --job-name=bb_readthrough-undercount_compute
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=14
#SBATCH --mem=56G
#SBATCH --time=06:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/readthrough-undercount/compute.sbatch
# Runs every compute step. The SRA alignments (05) run in the background while the matrix steps (01-04) run.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/readthrough-undercount
PY="${BB_PYTHON:-python3}"
bash $A/05_align.sh > data/logs/bb_readthrough-undercount_align_${SLURM_JOB_ID}.log 2>&1 &
ALIGN=$!
$PY $A/01_extract.py
$PY $A/02_classes.py
$PY $A/03_survey.py
$PY $A/04_annotations.py
wait $ALIGN
$PY $A/06_rawreads.py
$PY $A/07_recount.py
echo "compute done"
