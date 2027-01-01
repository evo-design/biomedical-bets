#!/bin/bash
#SBATCH --job-name=bb_onek1k-unspliced-pools_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/onek1k-unspliced-pools/01_compute.sbatch
# Joins the public scBaseCount Velocyto counts to the CELLxGENE annotation by barcode within pool and sums them (step
# 01, about seven minutes), then runs the blood analysis (02). Reads DATA/onek1k-unspliced-pools/raw/, writes
# .../stream/ and results/.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
PY=${BB_PYTHON:-python3}
A=analysis/onek1k-unspliced-pools
D=${BB_DATA:-data}/onek1k-unspliced-pools
mkdir -p "$D/stream"
$PY $A/01_join_velocyto.py "$D/raw/scbasecount_velocyto_2025-02-25" $A/scbasecount_velocyto_files.tsv \
  "$D/raw/cellxgene/078a26dc-0585-4b94-9252-ee2f2dda5742.h5ad" "$D/raw/ena_PRJNA807049_read_run.tsv" "$D/stream/onek1k"
$PY $A/02_onek1k.py
