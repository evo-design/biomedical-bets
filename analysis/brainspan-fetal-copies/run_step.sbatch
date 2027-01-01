#!/bin/bash
# Runs pipeline steps in order inside one SLURM job. Submit from the repository root:
#   sbatch --wait --job-name=bb_brainspan-fetal-copies_compute analysis/brainspan-fetal-copies/run_step.sbatch 01_matrices.py ...
# Set BB_PYTHON to an interpreter with pandas, numpy and scipy (default python3); pyBigWig and pyreadr are taken from
# $BB_DATA/brainspan-fetal-copies/pylib when the interpreter lacks them (fetch_data.sh installs them there).
# Resources: the exon-level matrices need about 20 GB of memory; the whole job takes about 30 minutes.
#SBATCH --job-name=bb_brainspan-fetal-copies
# The partition name is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
if [ "$#" -eq 0 ]; then echo "usage: run_step.sbatch step [step ...]" >&2; exit 2; fi
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
for step in "$@"; do
  echo "== $step $(date +%H:%M:%S)"
  (cd analysis/brainspan-fetal-copies && ${BB_PYTHON:-python3} -u "${step}")
done
echo "== done $(date +%H:%M:%S)"
