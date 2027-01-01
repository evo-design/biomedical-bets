#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_sasp-myeloid-aging_compute analysis/sasp-myeloid-aging/run_step.sbatch 01_gtex_extract.py 02_tabula_sapiens.py
# Memory and time can be raised per step with sbatch --mem/--time on the command line.
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, scipy, pyarrow, h5py, anndata and matplotlib.
#SBATCH --job-name=bb_sasp-myeloid-aging
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  case "$step" in
    *.sh) bash "analysis/sasp-myeloid-aging/${step}" ;;
    *)    ${BB_PYTHON:-python3} -u "analysis/sasp-myeloid-aging/${step}" ;;
  esac
done
