#!/bin/bash
# Generic wrapper for one pipeline step. Submit from the repository root, for example:
#   sbatch --job-name=bb_poison-exon-dosage_compute analysis/poison-exon-dosage/run_step.sbatch compute.sh
# Shell steps (*.sh) run with bash, Python steps with $BB_PYTHON (an environment with the packages in README.md).
#SBATCH --job-name=bb_poison-exon-dosage
# The partition names are specific to our cluster; change them for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
step="$1"; shift
case "$step" in
  *.sh) bash "analysis/poison-exon-dosage/${step}" "$@" ;;
  *) ${BB_PYTHON:-python3} -u "analysis/poison-exon-dosage/${step}" "$@" ;;
esac
