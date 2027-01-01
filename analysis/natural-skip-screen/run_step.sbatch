#!/bin/bash
# Generic wrapper for one pipeline step. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_natural-skip-screen_compute analysis/natural-skip-screen/run_step.sbatch compute.sh
# Shell steps (*.sh) run with bash, Python steps with $BB_PYTHON (an environment with the packages in README.md).
#SBATCH --job-name=bb_natural-skip-screen
# The partition names are specific to our cluster; change them for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
step="$1"; shift
case "$step" in
  *.sh) bash "analysis/natural-skip-screen/${step}" "$@" ;;
  *) ${BB_PYTHON:-python3} -u "analysis/natural-skip-screen/${step}" "$@" ;;
esac
