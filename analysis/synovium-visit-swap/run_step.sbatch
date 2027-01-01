#!/bin/bash
# Runs pipeline steps (Python or shell) in order inside one SLURM job. Submit from the repository root:
#   sbatch --wait --job-name=bb_synovium-visit-swap_compute analysis/synovium-visit-swap/run_step.sbatch 01_runlists.py ...
# Set BB_PYTHON to an interpreter with pandas, numpy and scipy (default python3), and SALMON_BIN / SRA_BIN to the
# directories holding salmon and sra-tools if they are not on PATH. The read step streams and quantifies 110 runs,
# 8 at a time (about 1 to 2 hours, network-bound, under 40 GB); with its outputs cached the job takes minutes.
#SBATCH --job-name=bb_synovium-visit-swap
# The partition name is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
if [ "$#" -eq 0 ]; then echo "usage: run_step.sbatch step [step ...]" >&2; exit 2; fi
for step in "$@"; do
  echo "== $step $(date +%H:%M:%S)"
  case "$step" in
    *.sh) bash "analysis/synovium-visit-swap/${step}" ;;
    *.py) (cd analysis/synovium-visit-swap && ${BB_PYTHON:-python3} -u "${step}") ;;
    *) echo "unknown step $step" >&2; exit 2 ;;
  esac
done
echo "== done $(date +%H:%M:%S)"
