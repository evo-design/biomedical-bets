#!/bin/bash
# Build the scan's input alignments from public files in one job (submit from the repository root; run_all.sh does
# this):
#   sbatch --wait analysis/bowhead-leverage/build_inputs.sbatch
# Stages of 00_build_inputs.py: species table, downloads (MANE v1.5, 62 proteomes, feature tables), human_mane.faa,
# DIAMOND reciprocal best hits (about 11 minutes), MAFFT alignment and projection (about 35 minutes), 30 chunks.
# Finished stages are kept, so a requeued job resumes. DIAMOND and MAFFT come from $BB_TOOLS_BIN if set, else PATH.
#SBATCH --job-name=bb_bowhead-leverage_build
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=08:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
# relative BB_DATA and BB_PUBLIC are taken from the submission directory (the repository root)
case "${BB_DATA:-data}" in /*) export BB_DATA ;; *) export BB_DATA="$SLURM_SUBMIT_DIR/${BB_DATA:-data}" ;; esac
case "${BB_PUBLIC:-}" in ""|/*) ;; *) export BB_PUBLIC="$SLURM_SUBMIT_DIR/$BB_PUBLIC" ;; esac
cd "$SLURM_SUBMIT_DIR/analysis/bowhead-leverage"
PY="${BB_PYTHON:-python3}"
"${BB_TOOLS_BIN:+$BB_TOOLS_BIN/}diamond" version
"${BB_TOOLS_BIN:+$BB_TOOLS_BIN/}mafft" --version
$PY 00_build_inputs.py "${BUILD_STAGE:-all}" "${SLURM_CPUS_PER_TASK:-8}"   # BUILD_STAGE: one stage only
