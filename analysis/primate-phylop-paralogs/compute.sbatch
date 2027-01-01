#!/bin/bash
# Steps 01 to 08 in one SLURM job (about 30 to 45 minutes; step 07 also reads about 1 GB of alignment blocks over HTTP on
# the first run and caches them). Submit from the repository root:
#   sbatch --wait analysis/primate-phylop-paralogs/compute.sbatch
#SBATCH --job-name=bb_primate-phylop-paralogs_compute
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/primate-phylop-paralogs
PY="${BB_PYTHON:-python3}"
cd $A
$PY 01_exons.py
pids=()
for t in prim2023 mam2023 primLRT2023 prim2026 p30; do $PY 02_score_tracks.py $t & pids+=($!); done
for p in "${pids[@]}"; do wait "$p"; done
$PY 03_sets.py
cd "$SLURM_SUBMIT_DIR"
bash $A/04_blast.sh
cd $A
$PY 05_copies.py
$PY 06_versions.py
$PY 07_alignment_rows.py 3
$PY 08_clinvar.py
echo "compute.sbatch: done"
