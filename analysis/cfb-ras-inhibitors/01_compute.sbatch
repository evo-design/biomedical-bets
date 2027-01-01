#!/bin/bash
#SBATCH --job-name=bb_cfb-ras-inhibitors_compute
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=24
#SBATCH --mem=96G
#SBATCH --time=01:30:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/cfb-ras-inhibitors/01_compute.sbatch
# Step 01 streams the 3,388 Tahoe-100M shards (about 320 GB, each deleted after reduction; about 30 minutes with
# 24 workers). Shards already reduced are skipped, so a requeued or repeated run resumes where it stopped and a
# re-run with all reductions cached takes a few minutes. Steps 02 to 04 are single-threaded.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=${BB_PYTHON:-python3}
$PY analysis/cfb-ras-inhibitors/01_tahoe_stream.py --workers "${SLURM_CPUS_PER_TASK:-24}"
$PY analysis/cfb-ras-inhibitors/02_tahoe.py
$PY analysis/cfb-ras-inhibitors/03_geo.py
$PY analysis/cfb-ras-inhibitors/04_mixseq.py
