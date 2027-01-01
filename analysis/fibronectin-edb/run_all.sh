#!/usr/bin/env bash
# Run the whole fibronectin-edb analysis from the repository root.
#   bash analysis/fibronectin-edb/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/fibronectin-edb/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 02 to 04 run in one SLURM job, submitted with sbatch --wait through run_step.sbatch. Set BB_PYTHON to choose the
# interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/fibronectin-edb
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_fetch_junctions.py          # Snaptron web API (cached)
    # one SLURM job for the compute steps (about 5 minutes; 04 streams the 4.2 GB GTEx portal table)
    sbatch --wait --job-name=bb_fibronectin-edb_compute --mem=16G $A/run_step.sbatch \
      02_shares.py 03_arteries.py 04_gtex_portal.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
$PY $A/07_fig2.py
