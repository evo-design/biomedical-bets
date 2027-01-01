#!/usr/bin/env bash
# Run the whole clinvar-vus-partners analysis from the repository root.
#   bash analysis/clinvar-vus-partners/run_all.sh all       # downloads (cached), extraction, trajectories, numbers.json, figure
#   bash analysis/clinvar-vus-partners/run_all.sh figures   # numbers.json and the figure from the existing results/
# The extraction and trajectory steps run in one SLURM job (about 3 minutes, 64 GB), submitted with sbatch --wait
# through run_step.sbatch; parquet extracts in DATA/clinvar-vus-partners/parquet/ are kept between runs. Set BB_PYTHON
# to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/clinvar-vus-partners
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name="${SBATCH_JOB_NAME:-bb_clinvar-vus-partners_compute}" $A/run_step.sbatch \
      "01_extract.py 2020-12" "01_extract.py 2022-12" "01_extract.py 2025-01" "01_extract.py 2026-12" \
      02_trajectories.py 02b_flags.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
