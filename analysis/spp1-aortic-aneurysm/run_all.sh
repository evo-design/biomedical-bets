#!/usr/bin/env bash
# Run the whole spp1-aortic-aneurysm analysis from the repository root.
#   bash analysis/spp1-aortic-aneurysm/run_all.sh all       # downloads (cached), steps 01 to 03, numbers.json, figure 1
#   bash analysis/spp1-aortic-aneurysm/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Steps 01 to 03 run in one SLURM job (a few minutes; step 01 scans the Open Targets parquet tables), submitted with
# sbatch --wait through run_step.sbatch. Set BB_PYTHON to an interpreter with numpy, pandas, pyarrow, and matplotlib
# (and fsspec and aiohttp if the eQTL Catalogue window has to be downloaded again).
set -euo pipefail
stage="${1:-all}"
A=analysis/spp1-aortic-aneurysm
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh > /dev/null
    sbatch --wait --job-name="${BB_JOB_NAME:-bb_spp1-aortic-aneurysm_compute}" $A/run_step.sbatch \
      01_ot_extract.py 02_coloc.py 03_cohorts.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/08_numbers.py > /dev/null
$PY $A/09_fig1.py
