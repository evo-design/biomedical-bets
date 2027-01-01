#!/usr/bin/env bash
# Run the whole tmsb10-guide-hmgcr analysis from the repository root.
#   bash analysis/tmsb10-guide-hmgcr/run_all.sh all       # downloads (cached), remote reads (cached), every step, numbers, figures
#   bash analysis/tmsb10-guide-hmgcr/run_all.sh figures   # numbers.json and figures from the existing results/
# Light steps (02-04, 12-14) run in the calling shell (each a few minutes at most, one core, under 3 GB).
# The heavy steps (05-11) run in one SLURM job (compute.sbatch, about 45 minutes) submitted with sbatch --wait.
# BB_PYTHON   Python with pandas, scipy, pyarrow, anndata, h5py, fsspec, pyfaidx, matplotlib (default python3)
# BB_RSCRIPT  Rscript with the SeuratObject and Matrix packages, for 09_bradu_extract.R (default Rscript)
set -euo pipefail
stage="${1:-all}"
A=analysis/tmsb10-guide-hmgcr
export BB_PYTHON="${BB_PYTHON:-python3}"
export BB_RSCRIPT="${BB_RSCRIPT:-Rscript}"
PY="$BB_PYTHON -I"
D="${BB_DATA:-data}/tmsb10-guide-hmgcr"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    if [ ! -s "$D/remote/cd4_rows.tsv" ] || [ ! -s "$D/remote/jurkat_rows.tsv" ] || [ ! -s "$D/remote/obs_labels.tsv" ]; then
      sbatch --wait --export=ALL $A/remote.sbatch
    fi
    $PY $A/02_pie.py
    $PY $A/03_seed_hmgcr.py
    $PY $A/04_gwps_site.py
    $PY $A/12_cd4.py
    $PY $A/13_jurkat.py
    sbatch --wait --export=ALL $A/compute.sbatch
    $PY $A/14_guideA_seeds.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/20_numbers.py
$PY $A/21_fig1.py
$PY $A/22_fig2.py
