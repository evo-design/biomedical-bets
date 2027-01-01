#!/usr/bin/env bash
# Run the whole l1-met-placenta analysis from the repository root.
#   bash analysis/l1-met-placenta/run_all.sh all       # downloads (cached), every compute step, numbers.json, figures
#   bash analysis/l1-met-placenta/run_all.sh figures   # numbers.json and the figures from the existing results/
# The compute steps run in one SLURM job (sbatch --wait). Snaptron and UCSC responses are cached under
# $BB_DATA/l1-met-placenta/, so a second run makes no network calls. Set BB_PYTHON to choose the interpreter and
# BB_SBATCH_ARGS to pass extra sbatch options (for example a shorter --time when every response is cached).
set -euo pipefail
stage="${1:-all}"
A=analysis/l1-met-placenta
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_l1-met-placenta_compute ${BB_SBATCH_ARGS:-} $A/run_step.sbatch \
      01_metadata.py 02_label_runs.py 03_fetch_junctions.py 04_junction_table.py 05_power.py 06_cells_noise.py \
      07_controls.py 08_null_scan.py 09_mapping.py 10_species.py 11_sra_review.py 14_donors.py 15_target_exon.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/12_numbers.py
$PY $A/13_fig1.py
$PY $A/16_fig2.py
