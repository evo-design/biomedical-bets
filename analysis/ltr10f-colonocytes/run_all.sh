#!/usr/bin/env bash
# Run the whole ltr10f-colonocytes analysis from the repository root.
#   bash analysis/ltr10f-colonocytes/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/ltr10f-colonocytes/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps run in one SLURM job, pipeline.sbatch, submitted with sbatch --wait (partitions cpu and
# cpu_preemptible; edit its header elsewhere).
# Per-library counts (step 03) and extracted TCGA fragments are cached under $BB_DATA/ltr10f-colonocytes and are
# skipped when present; delete counts/ to recount. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/ltr10f-colonocytes
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    # every compute step runs inside one SLURM job (the cluster caps running jobs per user)
    sbatch --wait --export=ALL $A/pipeline.sbatch regions
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/09_numbers.py
$PY $A/10_fig1.py
$PY $A/11_fig2.py
