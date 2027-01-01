#!/usr/bin/env bash
# Run the whole degraders-on-3p analysis from the repository root.
#   bash analysis/degraders-on-3p/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/degraders-on-3p/run_all.sh figures   # numbers.json and figures from the existing results/
# SLURM steps are submitted with sbatch --wait. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/degraders-on-3p
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/01_extract.sbatch
    sbatch --wait $A/01b_extract_mut.sbatch
    $PY $A/01c_ensg_map.py
    $PY $A/02_tcga_arms.py
    $PY $A/03_e3_loci.py
    sbatch --wait $A/04_cptac.sbatch
    $PY $A/04b_cptac_by_cohort.py
    $PY $A/05_depmap.py
    $PY $A/06_tcga_expr.py
    sbatch --wait $A/07_prism.sbatch
    $PY $A/07b_prism_robust.py
    $PY $A/07c_prism_ranks.py
    $PY $A/07d_prism_arms.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
# Figure S1 writes results/numbers_figS1.json, which 08_numbers.py merges, so it runs first.
$PY $A/10_figS1.py
$PY $A/08_numbers.py
$PY $A/09_fig1.py
