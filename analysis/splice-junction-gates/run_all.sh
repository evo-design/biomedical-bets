#!/usr/bin/env bash
# Run the splice-junction-gates analysis from the repository root.
#   bash analysis/splice-junction-gates/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/splice-junction-gates/run_all.sh figures   # numbers.json and figures from the existing results/
# SLURM steps are submitted with sbatch --wait (BB_LOCAL=1 runs them in this shell). Set BB_PYTHON to choose the
# interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/splice-junction-gates
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 03_pseudogenes.py)
    (cd $A && $PY 04_constructs.py)
    # one SLURM job (8 CPUs, 32 GB): Snaptron queries, tables, SpliceAI/Pangolin, TCGA/GTEx power, SRA.
    # BB_LOCAL=1 runs the same script in this shell instead (same thread settings; about 30 CPU-minutes, 6 GB),
    # for when the queue is blocked.
    STEPS="01_fetch_snaptron.py 02_tables.py 05_score.py 06_tcga_gtex.py 08_sra.py"
    if [ "${BB_LOCAL:-0}" = 1 ]; then
      bash $A/step.sbatch $STEPS
    else
      sbatch --wait -J bb_splice-junction-gates_steps $A/step.sbatch $STEPS
    fi
    (cd $A && $PY 06b_oe_prevalence.py)
    (cd $A && $PY 07_structure.py)
    (cd $A && $PY 07b_purity.py)
    (cd $A && $PY 09_models.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 10_numbers.py)
(cd $A && $PY 11_fig1.py)
(cd $A && $PY 12_fig2.py)
