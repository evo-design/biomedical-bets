#!/usr/bin/env bash
# Run the bowhead-leverage analysis from the repository root.
#   bash analysis/bowhead-leverage/run_all.sh all       # downloads, input alignments, every step, numbers.json, figures
#   bash analysis/bowhead-leverage/run_all.sh figures   # numbers.json and the figures from the existing results/
# The input alignments are built in one SLURM job (build_inputs.sbatch, 64 CPUs, under an hour on the first run;
# finished stages are kept, so later runs reuse them; DIAMOND and MAFFT from $BB_TOOLS_BIN or PATH).
# The 25 scan runs go to one SLURM job (scan_runs.sbatch, 64 CPUs, about 15 CPU-hours), submitted with sbatch --wait;
# 04-06 run in a second job (run_step.sbatch, 16 CPUs; the first run also builds three genome BLAST databases, about
# 30 minutes). Set BB_PYTHON to choose the interpreter (default python3, with BLAST+ in the same bin directory or on
# PATH).
set -euo pipefail
stage="${1:-all}"
A=analysis/bowhead-leverage
# relative BB_DATA and BB_PUBLIC are taken from the repository root and exported as absolute paths, because the steps
# below change directory
export BB_DATA="$(realpath -ms "${BB_DATA:-data}")"
export BB_PUBLIC="$(realpath -ms "${BB_PUBLIC:-$BB_DATA/public}")"
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
export PATH="$(dirname "$(command -v "$PY")"):$PATH"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/build_inputs.sbatch > /dev/null                   # 00_build_inputs.py: alignments
    (cd $A && $PY 01_tree_traits.py > /dev/null)                     # tree, LR, permulations
    rm -rf "$BB_DATA/bowhead-leverage/work/locks" $A/results/runs       # run claims and summaries of an earlier run
    sbatch --wait $A/scan_runs.sbatch > /dev/null                      # 02_scan.py runs
    sbatch --wait $A/run_step.sbatch > /dev/null                       # 03-06
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 07_numbers.py > /dev/null)
(cd $A && $PY 08_figures.py)
