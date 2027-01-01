#!/usr/bin/env bash
# Run the whole mammal-carried-missense analysis from the repository root.
#   bash analysis/mammal-carried-missense/run_all.sh all       # downloads (cached), SLURM step, tests, figures
#   bash analysis/mammal-carried-missense/run_all.sh figures   # numbers.json and figures from the existing results/
# The SLURM step (compute.sbatch: proteome collapse, gene-set rebuild and check, DIAMOND reciprocal best hits on 62 mammal proteomes, ortholog
# alignment of 3,369 genes, allele tables, SpliceAI on about 13,800 alleles, AlphaMissense lookup) takes about one
# hour from scratch with 32 cores; intermediate files under data/mammal-carried-missense/work/ are reused when
# present (delete work/ to recompute them). Without SLURM, run the lines of compute.sbatch directly.
# BB_PYTHON chooses the interpreter (default python3; needs pandas, scipy, statsmodels, biopython, matplotlib, xlrd,
# and pyfaidx); DIAMOND points to the diamond binary (default: diamond on PATH); SPLICEAI_PYTHON is the Python
# 3.9-3.11 used to build the SpliceAI environment on first use (default python3.11).
set -euo pipefail
stage="${1:-all}"
A=analysis/mammal-carried-missense
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    if [ -z "${DIAMOND:-}" ]; then
      DIAMOND="$(command -v diamond || true)"
      [ -n "$DIAMOND" ] || { echo "set DIAMOND to the diamond binary (2.1 or later)" >&2; exit 1; }
    fi
    export DIAMOND
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/08_stats.py > /dev/null
$PY $A/09_fig1.py
$PY $A/10_fig2.py
