#!/usr/bin/env bash
# Run the whole wild-mammal-knockouts/ubd_spiny analysis from the repository root.
#   bash analysis/wild-mammal-knockouts/ubd_spiny/run_all.sh all       # downloads (cached), step 01 through SLURM, parsing, numbers, figure
#   bash analysis/wild-mammal-knockouts/ubd_spiny/run_all.sh figures   # numbers.json and the figure from the existing results/
# Step 01 (miniprot and BLAST on 15 genomes, then the TOGA tables) is submitted with sbatch --wait (12 cores, 80 GB,
# about 20 minutes).
# Without SLURM, run it directly: SLURM_SUBMIT_DIR=$PWD bash analysis/wild-mammal-knockouts/ubd_spiny/01_search.sbatch
# Needs miniprot 0.18, BLAST+ 2.x (makeblastdb, tblastn, blastn), and samtools on PATH; BB_TOOLS, if set, is put
# first on PATH (if unset, the bin directory of a conda environment named rtl is used when it exists). BB_PYTHON chooses the
# interpreter (Python 3 with pandas and matplotlib; default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/wild-mammal-knockouts/ubd_spiny
export BB_PYTHON="${BB_PYTHON:-$(command -v python3)}"   # resolved before BB_TOOLS goes on PATH
PY="$BB_PYTHON"
if [ -z "${BB_TOOLS:-}" ] && command -v conda > /dev/null; then BB_TOOLS="$(conda info --base)/envs/rtl/bin"; fi
if [ -n "${BB_TOOLS:-}" ] && [ -d "$BB_TOOLS" ]; then export PATH="$BB_TOOLS:$PATH"; fi
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_search.sbatch
    (cd $A && $PY 02_locus.py && $PY 03_proteins.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py && $PY 06_fig1.py)
