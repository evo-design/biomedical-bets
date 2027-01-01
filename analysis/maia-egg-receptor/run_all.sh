#!/usr/bin/env bash
# Run the whole maia-egg-receptor analysis from the repository root.
#   bash analysis/maia-egg-receptor/run_all.sh all       # downloads (cached), steps 01 to 06, numbers.json, figures
#   bash analysis/maia-egg-receptor/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step runs locally on one core; the tree (step 04) takes about 3 minutes, the rest under a minute each.
# BB_PYTHON chooses the interpreter (pandas, numpy, matplotlib, openpyxl, and Biopython); MAFFT, IQTREE, and BLASTP
# choose the binaries (default: on PATH; IQ-TREE 3 was used).
set -euo pipefail
stage="${1:-all}"
A=analysis/maia-egg-receptor
export BB_PYTHON="${BB_PYTHON:-python3}"
export MAFFT="${MAFFT:-mafft}" IQTREE="${IQTREE:-iqtree}" BLASTP="${BLASTP:-blastp}"
PY="$BB_PYTHON"
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh > /dev/null
    (cd $A && $PY 01_oocyte_rna.py > /dev/null && $PY 02_proteomes.py > /dev/null && $PY 03_orthologs.py > /dev/null \
      && $PY 04_tree.py > /dev/null && $PY 05_hamster_oocytes.py > /dev/null && $PY 06_immunogen.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 07_numbers.py > /dev/null && $PY 08_fig1.py && $PY 09_fig2.py)
