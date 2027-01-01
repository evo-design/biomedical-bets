#!/usr/bin/env bash
# Run the rp1-arg793gly analysis from the repository root.
#   bash analysis/rp1-arg793gly/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/rp1-arg793gly/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step is single-core and light, so there are no SLURM steps. On a cached re-run, 01 takes about 4 minutes
# (pairwise alignments of 549 protein isoforms and one tblastn search of the bowhead scaffolds) and 04 about
# 3 minutes (ClinVar table, GENCODE GTF, and phyloP reads); the first run also builds the bowhead BLAST database
# (about 6 minutes) and checks the md5 of the 10 GB phyloP file. Set BB_PYTHON to choose the interpreter (default
# python3, with BLAST+ in the same bin directory or on PATH).
set -euo pipefail
stage="${1:-all}"
A=analysis/rp1-arg793gly
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
export PATH="$(dirname "$(command -v "$PY")"):$PATH"
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_residues.py)            # RefSeq orthologs and the bowhead: residue at 793
    (cd $A && $PY 02_genome_alignment.py)    # 447-way genome alignment: residue at 793
    (cd $A && $PY 03_parsimony.py)           # changes to glycine on the species tree
    (cd $A && $PY 04_variant.py)             # ClinVar, gnomAD, predictors, per-position context
    (cd $A && $PY 05_pgls.py)                # lifespan regression in a panel of 55 eutherians and human
    (cd $A && $PY 05b_pgls_genomes.py)       # the same regression over every aligned genome with AnAge values
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 06_numbers.py > /dev/null)
(cd $A && $PY 07_fig1.py)
