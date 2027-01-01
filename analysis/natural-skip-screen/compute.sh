#!/usr/bin/env bash
# Every compute step of the analysis, in order (about 5 to 10 minutes with 8 cores, under 64 GB). Run from the repository
# root, normally through SLURM:
#   sbatch --wait --job-name=bb_natural-skip-screen_compute analysis/natural-skip-screen/run_step.sbatch compute.sh
set -euo pipefail
A=analysis/natural-skip-screen
PY="${BB_PYTHON:-python3} -u"
mkdir -p $A/results
$PY $A/01_exons.py
$PY $A/02_annotate.py
$PY $A/03_junctions.py 8
$PY $A/04_psi.py
$PY $A/05_tests.py
