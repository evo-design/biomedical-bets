#!/usr/bin/env bash
# Every compute step of the analysis, in order (about 30 minutes, under 32 GB). Run from the repository root, normally
# through SLURM: sbatch --wait --job-name=bb_poison-exon-dosage_compute analysis/poison-exon-dosage/run_step.sbatch compute.sh
set -euo pipefail
A=analysis/poison-exon-dosage
PY="${BB_PYTHON:-python3} -u"
mkdir -p $A/results
$PY $A/01_nmd_calls.py
$PY $A/02_extract.py SRP186687 SRP083135 SRP074494 SRP072769 SRP078912 SRP188973 SRP188969 SRP186520 SRP039348 \
    SRP113668 SRP032928 SRP174927 SRP131623 SRP147923 SRP115894 ERP003259
$PY $A/03_ccle_glm.py
$PY $A/03b_calibrate.py
$PY $A/03c_neighbour.py
$PY $A/03d_son_reads.py
$PY $A/04_t21.py
$PY $A/04b_controls.py
$PY $A/04c_duplicate_check.py
$PY $A/05_blastocyst.py
$PY $A/06_tcga.py
$PY $A/07_gtex.py
