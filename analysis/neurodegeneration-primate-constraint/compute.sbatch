#!/bin/bash
# Steps 1-2 of analysis/neurodegeneration-primate-constraint: phyloP scoring of Open Targets 26.12 credible-set
# variants, then class rates, controls, and strata. Submitted from the repository root by run_all.sh (sbatch --wait).
# About 25 minutes, two cores, under 64 GB.
#SBATCH --job-name=bb_neurodegeneration-primate-constraint_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=96G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_neurodegeneration-primate-constraint_compute_%j.log
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/neurodegeneration-primate-constraint

$PY -I $A/01_extract.py
$PY -I $A/02_analyze.py
