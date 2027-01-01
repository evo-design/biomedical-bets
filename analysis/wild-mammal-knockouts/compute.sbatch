#!/bin/bash
#SBATCH --job-name=bb_wmk_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_wmk_compute_%j.log
# The compute steps of every part of analysis/wild-mammal-knockouts, run one part after another. Submitted from the
# repository root by run_all.sh all (sbatch --wait). The partition names are specific to our cluster; change them for
# yours. The slowest parts are the genome-wide protein alignments (HTRA4, 25 genomes, about an hour; the spiny-mouse
# parts, 15 to 16 genomes each) and the reads of the TOGA tables of 681 assemblies (several parts, minutes each). Submit
# from the repository root: the parts' SLURM steps change to the submission directory.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
bash analysis/wild-mammal-knockouts/run_all.sh compute
