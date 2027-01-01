#!/bin/bash
# Run the compute steps of cetartiodactyl-hvem-loss in one SLURM job. Submit from the repository root (run_all.sh does):
#   sbatch --wait --job-name=bb_cetartiodactyl-hvem-loss_compute analysis/cetartiodactyl-hvem-loss/run_step.sbatch
# Steps: 01_toga.py (TOGA tables), 02_locus.py (locus windows, miniprot and blastn), 03_genome.py (whole-genome
# miniprot), rna_align.sbatch run inline (pig spleen RNA-seq streamed from SRA and aligned to the pig locus), 04_rna.py.
# Set BB_PYTHON to an interpreter with pandas, pyfaidx, pysam, and matplotlib; MINIPROT, BLASTN, and SRA_BIN as needed.
#SBATCH --job-name=bb_cetartiodactyl-hvem-loss
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/cetartiodactyl-hvem-loss
PY="${BB_PYTHON:-python3}"
steps=("$@")
[ ${#steps[@]} -eq 0 ] && steps=(01_toga.py 02_locus.py 03_genome.py rna 04_rna.py)
for step in "${steps[@]}"; do
  echo "== ${step} $(date +%T)"
  if [ "$step" = "rna" ]; then
    bash $A/rna_align.sbatch SRR35488144
  else
    $PY -u "$A/$step"
  fi
done
echo "== done $(date +%T)"
