#!/bin/bash
#SBATCH --job-name=bb_ltr10f-colonocytes_pipeline
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
# Every compute step in one job (the cluster caps running jobs per user). Submit from the repository root:
#   sbatch analysis/ltr10f-colonocytes/pipeline.sbatch [FIRST_STEP]
# Steps, in order: regions labels count aggregate contrasts marks copies rna. FIRST_STEP (default regions) skips the
# earlier ones. Library counts already on disk are skipped, so a requeued job resumes. The TCGA archive is extracted in
# the background while the other datasets are counted. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/ltr10f-colonocytes
PY=${BB_PYTHON:-python3}
NW=$(( ${SLURM_CPUS_PER_TASK:-4} - 2 ))
export OMP_NUM_THREADS=2
first="${1:-regions}"
steps=(regions labels count aggregate contrasts marks copies rna)
run=0
for s in "${steps[@]}"; do
  [ "$s" = "$first" ] && run=1
  [ $run = 1 ] || continue
  echo "== $s $(date +%T)"
  case "$s" in
    regions)   $PY $A/01_regions.py ;;
    labels)    $PY $A/02_labels.py ;;
    count)
      bash $A/00_extract_tcga.sbatch & ext=$!
      for ds in becker gse273194 gse184462; do $PY $A/03_count.py "$ds" "$NW" 0 1; done
      wait "$ext"
      $PY $A/03_count.py tcga "$NW" 0 1 ;;
    aggregate) $PY $A/04_aggregate.py ;;
    contrasts) $PY $A/05_contrasts.py ;;
    marks)     $PY $A/06_marks.py ;;
    copies)    $PY $A/07_copies.py ;;
    rna)       $PY $A/08a_rna_pseudobulk.py; $PY $A/08b_rna_tests.py ;;
  esac
done
echo "== done $(date +%T)"
