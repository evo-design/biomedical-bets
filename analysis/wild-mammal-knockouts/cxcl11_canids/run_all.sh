#!/usr/bin/env bash
# Run the whole wild-mammal-knockouts/cxcl11_canids analysis from the repository root.
#   bash analysis/wild-mammal-knockouts/cxcl11_canids/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure 1
#   bash analysis/wild-mammal-knockouts/cxcl11_canids/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Steps 01 to 03 run in one SLURM job (about 10 minutes, 4 GB), submitted with sbatch --wait through run_step.sbatch.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/wild-mammal-knockouts/cxcl11_canids
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name="${BB_JOB_NAME:-bb_wmk_cxcl11_canids_compute}" $A/run_step.sbatch 01_lesions.py 02_dog10k.py 03_rna.py > /dev/null
    # the small reference sequences and annotation records that 04_numbers.py reads (under 100 kB), kept in results/
    D="${BB_DATA:-data}/wild-mammal-knockouts/cxcl11_canids"
    mkdir -p $A/results/inputs/annot $A/results/inputs/ref
    cp "$D"/annot/uniprot_O14625.json "$D"/annot/ensembl_lookup_ENSCAFT00845052923.json \
       "$D"/annot/ensembl_genomic_ENSCAFT00845052923.txt "$D"/annot/ensembl_homology_human.json \
       "$D"/annot/refseq_XP_091293922.gp "$D"/annot/refseq_XP_025848815.gp $A/results/inputs/annot/
    cp "$D"/ref/human_CXCL11_cds.fna "$D"/ref/cat_CXCL11_cds.fna $A/results/inputs/ref/
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
