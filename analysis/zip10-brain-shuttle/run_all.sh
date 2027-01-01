#!/usr/bin/env bash
# Run the zip10-brain-shuttle analysis from the repository root.
#   bash analysis/zip10-brain-shuttle/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/zip10-brain-shuttle/run_all.sh figures   # numbers.json and figures from the existing results/
# The memory-heavy steps (CELLxGENE Census pull, which is a cached download; HPA tables; Yang 2022, Garcia 2022 and
# GSE310554 pseudo-bulks; Census pseudo-bulks) run in one SLURM job, run_heavy.sbatch, submitted with sbatch --wait.
# BB_PYTHON   interpreter for the analysis (pandas 3, scipy, matplotlib, pyarrow, openpyxl); default python3
# CENSUS_PY   interpreter with cellxgene_census 1.18 for the Census pull; default $BB_PYTHON
# BB_RSCRIPT  Rscript with the Matrix package for 04_garcia_pb.R; default Rscript in PATH, else the conda env
#             tb_l1_omics_r
# BB_JOB_NAME SLURM job name of the heavy job (default bb_zip10-brain-shuttle_heavy)
set -euo pipefail
stage="${1:-all}"
A=analysis/zip10-brain-shuttle
export BB_PYTHON="${BB_PYTHON:-python3}"
export CENSUS_PY="${CENSUS_PY:-$BB_PYTHON}"
PY="$BB_PYTHON"
mkdir -p data/logs

case "$stage" in
  all)
    if [ -z "${BB_RSCRIPT:-}" ]; then
      if command -v Rscript >/dev/null 2>&1; then BB_RSCRIPT=Rscript
      # On our cluster R with Matrix lives in the conda env tb_l1_omics_r; change the name for yours.
      elif command -v conda >/dev/null 2>&1 && conda env list | grep -q '^tb_l1_omics_r '; then
        BB_RSCRIPT="$(conda run -n tb_l1_omics_r which Rscript)"
      else echo "Rscript not found; set BB_RSCRIPT" >&2; exit 2; fi
    fi
    export BB_RSCRIPT
    bash $A/fetch_data.sh
    $PY $A/01_surface_universe.py
    sbatch --wait --export=ALL --job-name="${BB_JOB_NAME:-bb_zip10-brain-shuttle_heavy}" $A/run_heavy.sbatch
    $PY $A/04c_brain_snrna.py
    $PY $A/07_rank.py
    $PY $A/07b_census_leaveout.py
    $PY $A/08_sinks.py
    $PY $A/09_protein.py
    $PY $A/09b_microvessel_proteomes.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/10_numbers.py
$PY $A/11_fig1.py
$PY $A/12_fig2.py
