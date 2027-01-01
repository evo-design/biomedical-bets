#!/usr/bin/env bash
# Re-run the rasgef1c-microglia analysis from the repository root:
#     bash analysis/rasgef1c-microglia/run_all.sh all       # downloads (cached), Census pull (SLURM, cached), steps, figures
#     bash analysis/rasgef1c-microglia/run_all.sh figures   # numbers.json and the two figures from existing results/
# BB_PYTHON  interpreter with pandas, scipy and matplotlib (default python3)
# CENSUS_PY  interpreter with cellxgene_census 1.18, used only if the Census pull has to be redone (default $BB_PYTHON)
set -euo pipefail
MODE="${1:-all}"
A=analysis/rasgef1c-microglia
J=bb_rasgef1c-microglia
export BB_PYTHON="${BB_PYTHON:-python3}"
export CENSUS_PY="${CENSUS_PY:-$BB_PYTHON}"
DATA="${BB_DATA:-data}"
mkdir -p data/logs
if [[ "$MODE" == "all" ]]; then
    bash $A/fetch_data.sh
    if [[ ! -f "$DATA/rasgef1c-microglia/census/DONE" ]]; then   # cached download: hours, network-bound; resumes if interrupted
        STEP_PY="$CENSUS_PY" sbatch --wait --job-name=${J}_census --export=ALL $A/run_step.sbatch 00_census_pull.py
    fi
    # light steps (one core, under 3 GB, a few minutes in total)
    (cd $A && "$BB_PYTHON" 01_hpa.py && "$BB_PYTHON" 02_snaptron.py && "$BB_PYTHON" 03_genetics.py && "$BB_PYTHON" 04_census.py) > /dev/null
elif [[ "$MODE" != "figures" ]]; then
    echo "usage: run_all.sh [all|figures]" >&2
    exit 2
fi
(cd $A && "$BB_PYTHON" 05_numbers.py > /dev/null && "$BB_PYTHON" 06_fig1.py && "$BB_PYTHON" 07_fig2.py)
echo "done: $A/numbers.json, $A/figures/fig1.png, $A/figures/fig2.png"
