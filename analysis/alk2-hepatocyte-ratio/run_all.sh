#!/usr/bin/env bash
# Run the alk2-hepatocyte-ratio analysis from the repository root.
#     bash analysis/alk2-hepatocyte-ratio/run_all.sh all       # downloads (cached), Census pull (cached), compute job, numbers, figure
#     bash analysis/alk2-hepatocyte-ratio/run_all.sh figures   # numbers.json and the figure from existing results/
# BB_PYTHON  interpreter with pandas and matplotlib (default python3)
# CENSUS_PY  interpreter with cellxgene_census 1.18, used only if the Census pull has to be redone (default $BB_PYTHON)
set -euo pipefail
MODE="${1:-all}"
A=analysis/alk2-hepatocyte-ratio
J=bb_alk2-hepatocyte-ratio
export BB_PYTHON="${BB_PYTHON:-python3}"
export CENSUS_PY="${CENSUS_PY:-$BB_PYTHON}"
DATA="${BB_DATA:-data}"
mkdir -p data/logs
if [[ "$MODE" == "all" ]]; then
    bash $A/fetch_data.sh
    if [[ ! -f "$DATA/alk2-hepatocyte-ratio/census/DONE" ]]; then   # cached pull, about 30 minutes
        STEP_PY="$CENSUS_PY" sbatch --wait --job-name=${J}_census --mem=40G --cpus-per-task=2 --export=ALL \
            $A/run_step.sbatch 01_census_pull.py
    fi
    # one job: Census groups, HPA and GTEx, rodent liver series, four-species bulk study
    sbatch --wait --job-name=${J}_compute --mem=16G --export=ALL $A/run_step.sbatch \
        02_census.py 03_hpa_gtex.py 04_gse190756.py 05_gse325522.py
elif [[ "$MODE" != "figures" ]]; then
    echo "usage: run_all.sh [all|figures]" >&2
    exit 2
fi
cd $A
"$BB_PYTHON" 06_numbers.py > /dev/null
"$BB_PYTHON" 07_fig1.py
echo "done: $A/numbers.json, $A/figures/fig1.png"
