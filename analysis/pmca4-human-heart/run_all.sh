#!/usr/bin/env bash
# Run the pmca4-human-heart analysis from the repository root.
#     bash analysis/pmca4-human-heart/run_all.sh all       # downloads (cached), Census pull (cached), compute job, numbers, figures
#     bash analysis/pmca4-human-heart/run_all.sh figures   # numbers.json and the two figures from existing results/
# BB_PYTHON  interpreter with pandas, scipy, openpyxl, and matplotlib (default python3)
# CENSUS_PY  interpreter with cellxgene_census 1.18, used only if the Census pull has to be redone (default $BB_PYTHON)
set -euo pipefail
MODE="${1:-all}"
A=analysis/pmca4-human-heart
J=bb_pmca4-human-heart
export BB_PYTHON="${BB_PYTHON:-python3}"
export CENSUS_PY="${CENSUS_PY:-$BB_PYTHON}"
DATA="${BB_DATA:-data}"
mkdir -p data/logs
if [[ "$MODE" == "all" ]]; then
    bash $A/fetch_data.sh
    if [[ ! -f "$DATA/pmca4-human-heart/census/DONE" ]]; then   # cached pull, about 30 minutes
        STEP_PY="$CENSUS_PY" sbatch --wait --job-name="${BB_JOB_NAME:-${J}_census}" --mem=40G --cpus-per-task=2 --export=ALL \
            $A/run_step.sbatch 01_census_pull.py
    fi
    # one job: same-laboratory proteomes, further proteomes, Bgee, isolated cells, long reads, Census groups, bulk study
    sbatch --wait --job-name="${BB_JOB_NAME:-${J}_compute}" --mem=16G --export=ALL $A/run_step.sbatch \
        02_linscheid.py 03_proteomes.py 04_bgee.py 05_gse204885.py 06_gse288222.py 07_census.py 08_gse325522.py
elif [[ "$MODE" != "figures" ]]; then
    echo "usage: run_all.sh [all|figures]" >&2
    exit 2
fi
cd $A
"$BB_PYTHON" 09_numbers.py > /dev/null
"$BB_PYTHON" 10_fig1.py
"$BB_PYTHON" 11_fig2.py
echo "done: $A/numbers.json, $A/figures/fig1.png, $A/figures/fig2.png"
