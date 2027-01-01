#!/usr/bin/env bash
# Re-run the choroid-ca4 analysis from the repository root:
#     bash analysis/choroid-ca4/run_all.sh all       # downloads (cached), steps 01-03 in one SLURM job, numbers, figures
#     bash analysis/choroid-ca4/run_all.sh figures   # numbers.json and the two figures from existing results/
# BB_PYTHON  interpreter with pandas, scipy and matplotlib (default python3)
# CENSUS_PY  interpreter with cellxgene_census 1.18, used only if the Census pull has to be redone (default $BB_PYTHON)
set -euo pipefail
MODE="${1:-all}"
A=analysis/choroid-ca4
J="${BB_JOB_NAME:-bb_choroid-ca4}"   # SLURM job-name prefix
export BB_PYTHON="${BB_PYTHON:-python3}"
export CENSUS_PY="${CENSUS_PY:-$BB_PYTHON}"
DATA="${BB_DATA:-data}"
mkdir -p data/logs
if [[ "$MODE" == "all" ]]; then
    bash $A/fetch_data.sh
    if [[ ! -f "$DATA/choroid-ca4/census/DONE" ]]; then   # cached download: several hours, needs cellxgene_census
        STEP_PY="$CENSUS_PY" sbatch --wait --job-name=${J}_00meta --mem=48G --export=ALL $A/run_step.sbatch 00_census_meta.py
        for k in 0 1 2 3; do   # shards one after another (one job at a time on our shared cluster); each is restartable
            STEP_PY="$CENSUS_PY" sbatch --wait --job-name=${J}_00pull$k --mem=72G --cpus-per-task=4 --time=1-00:00:00 \
                --export=ALL $A/run_step.sbatch 00_census_pull.py -- pull $k 4
        done
        STEP_PY="$CENSUS_PY" sbatch --wait --job-name=${J}_00merge --mem=32G --export=ALL $A/run_step.sbatch 00_census_pull.py -- merge
    fi
    sbatch --wait --job-name=${J}_compute --export=ALL $A/run_step.sbatch 01_census_pb.py 02_voigt_walchli.py 03_stats.py
elif [[ "$MODE" != "figures" ]]; then
    echo "usage: run_all.sh [all|figures]" >&2
    exit 2
fi
"$BB_PYTHON" $A/04_numbers.py > /dev/null
"$BB_PYTHON" $A/05_fig1.py
"$BB_PYTHON" $A/06_fig2.py
echo "done: $A/numbers.json, $A/figures/fig1.png, $A/figures/fig2.png"
