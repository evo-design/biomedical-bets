#!/usr/bin/env bash
# Re-run the ntrk2-islet-reversal analysis from the repository root:
#     bash analysis/ntrk2-islet-reversal/run_all.sh all       # downloads (cached), Census pull (SLURM, cached), steps, figure
#     bash analysis/ntrk2-islet-reversal/run_all.sh figures   # numbers.json and the figure, no SLURM; still reads the
#         downloaded inputs and cached pseudobulks in data/ntrk2-islet-reversal/ (dl/, pb/, census/; about 50 MB)
# BB_PYTHON  interpreter with pandas, scipy, h5py, openpyxl, and matplotlib (default python3)
# CENSUS_PY  interpreter with cellxgene_census 1.18, used only if the Census pull has to be redone (default $BB_PYTHON)
set -euo pipefail
MODE="${1:-all}"
A=analysis/ntrk2-islet-reversal
J=bb_ntrk2-islet-reversal
export BB_PYTHON="${BB_PYTHON:-python3}"
export CENSUS_PY="${CENSUS_PY:-$BB_PYTHON}"
DATA="${BB_DATA:-data}"
mkdir -p data/logs
if [[ "$MODE" == "all" ]]; then
    bash $A/fetch_data.sh
    if [[ ! -f "$DATA/ntrk2-islet-reversal/census/DONE" ]]; then   # cached download, about 35 minutes
        STEP_PY="$CENSUS_PY" sbatch --wait --job-name=${J}_census --export=ALL $A/run_step.sbatch 00_census_pull.py
    fi
    # Baron and HPAP pseudobulks (about 1 minute, 2 GB)
    sbatch --wait --job-name=${J}_pb --mem=32G --export=ALL $A/run_step.sbatch 01_pseudobulk.py
elif [[ "$MODE" != "figures" ]]; then
    echo "usage: run_all.sh [all|figures]" >&2
    exit 2
fi
"$BB_PYTHON" $A/02_numbers.py > /dev/null
"$BB_PYTHON" $A/03_fig1.py
echo "done: $A/numbers.json, $A/figures/fig1.png"
