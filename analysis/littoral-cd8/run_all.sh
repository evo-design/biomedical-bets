#!/usr/bin/env bash
# Re-run the littoral-cd8 analysis from the repository root:
#     bash analysis/littoral-cd8/run_all.sh all       # fetch inputs, steps 1-9 and 7b (SLURM), 10, numbers.json, figures
#     bash analysis/littoral-cd8/run_all.sh figures   # numbers.json and the two figures from existing results/
set -euo pipefail
MODE="${1:-all}"
export BB_PYTHON="${BB_PYTHON:-python3}"   # set BB_PYTHON to choose the interpreter
PY="$BB_PYTHON"
mkdir -p data/logs
if [[ "$MODE" == "all" ]]; then
    bash analysis/littoral-cd8/fetch_data.sh
    submit() {  # submit STEP NAME [extra sbatch args]
        sbatch --wait --job-name="bb_littoral-cd8_$2" "${@:3}" analysis/littoral-cd8/run_step.sbatch "$1"
    }
    pids=()   # at most 4 jobs at once
    ( submit 01_hpa.py 01 && submit 02_gtex.py 02 && submit 07_gtex_share.py 07 && submit 07b_gtex_specificity.py 07b && submit 08_hpa_share.py 08 ) & pids+=($!)
    ( submit 03_tabula_sapiens.py 03 --mem=64G && submit 06_ts_percell.py 06 --mem=64G ) & pids+=($!)
    ( submit 04_nhp_mouse.py 04 && submit 09_mibi.py 09 ) & pids+=($!)
    submit 05_bgee.py 05 & pids+=($!)
    for p in "${pids[@]}"; do wait "$p"; done   # set -e stops on the first failed step
    "$PY" analysis/littoral-cd8/10_inventory.py
elif [[ "$MODE" != "figures" ]]; then
    echo "usage: run_all.sh [all|figures]" >&2
    exit 2
fi
"$PY" analysis/littoral-cd8/11_numbers.py
"$PY" analysis/littoral-cd8/12_fig1.py
"$PY" analysis/littoral-cd8/13_fig2.py
echo "done: analysis/littoral-cd8/numbers.json, figures/fig1.png, figures/fig2.png"
