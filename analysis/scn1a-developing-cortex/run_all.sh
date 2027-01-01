#!/usr/bin/env bash
# From the repository root: bash analysis/scn1a-developing-cortex/run_all.sh all
set -euo pipefail
cd "$(dirname "$0")/../.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
a=analysis/scn1a-developing-cortex
case "${1:-all}" in
    all)
        bash "$a/fetch_data.sh"
        python3 "$a/01_profiles.py"
        python3 "$a/02_velmeshev.py"
        ;;
    figures) ;;
    *) echo "Expected all or figures" >&2; exit 2 ;;
esac
python3 "$a/03_contrasts.py"
python3 "$a/04_figure.py"
