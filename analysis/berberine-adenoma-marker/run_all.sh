#!/usr/bin/env bash
# Run the berberine-adenoma-marker analysis from the repository root.
#   bash analysis/berberine-adenoma-marker/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/berberine-adenoma-marker/run_all.sh figures   # numbers.json and the figures from the existing results/
# Every step is single-core and light (the slowest, 05_power.py, uses about 15 s of CPU), so nothing is sent to SLURM.
# Set BB_PYTHON to choose the interpreter (default python3). Needs poppler's pdfimages and pdftotext on PATH.
set -euo pipefail
stage="${1:-all}"
A=analysis/berberine-adenoma-marker
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh                 # article PDFs, registry record, protocol, Crossref, PubMed, reviews (cached)
    $PY $A/01_extract_figures.py          # embedded Fig. 6 and Fig. S6 images -> RGB
    $PY $A/02_digitize.py                 # axis calibration, marks, counts
    $PY $A/03_violin_lines.py             # median and quartile lines vs plotted marks
    $PY $A/04_stats.py                    # implied n, printed-test checks, drop-one, interaction
    $PY $A/05_power.py                    # size of a new study (1,000 simulated studies per size)
    $PY $A/06_documents.py                # quoted statements and record checks
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/07_numbers.py
$PY $A/08_fig1.py
$PY $A/09_fig2.py
