#!/usr/bin/env bash
# Run the impossible-survival-numbers analysis from the repository root.
#   bash analysis/impossible-survival-numbers/run_all.sh all       # every step, then numbers.json and the figures
#   bash analysis/impossible-survival-numbers/run_all.sh figures   # numbers.json and the figures from results/ only
# SLURM steps are submitted with sbatch --wait (about 15 minutes in all, plus about 7 minutes for a first registry
# download). Set BB_PYTHON to choose the interpreter (default python3); it needs numpy, scipy, matplotlib, requests,
# and statsmodels, and pdftotext must be on the PATH. BB_SBATCH_ARGS passes extra sbatch options.
# The registry snapshot is downloaded once and never replaced, so a re-run reproduces the frames and the screen of API
# data timestamp 2026-12-28T10:00:05. The rules are frozen once (frozen_rules.json); the full screen and the
# simulation stop if rules.py, common.py, or the rule parameters differ from the frozen ones. The judgments of the
# flagged and sampled records are inputs (reads/*.tsv, open_coverage.tsv); 07_packets.py rebuilds the packets and
# their keys deterministically, and 08_adjudication.py stops if the judgments do not match them.
set -euo pipefail
stage="${1:-all}"
A=analysis/impossible-survival-numbers
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh                                                                        # public documents
    sbatch --wait ${BB_SBATCH_ARGS:-} $A/01_download.sbatch > /dev/null                         # registry snapshot
    sbatch --wait --job-name=bb_isn_frames ${BB_SBATCH_ARGS:-} $A/step.sbatch 02_frames.py > /dev/null
    (cd $A && $PY 03_screen.py development > /dev/null)                                         # development split
    [ -f $A/frozen_rules.json ] || (cd $A && $PY 04_freeze.py)                                  # freeze once
    sbatch --wait --job-name=bb_isn_screen ${BB_SBATCH_ARGS:-} $A/step.sbatch 03_screen.py all > /dev/null
    (cd $A && $PY 05_tests.py > /dev/null)
    sbatch --wait --job-name=bb_isn_simulate --cpus-per-task=32 --mem=64G ${BB_SBATCH_ARGS:-} \
      $A/step.sbatch 06_simulate.py full > /dev/null
    (cd $A && $PY 07_packets.py build > /dev/null && $PY 07_packets.py third > /dev/null \
      && $PY 07_packets.py confirm > /dev/null)
    (cd $A && $PY 08_adjudication.py > /dev/null && $PY 09_consequence.py > /dev/null && $PY 10_cases.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 11_numbers.py > /dev/null && $PY 12_fig1.py && $PY 13_fig2.py)
