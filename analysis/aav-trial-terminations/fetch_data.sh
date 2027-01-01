#!/usr/bin/env bash
# Download every public input of the aav-trial-terminations analysis. Run from the repository root:
#   bash analysis/aav-trial-terminations/fetch_data.sh
# Full study records come from the ClinicalTrials.gov API v2 (https://clinicaltrials.gov/data-api/api) and are cached
# under ${BB_DATA:-data}/aav-trial-terminations/ctgov/<query>/ with a manifest that records the API version, the
# dataTimestamp and the access date. A query that is already cached is not downloaded again. Registry records change
# daily; our run used API 2.0.5 with dataTimestamp 2026-12-22T10:00:05, accessed 2026-12-24, so a later download will
# differ slightly.
set -euo pipefail
"${BB_PYTHON:-python3}" -I -u analysis/aav-trial-terminations/01_fetch_ctgov.py
