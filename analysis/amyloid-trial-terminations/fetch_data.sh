#!/usr/bin/env bash
# Download every public input of the amyloid-trial-terminations analysis. Run from the repository root:
#   bash analysis/amyloid-trial-terminations/fetch_data.sh
# Full study records come from the ClinicalTrials.gov API v2 (https://clinicaltrials.gov/data-api/api), five condition
# queries restricted to interventional Phase 1-3 studies, cached under
# ${BB_DATA:-data}/amyloid-trial-terminations/ctgov/<disease>/ with a manifest that records the API version,
# dataTimestamp and access time. A disease that is already cached is not downloaded again. Registry records change
# over time (statuses, stop reasons, new trials), so a later download will differ slightly from ours; the
# dataTimestamp of our run is in README.md and numbers.json.
set -euo pipefail
"${BB_PYTHON:-python3}" -u analysis/amyloid-trial-terminations/01_fetch_ctgov.py
