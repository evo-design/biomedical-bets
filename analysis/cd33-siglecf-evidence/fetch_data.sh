#!/usr/bin/env bash
# Download the public inputs of the cd33-siglecf-evidence analysis. Run from the repository root:
#   bash analysis/cd33-siglecf-evidence/fetch_data.sh
# Files land under ${BB_DATA:-data}/cd33-siglecf-evidence/. Existing complete files are kept, so a second run
# downloads nothing. All inputs are open access (about 1.6 GB together):
#   - Open Targets Platform release files (EMBL-EBI FTP over HTTPS): evidence_impc for releases 25.12, 26.09, and
#     26.12, and association_by_datatype_direct for 26.12
#   - MGI HOM_MouseHumanSequence.rpt (mouse-human homology classes) and the HGNC complete set
#   - Ensembl REST (release 116): mouse orthologs of CD33, FCGR2B, and DNMT3B
# The download retries refused or dropped connections. See 00_fetch.py for the exact URLs. Set BB_PYTHON to choose
# the interpreter (default python3).
set -euo pipefail
PY="${BB_PYTHON:-python3}"
$PY analysis/cd33-siglecf-evidence/00_fetch.py
